"""管理一个 Framework 的第 10 步离子确认表。每条转换、每支、每个所需离子各占一行。

只允许编辑 manual_atom、confirmed 和 note。候选明细绑定原始 A 端拓扑、轨迹与筛选条件。
局部重做不会删除其他转换的决定。输入变化后不沿用旧批准，也不覆盖已有人工意见。
"""

import csv
import fcntl
import io
import json
import os
import re
import tempfile
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from hashlib import sha256
from pathlib import Path

from fep_common import require

from .config import FIELDS as CONFIG_FIELDS

TABLE = "ion_review.csv"
DETAILS = "ion_candidates.csv"
KEY = ("comparison_id", "transformation_id", "system")
CONTEXT = (*KEY, "step_from", "step_to", "mutations", "delta_charge_e", "species")
EDITABLE = ("manual_atom", "confirmed", "note")
STATS = ("solute_A", "site_A", "max_fraction", "fraction_partner", "max_span_ps", "span_partner")
FIELDS = (
    *CONTEXT,
    "slot",
    "suggested_atom",
    *EDITABLE,
    "eligible_count",
    "hint",
    *STATS,
    "frames",
    "first_ps",
    "last_ps",
    "decision_id",
)
CANDIDATE_FIELDS = (
    *CONTEXT,
    "atom",
    "exclusion",
    "incompatible",
    *STATS,
    "max_contact_frames",
    "stable_partners",
    "frames",
    "first_ps",
    "last_ps",
    "source_id",
)
NUMBERS = {
    "delta_charge_e",
    "slot",
    "suggested_atom",
    "eligible_count",
    *STATS,
    "frames",
    "first_ps",
    "last_ps",
}


def fingerprint(value):
    data = json.dumps(
        value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False
    )
    return sha256(data.encode()).hexdigest()


def source_id(expected):
    """筛选不依赖可选的投影单点引擎、验收容差和其他任务的人工决定。"""
    keys = (
        CONFIG_FIELDS["charge"]
        | CONFIG_FIELDS["ion_pair"]
        | {"pair_beta_carbon", "charge_tolerance_e"}
    )
    settings = {k: expected["settings"][k] for k in keys}
    return fingerprint(
        [
            expected["edge"],
            expected["task"],
            expected["inputs"],
            settings,
            expected["sidechain_review"],
            expected.get("solvent_ion_review"),
        ]
    )


def _key(row):
    return tuple(row[k] for k in KEY)


def key(plan):
    return _key(plan.identity)


def _context(plan):
    return {
        **{k: str(v) for k, v in plan.identity.items()},
        "species": "Na+" if plan.delta > 0 else "Cl-",
    }


def evidence(plan, source_id, pool):
    """以原拓扑的 1 基原子编号展示所有同号离子，包括被排除的候选。"""
    context = _context(plan)
    result = []
    for ion in pool:
        require(ion["species"] == context["species"], "候选离子种类与电荷差不符")
        row = {**context, **ion, "source_id": source_id}
        for column in ("solute_A", "site_A"):
            row[column] = f"{row[column]:.5f}"
        result.append({field: str(row[field]) for field in CANDIDATE_FIELDS})
    return result


def _pick(pool, count):
    """按候选排序回溯，避免第一个离子挡住所有其他可行组合。"""

    def search(start, chosen):
        if len(chosen) == count:
            return chosen
        for i in range(start, len(pool) - (count - len(chosen)) + 1):
            row = pool[i]
            if any(old["atom"] in row["incompatible"].split() for old in chosen):
                continue
            answer = search(i + 1, [*chosen, row])
            if answer:
                return answer
        return []

    return search(0, [])


def suggestions(details):
    require(details, "离子候选明细为空")
    base = details[0]
    context = {k: base[k] for k in CONTEXT}
    count = abs(int(base["delta_charge_e"]))
    require(
        count > 0 and len({r["atom"] for r in details}) == len(details),
        "离子明细编号重复或净电荷变化为零",
    )
    for row in details:
        require(
            all(row[k] == v for k, v in context.items())
            and row["source_id"] == base["source_id"]
            and re.fullmatch(r"[1-9]\d*", row["atom"]),
            "离子明细的端点、原子编号或来源不一致",
        )
    pool = [r for r in details if not r["exclusion"] and not r["stable_partners"]]
    selected = _pick(pool, count)
    batch = fingerprint(details)
    result = []
    for i in range(count):
        item = selected[i] if selected else {}
        row = dict(
            context,
            slot=str(i + 1),
            suggested_atom=item.get("atom", ""),
            eligible_count=str(len(pool)),
            hint="CHECK" if selected else "NO_VALID_SET",
            manual_atom="",
            confirmed="PENDING",
            note="",
        )
        row.update({name: item.get(name, "") for name in STATS})
        row.update({name: base[name] for name in ("frames", "first_ps", "last_ps")})
        row["decision_id"] = fingerprint([batch, row])
        result.append(row)
    return result


def _serialize(fields, rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode("utf-8-sig")


def _parse(raw, name, fields):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    try:
        require(sorted(reader.fieldnames or []) == sorted(fields), f"{name} 表头不符")
        for row in reader:
            require(
                None not in row and None not in row.values(),
                f"{name} 第 {reader.line_num} 行不完整",
            )
            yield row
    except csv.Error as exc:
        raise ValueError(f"{name} 格式有误，{exc}") from exc


def _unchanged(row, expected, editable, numbers, label):
    for col in expected:
        if col in editable or row[col] == expected[col]:
            continue
        if col in numbers:
            try:
                if Decimal(row[col]) == Decimal(expected[col]):
                    continue
            except InvalidOperation:
                pass
        raise ValueError(f"{_key(row)} {label}确认表只读列 {col} 改变")


def _atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temp = Path(stream.name)
        try:
            stream.write(data)
            stream.close()
            os.replace(temp, path)
        finally:
            temp.unlink(missing_ok=True)


class Tables:
    """按转换分组的只读明细与人工复核表。侧链、离子和水使用同一套保护与事务。"""

    def __init__(self, root):
        self.root = Path(root)
        self.raw = self._read()
        self.details = defaultdict(list)
        self.rows = {}
        if all(v is None for v in self.raw.values()):
            return
        require(
            None not in self.raw.values(),
            f"{self.label}复核文件不完整，请恢复同批的 {self.table} 和 {self.detail}",
        )
        for row in _parse(self.raw[self.detail], self.detail, self.candidate_fields):
            self.details[_key(row)].append(row)
        require(self.details, f"{self.label}候选明细为空")
        expected = {}
        for task, details in self.details.items():
            self.rows[task] = self.suggest(details)
            for row in self.rows[task]:
                expected[row["decision_id"]] = row
        for row in _parse(self.raw[self.table], self.table, self.fields):
            prior = expected.pop(row["decision_id"], None)
            require(prior is not None, f"{_key(row)} {self.label}确认行重复、过期或明细被修改")
            _unchanged(row, prior, self.editable, self.numbers, self.label)
            prior.update({col: row[col] for col in self.editable})
        require(not expected, f"{self.label}确认表存在缺行")

    def _read(self):
        files = {}
        for name in (self.detail, self.table):
            path = self.root / name
            require(
                not path.is_symlink() and (not path.exists() or path.is_file()),
                f"{self.label}复核路径无效 {path}",
            )
            files[name] = path.read_bytes() if path.is_file() else None
        return files

    def check_unchanged(self):
        require(self.raw == self._read(), f"{self.label}确认表或明细在操作期间被修改，请重新检查")

    def existing(self, plan, source_id):
        details = self.details.get(key(plan))
        if details and details[0]["source_id"] == source_id:
            require(
                all(details[0][k] == v for k, v in self.context(plan).items()),
                f"{self.label}候选与当前任务不符",
            )
            return details
        return None

    def merged(self, updates):
        """相同建议保留决定。证据变化只更新完全未编辑的 PENDING 行。"""
        details = dict(self.details)
        rows = dict(self.rows)
        for batch in updates:
            task = _key(batch[0])
            if details.get(task) == batch:
                continue
            for row in rows.get(task, ()):
                require(
                    all(not row[k].strip() for k in self.editable if k != "confirmed")
                    and row["confirmed"].strip().upper() == "PENDING",
                    f"{task} {self.label}证据变化。请先备份两张表，核对后清空该任务的人工列并改回 PENDING",
                )
            details[task] = batch
            rows[task] = self.suggest(batch)
        if details == self.details:
            return {}
        return {
            self.detail: _serialize(
                self.candidate_fields, [r for k in sorted(details) for r in details[k]]
            ),
            self.table: _serialize(self.fields, [r for k in sorted(rows) for r in rows[k]]),
        }

    def save(self, updates):
        save_together((self, updates))


def save_together(*batches, guards=()):
    """同一目录加锁，先核验全部表，再逐文件原子替换。写入错误时恢复原字节。"""
    root = batches[0][0].root
    new, original = {}, {}
    for book, updates in batches:
        require(book.root == root and not original.keys() & book.raw.keys(), "复核表目录或文件冲突")
        new.update(book.merged(updates))
        original.update(book.raw)
    locks = []
    try:
        # 子目录写水表时同时持有上层批次锁。各进程一律按上层到下层的顺序加锁。
        for folder in sorted({root, *(guard.root for guard in guards)}):
            lock = os.open(folder, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
            locks.append(lock)
            fcntl.flock(lock, fcntl.LOCK_EX)
        for guard in guards:
            guard.check_unchanged()
        for book, _ in batches:
            book.check_unchanged()
        written = []
        try:
            for name, data in new.items():
                if original[name] != data:
                    _atomic(root / name, data)
                    written.append(name)
        except OSError:
            for name in reversed(written):
                if original[name] is None:
                    (root / name).unlink(missing_ok=True)
                else:
                    _atomic(root / name, original[name])
            raise
    finally:
        for lock in reversed(locks):
            os.close(lock)


class Review(Tables):
    label, table, detail = "离子", TABLE, DETAILS
    fields, candidate_fields, editable, numbers = FIELDS, CANDIDATE_FIELDS, EDITABLE, NUMBERS
    suggest, context = staticmethod(suggestions), staticmethod(_context)

    def approved(self, plan, source_id):
        """返回本任务的有效决定。任一行待定、被否决或手选不合格时全部阻断。"""
        task = key(plan)
        details = self.existing(plan, source_id)
        require(details, f"{task} 离子建议缺失或输入已过期，请先 --suggest")
        by_atom = {r["atom"]: r for r in details}
        selected = []
        for row in self.rows[task]:
            who = f"{task} 第 {row['slot']} 个 {row['species']}"
            require(row["hint"] == "CHECK", f"{who} 没有满足条件的离子组合，请检查 {DETAILS}")
            require(row["confirmed"].strip().upper() == "YES", f"{who} 未确认，请在 {TABLE} 填 YES")
            atom = row["manual_atom"].strip() or row["suggested_atom"]
            require(atom in by_atom, f"{who} 原子 {atom!r} 不在本支相应种类的候选中")
            candidate = by_atom[atom]
            require(
                not candidate["exclusion"] and not candidate["stable_partners"],
                f"{who} 原子 {atom} 已排除 {candidate['exclusion']}",
            )
            require(not any(item["atom"] == int(atom) for item in selected), f"{who} 与另一行重复")
            require(
                not any(
                    str(item["atom"]) in candidate["incompatible"].split() for item in selected
                ),
                f"{who} 与另一去耦离子的间距不足",
            )
            selected.append(
                dict(
                    atom=int(atom),
                    species=candidate["species"],
                    decision_id=row["decision_id"],
                    stable_partners=candidate["stable_partners"],
                    fraction_partner=candidate["fraction_partner"],
                    span_partner=candidate["span_partner"],
                    max_fraction=float(candidate["max_fraction"]),
                    max_span_ps=float(candidate["max_span_ps"]),
                    frames=int(candidate["frames"]),
                )
            )
        require(len(selected) == abs(plan.delta), "补偿离子确认行数量不符")
        return selected
