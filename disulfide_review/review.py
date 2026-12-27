"""只允许编辑主表的人工决定、确认状态和备注。明细和异常表按证据校验。

按决定摘要保留人工意见。变更已审成员、切换来源、漏行、重复或误改只读列时，
停止并保护原文件。写表时持有目录锁，重复运行不重写内容相同的文件。
"""

import csv
import fcntl
import io
import os
import tempfile
from decimal import Decimal, InvalidOperation
from pathlib import Path

from .grouping import COLUMNS, DETAIL_COLUMNS, EDITABLE, describe, summarize

TABLE = "disulfide_review.csv"
DETAILS = "disulfide_details.csv"
EXCEPTIONS = "disulfide_exceptions.csv"
FILES = (DETAILS, EXCEPTIONS, TABLE)


def _serialize(rows, fields):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8-sig")


def _parse(raw, fields, name):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    try:
        if sorted(reader.fieldnames or []) != sorted(fields):
            raise ValueError(f"{name} 表头不符")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{name} 第 {reader.line_num} 行不完整")
            yield row
    except csv.Error as exc:
        raise ValueError(f"{name} 格式有误：{exc}") from exc


def _validate_columns(row, expected):
    for col in COLUMNS:
        if col in EDITABLE or row[col] == expected[col]:
            continue
        if col.endswith("_A") or col.startswith("n_"):
            try:
                if Decimal(row[col]) == Decimal(expected[col]):
                    continue
            except InvalidOperation:
                pass
        raise ValueError(f"{expected['sample']} {expected['pair']} 只读列 {col} 被修改")


def _read(directory):
    return {
        name: (directory / name).read_bytes() if (directory / name).is_file() else None
        for name in FILES
    }


def _atomic_write(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        try:
            stream.write(data)
            stream.close()
            os.replace(stream.name, path)
        finally:
            Path(stream.name).unlink(missing_ok=True)


class Review:
    """一个输出目录对应一份独立的复核批次，不在不同项目之间共享决定。"""

    def __init__(self, directory):
        self.directory = Path(directory)
        self._raw = _read(self.directory)
        self.cache = {}
        self.choices = {}
        if not any(raw is not None for raw in self._raw.values()):
            return
        if None in self._raw.values():
            raise ValueError("二硫键复核文件不完整，请恢复同批次的三张表")
        details = list(_parse(self._raw[DETAILS], DETAIL_COLUMNS, DETAILS))
        self.cache = {r["evidence_id"]: r for r in details}
        if not details or len(self.cache) != len(details):
            raise ValueError("逐结构明细为空或有重复证据")
        decisions, exceptions = summarize(details)
        for name, rows in ((DETAILS, details), (EXCEPTIONS, exceptions)):
            if _serialize(rows, DETAIL_COLUMNS) != self._raw[name]:
                raise ValueError(f"只读表 {name} 与证据不符")
        expected = {r["decision_id"]: r for r in decisions}
        for row in _parse(self._raw[TABLE], COLUMNS, TABLE):
            key = row["decision_id"]
            if key not in expected:
                raise ValueError("二硫键确认表有重复、多余或过期的决定")
            _validate_columns(row, expected.pop(key))
            self.choices[key] = row
        if expected:
            raise ValueError("二硫键确认表缺少决定")

    @property
    def samples(self):
        return {r["sample"] for r in self.cache.values()}

    def evaluate(self, inputs, reference, policy, *, verify_all=False):
        """每次重新核对位点、配对和来源。深检时也从坐标重算几何。"""
        rows = describe(inputs, reference, policy, cache=None if verify_all else self.cache)
        decisions, exceptions = summarize(rows)
        return decisions, rows, exceptions

    def check_unchanged(self):
        if _read(self.directory) != self._raw:
            raise ValueError("评估期间表格已被编辑，请重新检查")

    def save(self, decisions, details, exceptions):
        """以传入的完整批次为准。不会把已确认的统一选择扩大到新成员。"""
        edited = {
            k: r
            for k, r in self.choices.items()
            if r["manual_decision"].strip()
            or r["note"].strip()
            or r["confirmed"].strip() != "PENDING"
        }
        for row in decisions:
            prior = edited.pop(row["decision_id"], None)
            if prior:
                _validate_columns(prior, row)
                row.update({k: prior[k] for k in EDITABLE})
        if edited:
            raise ValueError("已复核的成员或证据改变，请先归档三张表，原表未覆盖")
        updated = {
            TABLE: _serialize(decisions, COLUMNS),
            DETAILS: _serialize(details, DETAIL_COLUMNS),
            EXCEPTIONS: _serialize(exceptions, DETAIL_COLUMNS),
        }
        self.directory.mkdir(parents=True, exist_ok=True)
        lock = os.open(self.directory, os.O_RDONLY | os.O_DIRECTORY)
        written = []
        try:
            fcntl.flock(lock, fcntl.LOCK_EX)
            self.check_unchanged()
            for name in FILES:
                if updated[name] != self._raw[name]:
                    _atomic_write(self.directory / name, updated[name])
                    written.append(name)
        except OSError:
            for name in reversed(written):
                if self._raw[name] is None:
                    (self.directory / name).unlink(missing_ok=True)
                else:
                    _atomic_write(self.directory / name, self._raw[name])
            raise
        finally:
            os.close(lock)
        return self.directory / TABLE

    def require_approved(self, decisions, samples):
        """只放行所选设计及其共享配对的 KEEP + YES。HOLD 不能由 YES 或其他列绕过。"""
        if not self.choices:
            raise ValueError("请先用第 2 步 --all --suggest 生成二硫键确认表")
        if not samples or not set(samples) <= self.samples:
            raise ValueError("所选设计不在二硫键确认批次中")
        if {r["decision_id"] for r in decisions} != self.choices.keys():
            raise ValueError("二硫键确认表与当前批次、坐标或配对不符，请核查来源")
        issues = []
        count = 0
        for row in decisions:
            if row["scope"] != "SHARED" and row["sample"] not in samples:
                continue
            choice = self.choices[row["decision_id"]]
            _validate_columns(choice, row)
            count += 1
            state = choice["manual_decision"].strip().upper() or row["suggested_decision"]
            who = row["component"] if row["scope"] == "SHARED" else row["sample"]
            label = f"{who} {row['pair']}"
            if state not in {"KEEP", "HOLD"}:
                issues.append(f"{label} 人工决定仅允许 KEEP 或 HOLD")
            elif state == "HOLD" or row["suggested_decision"] == "HOLD":
                issues.append(f"{label} HOLD，暂停并核查结构")
            elif choice["confirmed"].strip().upper() != "YES":
                issues.append(f"{label} 尚未确认")
        self.check_unchanged()
        if issues:
            raise ValueError(f"二硫键有 {len(issues)}/{count} 项未通过复核\n" + "\n".join(issues))
        return count
