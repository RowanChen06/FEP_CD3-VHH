"""把单份或成对 PDB 的独立证据写成可编辑表。读表时校验来源并优先采用人工选择。

调用者提供样本、体系、PDB 路径、配对角色和可选位点注释。模块不查找任何项目清单。
"""

import csv
import fcntl
import io
import json
import math
import os
import re
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation
from pathlib import Path
from threading import Lock

from .chemistry import STATES
from .tools import Tools, digest, encode, evaluate, fingerprint

DEFAULT_PH = 7.35
TABLE = "his_review.csv"
EVIDENCE = "his_evidence"
EDITABLE = ("manual_state", "confirmed", "note")
FIELDS = (
    "sample",
    "system",
    "chain",
    "pdb_resseq",
    "site_label",
    "suggested_state",
    *EDITABLE,
    "flags",
    "pH",
    "pka",
    "hip_fraction",
    "reduce_state",
    "partner_system",
    "partner_pka",
    "partner_suggestion",
    "delta_pka_bound_free",
    "ND1_contacts",
    "NE2_contacts",
    "pdb_sha256",
    "evidence_id",
    "review_id",
)
NUMERIC = {"pH", "pka", "pka_min", "pka_max", "hip_fraction", "partner_pka", "delta_pka_bound_free"}


@dataclass(frozen=True)
class PDBInput:
    sample: str
    system: str
    path: Path
    role: str = ""  # 空串表示独立体系，配对时分别传 bound 和 free
    paired_chains: tuple = ()
    labels: dict = field(default_factory=dict)  # {(链, 编号): 位点注释}


def group_inputs(inputs, ph):
    if not math.isfinite(ph) or not 0 <= ph <= 14:
        raise ValueError("pH 必须在 0–14 之间")
    groups = defaultdict(list)
    for item in inputs:
        if not item.sample or not item.system or item.role not in {"", "bound", "free"}:
            raise ValueError(f"无效的样本、体系或配对角色：{item}")
        groups[item.sample].append(item)
    if not groups:
        raise ValueError("没有 PDB 输入")
    for sample, group in groups.items():
        roles = sorted(x.role for x in group)
        if roles not in ([""], ["bound", "free"]) or len({x.system for x in group}) != len(group):
            raise ValueError(f"{sample} 需要单体系或一对独立的 bound/free 体系")
        if len(group) == 2 and (
            not group[0].paired_chains or group[0].paired_chains != group[1].paired_chains
        ):
            raise ValueError(f"{sample} 两支需显式指定相同的配对链")
        group.sort(key=lambda x: x.role)
    return groups


def sources(group):
    return [
        dict(
            sample=x.sample,
            system=x.system,
            role=x.role,
            chains=list(x.paired_chains),
            labels=sorted([ch, i, label] for (ch, i), label in x.labels.items()),
            sha256=fingerprint(x.path),
        )
        for x in group
    ]


def site(row):
    return row["chain"], int(row["pdb_resseq"])


def key(row):
    return row["sample"], row["system"], row["chain"], row["pdb_resseq"]


def flag(row, text):
    row["flags"] = "|".join(filter(None, [row["flags"], text]))


def compare(bound, free, chains, ph):
    """逐位对照调用者指定的共用链。差值始终按结合态减游离态记录。"""

    def shared(rows):
        return {site(row): row for row in rows if row["chain"] in chains}

    left, right = shared(bound), shared(free)
    if left.keys() != right.keys():
        raise ValueError(f"两支共享链的 HIS 不对应：{sorted(left.keys() ^ right.keys())}")
    for position, a in left.items():
        b = right[position]
        p, q = float(a["pka"]), float(b["pka"])
        delta = round(p - q, 2)
        for row, partner in ((a, b), (b, a)):
            row.update(
                partner_system=partner["system"],
                partner_pka=partner["pka"],
                partner_suggestion=partner["suggested_state"],
                delta_pka_bound_free=f"{delta:.2f}",
            )
            if abs(delta) >= 1:
                flag(row, "PKA_SHIFT_GE_1")
            if min(p, q) <= ph <= max(p, q) and p != q:
                flag(row, "PH_CROSSING")
            if a["suggested_state"] != b["suggested_state"]:
                flag(row, "PAIR_DISAGREEMENT")
            if a["reduce_state"] != b["reduce_state"]:
                flag(row, "REDUCE_DISAGREEMENT")
            if not a["suggested_state"] or not b["suggested_state"]:
                flag(row, "PAIR_REVIEW")


def make_record(group, analyses, ph):
    info = sources(group)
    blocks = []
    for item, source in zip(group, info):
        sha, evidence_id, results = analyses[item.sample, item.system]
        if source["sha256"] != sha:
            raise ValueError(f"生成建议时 PDB 发生变化：{item.path}")
        missing = item.labels.keys() - {site(r) for r in results}
        if missing:
            raise ValueError(f"{item.sample} 的 HIS 注释与结构不对应：{sorted(missing)}")
        rows = []
        for result in results or [{"site_label": "NO_HIS"}]:
            row = dict.fromkeys(FIELDS, "")
            row.update(
                result,
                sample=item.sample,
                system=item.system,
                pH=str(ph),
                pdb_sha256=sha,
                evidence_id=evidence_id,
            )
            if row["chain"]:
                row["site_label"] = item.labels.get(site(row), "")
            rows.append(row)
        blocks.append(rows)
    if len(group) == 2:
        compare(*blocks, group[0].paired_chains, ph)
    return dict(sources=info, ph=ph, rows=[r for rows in blocks for r in rows])


def serialize(rows, fields=FIELDS):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8-sig")


def atomic_write(path, content):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        stream.write(content)
    os.replace(stream.name, path)


def load_table(directory):
    path = directory / TABLE
    if not path.is_file():
        raise ValueError(f"缺少 {path}，请先生成建议并人工确认")
    raw = path.read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    rows = defaultdict(dict)
    try:
        if sorted(reader.fieldnames or []) != sorted(FIELDS):
            raise ValueError(f"确认表表头不符：{path}")
        for row in reader:
            if None in row or None in row.values() or not row["sample"]:
                raise ValueError(f"确认表第 {reader.line_num} 行字段不完整")
            group = rows[row["sample"]]
            if key(row) in group:
                raise ValueError(f"确认表重复行：{key(row)}")
            group[key(row)] = row
    except csv.Error as exc:
        raise ValueError(f"无法读取确认表：{exc}") from exc
    return rows, digest(raw)


def evaluate_groups(groups, evidence, ph, tools, jobs):
    """每份 PDB 独立分析一次，保存按内容命名的只读记录。两种确认模式共用此流程。"""
    sets = evidence / "reviews"
    sets.mkdir(parents=True, exist_ok=True)
    # 多个工作线程共享一次程序和字典核验。若全批无 HIS，则完全不探测外部工具。
    tool_lock = Lock()
    resolved = None

    def resolve():
        nonlocal resolved
        with tool_lock:
            if resolved is None:
                resolved = (tools or Tools()).resolve()
            return resolved

    def analyze_one(item):
        data = item.path.read_bytes()
        identifier = [item.sample, item.system]
        evidence_id, rows = evaluate(
            evidence / "pdb", identifier, data, ph, resolve, item.paired_chains
        )
        return (item.sample, item.system), (digest(data), evidence_id, rows)

    items = [x for group in groups.values() for x in group]
    with ThreadPoolExecutor(max_workers=min(jobs, len(items))) as pool:
        analyses = dict(pool.map(analyze_one, items))
    for sample, group in groups.items():
        record = make_record(group, analyses, ph)
        raw = encode(record)
        reference = digest(raw)
        refpath = sets / f"{reference}.json"
        if refpath.exists() and fingerprint(refpath) != reference:
            raise ValueError(f"建议依据发生变动：{refpath}")
        if not refpath.exists():
            atomic_write(refpath, raw)
        yield sample, reference, record


def read_record(directory, reference):
    """按文件摘要加载原始记录，禁止从手工表接收任意路径。"""
    if not re.fullmatch("[0-9a-f]{64}", reference):
        raise ValueError("建议依据编号无效")
    raw = (directory / EVIDENCE / "reviews" / f"{reference}.json").read_bytes()
    if digest(raw) != reference:
        raise ValueError(f"建议依据已改变：{reference}")
    return json.loads(raw)


def suggest(inputs, directory, *, ph=DEFAULT_PH, tools=None, jobs=1):
    """按样本合并建议。保留未选样本和已有人工填写，不覆盖变更条件下的决定。"""
    groups = group_inputs(inputs, ph)
    if jobs < 1:
        raise ValueError("jobs 必须为正整数")
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / TABLE
    evidence = directory / EVIDENCE
    evidence.mkdir(parents=True, exist_ok=True)
    with (evidence / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        old, previous = load_table(directory) if path.exists() else ({}, None)
        merged = dict(old)
        for sample, reference, record in evaluate_groups(groups, evidence, ph, tools, jobs):
            prior = old.get(sample, {})
            if any(row["review_id"] != reference for row in prior.values()):
                if any(
                    r["manual_state"].strip()
                    or r["note"].strip()
                    or r["confirmed"].strip() not in {"", "PENDING", "N/A"}
                    for r in prior.values()
                ):
                    raise ValueError(
                        f"{sample} 的依据已改变，先归档原确认表并移走对应行，避免沿用旧决定"
                    )
                prior = {}
            fresh = {}
            for row in record["rows"]:
                row["review_id"] = reference
                row["confirmed"] = "PENDING" if row["chain"] else "N/A"
                if key(row) in prior:
                    existing = prior[key(row)]
                    verify_fields(row, existing)
                    row.update({k: existing[k] for k in EDITABLE})
                fresh[key(row)] = row
            if prior.keys() - fresh.keys():
                raise ValueError(f"{sample} 存在多余行，请检查原确认表")
            merged[sample] = fresh
        content = serialize(row for group in merged.values() for row in group.values())
        if (fingerprint(path) if path.exists() else None) != previous:
            raise ValueError("评估期间确认表已被编辑，未写入，请重新合并")
        if digest(content) != previous:
            atomic_write(path, content)
    return path


def verify_fields(expected, actual, fields=FIELDS):
    for field_name in fields:
        if field_name in EDITABLE:
            continue
        a, b = expected[field_name], actual[field_name]
        if a == b:
            continue
        if field_name in NUMERIC:
            try:
                if Decimal(a) == Decimal(b):
                    continue
            except InvalidOperation:
                pass
        raise ValueError(f"{key(expected)} 的只读列 {field_name} 已被修改，请仅编辑 {EDITABLE}")


def read_confirmed(inputs, directory, *, ph=DEFAULT_PH, match_pairs=True, table=None):
    """一次检查所有指定样本，返回 {(样本, 体系): {(链, 编号): 最终模板}}。不运行外部程序。"""
    groups = group_inputs(inputs, ph)
    directory = Path(directory)
    if table is None:
        table, _ = load_table(directory)
    decisions = {}
    issues = {}
    for sample, group in groups.items():
        rows = table.get(sample, {})
        refs = {r["review_id"] for r in rows.values()}
        if len(refs) != 1 or not re.fullmatch("[0-9a-f]{64}", next(iter(refs))):
            raise ValueError(f"{sample} 的建议缺失或混用了不同批次")
        reference = refs.pop()
        record = read_record(directory, reference)
        if record["ph"] != ph or record["sources"] != sources(group):
            raise ValueError(f"{sample} 的 PDB、配对、位点标签或 pH 已改变，请重新评估")
        if rows.keys() != {key(row) for row in record["rows"]}:
            raise ValueError(f"{sample} 确认表有缺失或多余的位点")
        for item in group:
            decisions[sample, item.system] = {}
        for expected in record["rows"]:
            expected["review_id"] = reference
            row = rows[key(expected)]
            verify_fields(expected, row)
            if not row["chain"]:
                if row["manual_state"].strip() or row["confirmed"].strip() != "N/A":
                    raise ValueError(f"{key(row)} 无 HIS，请保持 N/A")
                continue
            label = f"{row['chain']}{row['pdb_resseq']}"
            if row.get("scope") == "SHARED":
                label = f"{row['component']} {label}（统一确认）"
            else:
                label = f"{sample} {row['system']} {label}"
            problems = []
            if row["confirmed"].strip().upper() != "YES":
                problems.append("尚未确认，请填写 confirmed=YES")
            # 分组建议为空时必须人工选择，即使个别成员有单独候选也不允许回退。
            state = row["manual_state"].strip().upper() or row.get(
                "group_suggestion", row["suggested_state"]
            )
            if state not in STATES:
                problems.append("需要手填 manual_state 为 HID、HIE 或 HIP")
            if problems:
                issues[row.get("decision_id", key(row))] = label + " " + "，".join(problems)
                continue
            decisions[sample, row["system"]][site(row)] = state
        if match_pairs and len(group) == 2:
            first, second = group
            left, right = decisions[sample, first.system], decisions[sample, second.system]
            for pos, state in left.items():
                if pos[0] in first.paired_chains and pos in right and right[pos] != state:
                    issues[sample, pos] = (
                        f"{sample} {pos} 两支最终状态不一致，固定微观态 FEP 需复核"
                    )
    if issues:
        raise ValueError(f"有 {len(issues)} 项需复核\n" + "\n".join(issues.values()))
    return decisions
