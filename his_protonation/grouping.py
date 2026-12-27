"""按调用者指定的链归并人工决定。只汇总证据，不把一个结构的预测复制给另一个结构。

共享链只在同一批复合物内按链和残基号合并。其余位点按样本、体系、链和编号分别保留。
逐结构记录中同时保留原始判据和跨结构比较结果，方便区分共性风险与少数结构的偏离。
"""

import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
from functools import lru_cache
from statistics import median

from . import review as base
from .chemistry import parse_pdb
from .tools import digest, encode, fingerprint

DETAILS = "his_details.csv"
EXCEPTIONS = "his_exceptions.csv"
COLUMNS = (
    *base.FIELDS[:9],
    "component",
    "scope",
    "n_structures",
    "pH",
    "pka_min",
    "pka_max",
    "flags",
    "review_hint",
    "outlier_samples",
    "partner_system",
    "partner_pka",
    "partner_suggestion",
    "delta_pka_bound_free",
    "decision_id",
)
DETAIL_COLUMNS = (
    *(k for k in base.FIELDS if k not in base.EDITABLE),
    "component",
    "scope",
    "reduce_category",
    "review_flags",
    "exception_kind",
    "decision_id",
)
EXCEPTION_COLUMNS = (
    "exception_kind",
    "sample",
    "system",
    "component",
    "chain",
    "pdb_resseq",
    "site_label",
    "review_flags",
    "pH",
    "pka",
    "suggested_state",
    "reduce_state",
    "reduce_category",
    "ND1_contacts",
    "NE2_contacts",
    "evidence_id",
    "decision_id",
)

# Reduce 4.x 的 USER MOD 分类与实际环原子是否位移是两个独立信号。
REDUCE_NOTE = re.compile(
    r"^USER\s+MOD\s+[^\n:]*:\s*(\w)\s*(-?\d+)\s+HIS\s*:[^\n]*?\s([CKFX])\(o=", re.MULTILINE
)
CATEGORY_FLAGS = {"C": "REDUCE_CLASH", "X": "REDUCE_UNCERTAIN", "F": "REDUCE_FLIP"}


@dataclass(frozen=True)
class ReviewPolicy:
    shared_chains: tuple[str, ...]
    shared_name: str = "shared"
    individual_name: str = "individual"

    def __post_init__(self):
        if not self.shared_chains or len(set(self.shared_chains)) != len(self.shared_chains):
            raise ValueError("共享链必须明确指定且不重复")
        if any(len(c) != 1 or not c.isalnum() for c in self.shared_chains):
            raise ValueError("共享链须为单字符 PDB 链名")


def inspect_evidence(directory, row, shared_chains):
    """每份含 HIS 的 PDB 只读取一次原始证据。复核阶段无需外部程序或其安装路径。"""
    ref = row["evidence_id"]
    if not re.fullmatch("[0-9a-f]{64}", ref):
        raise ValueError("逐结构证据编号无效")
    folder = directory / base.EVIDENCE / "pdb" / ref
    receipt = json.loads((folder / "complete.json").read_bytes())
    meta = receipt["metadata"]
    if (
        digest(encode(meta)) != ref
        or meta["identity"] != [row["sample"], row["system"]]
        or meta["ph"] != float(row["pH"])
        or meta["input_sha256"] != row["pdb_sha256"]
    ):
        raise ValueError(f"逐结构证据与输入不符：{folder}")
    for name in ("input.pdb", "reduce.pdb", "input.pka", "analysis.json"):
        if fingerprint(folder / name) != receipt["outputs"].get(name):
            raise ValueError(f"逐结构证据已变动：{folder / name}")
    if receipt["outputs"]["input.pdb"] != row["pdb_sha256"]:
        raise ValueError(f"原始坐标与逐结构证据不符：{folder}")
    return _annotations(folder, tuple(shared_chains), receipt["outputs"]["reduce.pdb"])


@lru_cache(maxsize=1024)
def _annotations(folder, shared_chains, reduce_sha256):
    """仅缓存已核验的类别及残基序列，新旧批次对照时不重复解析同一结构。"""
    categories = {
        (ch, int(n)): code
        for ch, n, code in REDUCE_NOTE.findall((folder / "reduce.pdb").read_text())
    }
    signature = ()
    if shared_chains:
        residues = parse_pdb((folder / "input.pdb").read_text())
        signature = tuple(
            sorted((ch, n, name) for (ch, n), (name, _) in residues.items() if ch in shared_chains)
        )
        if {ch for ch, _, _ in signature} != set(shared_chains):
            raise ValueError(f"缺少指定的复合物共享链：{folder}")
    return categories, signature


def details_for(directory, records, policy):
    """拒绝混合批次、共享链缺失或编号与序列不一致的样本。无 HIS 的体系也有明细。"""
    if len({record["ph"] for _, record in records.values()}) != 1:
        raise ValueError("同一张确认表应使用同一个 pH")
    reference_sites = reference_sequence = None
    for sample, (ref, record) in sorted(records.items()):
        sites = set()
        sources = record["sources"]
        if [s["role"] for s in sources] != ["bound", "free"] or set(
            sources[0]["chains"]
        ).intersection(policy.shared_chains):
            raise ValueError(f"{sample} 需要成对体系，配对链和共享链不能重叠")
        for source in sources:
            bound = source["role"] == "bound"
            rows = [r for r in record["rows"] if r["system"] == source["system"]]
            if not rows or source["sample"] != sample:
                raise ValueError(f"{sample} 的记录与体系不匹配")
            categories = {}
            if rows[0]["chain"]:
                categories, signature = inspect_evidence(
                    directory, rows[0], policy.shared_chains if bound else ()
                )
                if bound:
                    if reference_sequence is not None and signature != reference_sequence:
                        raise ValueError(f"{sample} 的共享链序列或编号不一致，不能合并确认")
                    reference_sequence = signature
            for raw in rows:
                ch = raw["chain"]
                shared = ch in policy.shared_chains
                if ch and not ((shared and bound) or ch in source["chains"]):
                    raise ValueError(f"{sample} {source['system']} 出现未配置的 HIS 链 {ch}")
                if shared:
                    sites.add(base.site(raw))
                row = {k: raw[k] for k in base.FIELDS if k not in base.EDITABLE}
                row.update(
                    review_id=ref,
                    component=policy.shared_name if shared else policy.individual_name,
                    scope=("SHARED" if shared else "INDIVIDUAL") if ch else "NO_HIS",
                    reduce_category=categories.get(base.site(raw), "") if ch else "",
                    review_flags="",
                    exception_kind="",
                    decision_id="",
                )
                yield row
        if reference_sites is not None and sites != reference_sites:
            raise ValueError(f"{sample} 的共享链 HIS 位点集合不一致，不能合并确认")
        reference_sites = sites


def assess_shared(members, flags, pkas):
    """只用严格多数定位少数结构，不以投票方式选择质子化状态。"""
    alerts = set()
    ph = Decimal(members[0]["pH"])
    if max(pkas) - min(pkas) >= 1:
        alerts.add("PKA_SPREAD_GE_1")
    if min(pkas) <= ph <= max(pkas) and min(pkas) != max(pkas):
        alerts.add("PH_CROSSING")
    if len({r["suggested_state"] for r in members}) > 1:
        alerts.add("MIXED_SUGGESTIONS")
    if len({r["reduce_state"] for r in members}) > 1:
        alerts.add("REDUCE_DISAGREEMENT")
    patterns = [
        (r["suggested_state"], r["reduce_state"], r["reduce_category"], tuple(sorted(f)))
        for r, f in zip(members, flags)
    ]
    common, n = Counter(patterns).most_common(1)[0]
    center = median(pkas)
    if n < len(members):
        alerts.add("MIXED_EVIDENCE")
    for pattern, pka, local in zip(patterns, pkas, flags):
        if 2 * n > len(members) and pattern != common:
            local.add("MINORITY_PATTERN")
        if abs(pka - center) >= 1:
            local.add("PKA_OUTLIER_GE_1")
    return alerts


def decision(members):
    first = members[0]
    shared = first["scope"] == "SHARED"
    pkas = [Decimal(row["pka"]) for row in members]
    flags = []
    for row in members:
        local = set(filter(None, row["flags"].split("|")))
        if row["reduce_category"] in CATEGORY_FLAGS:
            local.add(CATEGORY_FLAGS[row["reduce_category"]])
        if not row["suggested_state"]:
            local.add("NO_SUGGESTION")
        flags.append(local)
    alerts = assess_shared(members, flags, pkas) if shared else set()
    all_flags = alerts.union(*flags)
    candidate = first["suggested_state"]
    if shared and (
        alerts - {"MIXED_EVIDENCE"}
        or all_flags & {"NO_SUGGESTION", "REDUCE_CLASH", "CHARGE_DISAGREEMENT"}
    ):
        candidate = ""
    identity = [(base.key(r), r["review_id"], r["reduce_category"]) for r in members]
    decision_id = digest(encode([first["component"], first["scope"], sorted(identity)]))
    outliers = []
    for row, local in zip(members, flags):
        kind = ""
        if local & {"MINORITY_PATTERN", "PKA_OUTLIER_GE_1"}:
            kind = "STRUCTURE_EXCEPTION"
            outliers.append(row["sample"])
        elif local or alerts:
            kind = "SITE_WARNING" if shared else "INDIVIDUAL_REVIEW"
        row.update(
            decision_id=decision_id,
            exception_kind=kind,
            review_flags="|".join(sorted(local | alerts)),
        )
    hints = []
    if not candidate:
        hints.append("需手填模板")
    if "REDUCE_CLASH" in all_flags:
        hints.append("检查碰撞与环朝向")
    if "NEAR_PH" in all_flags:
        hints.append("pKa 接近 pH")
    if "REDUCE_UNCERTAIN" in all_flags:
        hints.append("环朝向不确定")
    if outliers:
        hints.append("查看异常结构")
    if not shared:
        hints.append("两态分别复核")
    result = {k: first.get(k, "") for k in COLUMNS}
    result.update(
        sample="ALL" if shared else first["sample"],
        n_structures=str(len(members)),
        suggested_state=candidate,
        confirmed="PENDING",
        flags="|".join(sorted(all_flags)),
        pka_min=str(min(pkas)),
        pka_max=str(max(pkas)),
        review_hint="，".join(hints) or "复核建议",
        outlier_samples="|".join(outliers),
        decision_id=decision_id,
    )
    return result


def summarize(directory, records, policy):
    details = list(details_for(directory, records, policy))
    groups = defaultdict(list)
    for row in details:
        if row["chain"]:
            group = (0, *base.site(row)) if row["scope"] == "SHARED" else (1, *base.key(row))
            groups[group].append(row)
    decisions = [decision(groups[k]) for k in sorted(groups)]
    flagged = [{k: row[k] for k in EXCEPTION_COLUMNS} for row in details if row["exception_kind"]]
    flagged.sort(
        key=lambda r: (
            r["exception_kind"] != "STRUCTURE_EXCEPTION",
            r["chain"],
            int(r["pdb_resseq"]),
            r["sample"],
            r["system"],
        )
    )
    reports = {
        DETAILS: base.serialize(details, DETAIL_COLUMNS),
        EXCEPTIONS: base.serialize(flagged, EXCEPTION_COLUMNS),
    }
    return decisions, details, reports
