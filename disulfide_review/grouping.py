"""每个体系独立核对坐标，按共享链的每一对键、每个设计的每一对键分别汇总。

配对来源是调用者显式传入的规则。参考结构仅用于核对编号、序列与几何。
异常不改变共价连接关系，所有决定都从 PENDING 开始。
"""

import json
import math
import re
from collections import defaultdict
from dataclasses import asdict, dataclass
from hashlib import sha256

from .geometry import Pair, Structure, measure, pair_label, validate_pairs

EDITABLE = ("manual_decision", "confirmed", "note")
COLUMNS = (
    "component",
    "sample",
    "pair",
    "n_structures",
    "n_exceptions",
    "suggested_decision",
    *EDITABLE,
    "review_hint",
    "min_sg_A",
    "max_sg_A",
    "bound_sg_A",
    "free_sg_A",
    "reference_sg_A",
    "flags",
    "scope",
    "decision_id",
)
DETAIL_COLUMNS = (
    "sample",
    "system",
    "component",
    "pair",
    "sg_distance_A",
    "flags",
    "angle_cb1_sg1_sg2_deg",
    "angle_sg1_sg2_cb2_deg",
    "chi3_deg",
    "reference_sg_A",
    "delta_reference_A",
    "reference_chi3_deg",
    "reference_check",
    "role",
    "scope",
    "cif_sha256",
    "reference_sha256",
    "evidence_id",
    "decision_id",
)


@dataclass(frozen=True)
class ReviewPolicy:
    shared_chains: tuple[str, ...]
    shared_name: str = "shared"
    individual_name: str = "individual"
    warning: tuple[float, float] = (1.80, 2.30)
    limits: tuple[float, float] = (1.50, 2.50)

    def __post_init__(self):
        if not self.shared_chains or len(set(self.shared_chains)) != len(self.shared_chains):
            raise ValueError("共享链需要明确指定且不可重复")
        if not (
            0 < self.limits[0] <= self.warning[0] < self.warning[1] <= self.limits[1] < math.inf
        ):
            raise ValueError("距离提醒范围必须位于允许范围内")


@dataclass(frozen=True)
class BondInput:
    sample: str
    system: str
    role: str  # bound 或 free
    structure: Structure
    pairs: tuple[Pair, ...]


def digest(value):
    raw = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return sha256(raw.encode("utf-8")).hexdigest()


def checked_inputs(inputs, reference, policy):
    """检查两支的序列与配对、共享链与参考的一致性，不按最近邻重配。"""
    groups = defaultdict(dict)
    shared = set(policy.shared_chains)
    if {ch for ch, _ in reference.names} != shared:
        raise ValueError("参考结构应只含声明的共享链")
    for item in inputs:
        group = groups[item.sample]
        if (
            not item.sample
            or not item.system
            or item.role not in {"bound", "free"}
            or item.role in group
        ):
            raise ValueError(f"样本/体系为空或角色重复：{item.sample} {item.role}")
        group[item.role] = item
    if not groups:
        raise ValueError("没有待检查的结构")
    reference_pairs = None

    def natural_order(sample):
        return tuple(int(s) if s.isdigit() else s for s in re.split(r"(\d+)", sample))

    for sample in sorted(groups, key=natural_order):
        group = groups[sample]
        if group.keys() != {"bound", "free"} or group["bound"].system == group["free"].system:
            raise ValueError(f"{sample} 必须提供一份复合物和一份独立的游离态")
        bound, free = group["bound"], group["free"]
        antigen = {k: v for k, v in bound.structure.names.items() if k[0] in shared and v != "NME"}
        partner = {k: v for k, v in bound.structure.names.items() if k[0] not in shared}
        if antigen != {k: v for k, v in reference.names.items() if v != "NME"}:
            raise ValueError(f"{sample} 共享链与参考结构的序列或编号不一致")
        if not partner or partner != free.structure.names:
            raise ValueError(f"{sample} 两支的独立链序列或编号不一致")
        pairs = validate_pairs(bound.structure, bound.pairs)
        free_pairs = validate_pairs(free.structure, free.pairs)
        common = tuple(p for p in pairs if p[0][0] in shared and p[1][0] in shared)
        private = tuple(p for p in pairs if p[0][0] not in shared and p[1][0] not in shared)
        if len(pairs) != len(common) + len(private) or private != free_pairs:
            raise ValueError(f"{sample} 含跨组连接或复合物和游离态二硫键配对不一致")
        if reference_pairs is None:
            reference_pairs = validate_pairs(reference, common)
        if common != reference_pairs:
            raise ValueError(f"{sample} 共享链的配对与其他样本不一致")
        for pair in common:
            yield bound, pair, True
        for item in (bound, free):
            for pair in private:
                yield item, pair, False


def describe(inputs, reference, policy, cache=None):
    """仅当来源、配对、参考和筛查设置均未变化时，复用通过只读校验的逐结构几何。"""
    cached = cache or {}
    references = {}
    config = asdict(policy)
    rows = []
    for item, pair, shared in checked_inputs(inputs, reference, policy):
        ref_sha = reference.sha256 if shared else ""
        key = digest(
            [
                "geometry-v1",
                config,
                item.sample,
                item.system,
                item.role,
                item.structure.sha256,
                ref_sha,
                pair,
            ]
        )
        if key in cached:
            rows.append(dict(cached[key]))
            continue
        geometry = measure(item.structure, pair)
        distance = geometry.distance
        flags = []
        if distance < policy.warning[0]:
            flags.append("SHORT_SG")
        if distance > policy.warning[1]:
            flags.append("LONG_SG")
        if not policy.limits[0] <= distance <= policy.limits[1]:
            flags.append("OUTSIDE_LIMITS")
        ref = None
        if shared:
            if pair not in references:
                references[pair] = measure(reference, pair)
            ref = references[pair]
            if not policy.limits[0] <= ref.distance <= policy.limits[1]:
                flags.append("REFERENCE_MISMATCH")
        rows.append(
            dict(
                sample=item.sample,
                system=item.system,
                role=item.role,
                pair=pair_label(pair),
                component=policy.shared_name if shared else policy.individual_name,
                scope="SHARED" if shared else "DESIGN",
                sg_distance_A=f"{distance:.4f}",
                flags="|".join(flags),
                angle_cb1_sg1_sg2_deg=f"{geometry.angle_1:.2f}",
                angle_sg1_sg2_cb2_deg=f"{geometry.angle_2:.2f}",
                chi3_deg=f"{geometry.chi3:.2f}",
                reference_sg_A=f"{ref.distance:.4f}" if ref else "",
                delta_reference_A=f"{distance - ref.distance:+.4f}" if ref else "",
                reference_chi3_deg=f"{ref.chi3:.2f}" if ref else "",
                reference_check=("PAIR_GEOMETRY" if "REFERENCE_MISMATCH" not in flags else "REVIEW")
                if ref
                else "",
                cif_sha256=item.structure.sha256,
                reference_sha256=ref_sha,
                evidence_id=key,
            )
        )
    if not rows:
        raise ValueError("没有可复核的二硫键")
    return rows


def summarize(details):
    """从逐结构明细重建主表和异常表。决定的摘要覆盖全部成员及其证据，独立于行序。"""
    groups = defaultdict(list)
    for row in details:
        shared = row["scope"] == "SHARED"
        sample = "ALL" if shared else row["sample"]
        groups[not shared, sample, row["pair"]].append(row)
    result = []
    # 首份复合物已按链、残基号数值列出全部共享配对，之后按设计的自然顺序排列。
    for (individual, sample, pair), members in groups.items():
        first = members[0]
        distances = [r["sg_distance_A"] for r in members]
        issues = [r for r in members if r["flags"]]
        flags = {f for r in issues for f in r["flags"].split("|")}
        blocked = bool(flags & {"OUTSIDE_LIMITS", "REFERENCE_MISMATCH"})
        if blocked:
            hint = "超限或参考不符，暂停核查"
        elif issues:
            hint = f"复核 {len(issues)}/{len(members)} 处距离异常"
        else:
            hint = "两支分别测量，统一配对" if individual else "距离在提醒范围内"
        identity = digest(
            sorted(digest([r[k] for k in DETAIL_COLUMNS if k != "decision_id"]) for r in members)
        )
        for r in members:
            r["decision_id"] = identity
        by_role = {r["role"]: r["sg_distance_A"] for r in members} if individual else {}
        result.append(
            dict(
                component=first["component"],
                sample=sample,
                pair=pair,
                n_structures=str(len(members)),
                n_exceptions=str(len(issues)),
                suggested_decision="HOLD" if blocked else "KEEP",
                manual_decision="",
                confirmed="PENDING",
                note="",
                review_hint=hint,
                min_sg_A=min(distances, key=float),
                max_sg_A=max(distances, key=float),
                bound_sg_A=by_role.get("bound", ""),
                free_sg_A=by_role.get("free", ""),
                reference_sg_A=first["reference_sg_A"],
                flags="|".join(sorted(flags)),
                scope=first["scope"],
                decision_id=identity,
            )
        )
    exceptions = sorted(
        (r for r in details if r["flags"]),
        key=lambda r: (float(r["sg_distance_A"]), r["sample"], r["system"], r["pair"]),
    )
    return result, exceptions
