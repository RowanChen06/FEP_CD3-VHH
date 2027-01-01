"""按本支已确认的 A 水氧编号移动整颗水，重查两端并记录可回放的坐标和原子映射。

构建和第 11 步端点复核都从上游原件独立生成坐标。不能改写缓存中的 A、原始 NPT、
离子坐标或水分子数。所有编号对外从 1 开始。
"""

from copy import copy
from dataclasses import replace

import numpy as np
from fep_common import require

from .ion_pairs import ions
from .ion_review import fingerprint
from .water_contacts import by_oxygen, contacts, inventory
from .water_sites import heavy, verify_site


def with_coordinates(a, xyz):
    """ParmEd 的坐标 setter 会写入每个原子，必须使用独立的拓扑副本。"""
    parm = copy(a.parm)
    # AmberParm.__copy__ 会重建类型对象，拼接 B 时 ParmEd 可能给相同类型另起名字。
    # 与 Structure 切片一致，沿用原来的只读类型。仅坐标属于本支的副本。
    for src, dst in zip(a.parm.atoms, parm.atoms, strict=True):
        dst.atom_type = src.atom_type
    parm.coordinates = xyz
    return replace(a, parm=parm, xyz=xyz)


def apply(a, b, placed, cfg, approval):
    require(approval and approval.get("source_id"), "缺少已确认的水分子记录")
    ids = inventory(a)
    require(len(ids) == approval["count"], "A 端实际水数与确认表不一致")
    before = contacts(a, b, placed, cfg, ids)
    groups = by_oxygen(before)
    decisions = approval["decisions"]
    require(
        list(groups) == [d["oxygen"] for d in decisions]
        and bool(approval["clearance"]) == (not groups),
        "实际冲突水与确认表不一致",
    )
    applied = []
    audit = dict(
        count=len(ids),
        lambda0_count=len(ids),
        lambda1_count=len(ids),
        review_id=fingerprint(approval),
        moves=applied,
        kept=[],
    )
    if not groups:
        return a, audit, before, before
    lookup = {int(row[0] + 1): row for row in ids}
    solutes = np.concatenate((heavy(a, a.xyz), heavy(b, placed.xyz)))
    ion_xyz = a.xyz[np.concatenate(ions(a, cfg))]
    destinations = []
    xyz = a.xyz.copy()
    for choice in decisions:
        oxygen = choice["oxygen"]
        group = groups[oxygen]
        require(
            choice["decision_id"] and choice["contact_id"] == fingerprint(group),
            f"水氧 {oxygen} 实际接触与确认明细不符",
        )
        if choice["action"] == "KEEP":
            require(all(c["severity"] == "REVIEW" for c in group), "无法保留严重重叠水")
            audit["kept"].append(oxygen)
            continue
        require(choice["action"] == "MOVE" and choice["site"] > 0, "未选择移水位置")
        new = np.asarray(choice["destination"], dtype=float)
        original = lookup[oxygen]
        verify_site(a, ids, original, new, solutes, ion_xyz, destinations, cfg)
        xyz[original] = new
        destinations.append(new)
        applied.append(
            dict(
                oxygen=oxygen,
                site=choice["site"],
                source_atoms=(original + 1).tolist(),
                old=a.xyz[original].tolist(),
                new=new.tolist(),
            )
        )
    moved = with_coordinates(a, xyz) if applied else a
    after = contacts(moved, b, placed, cfg, ids)
    require(
        after == [r for r in before if r["oxygen"] in audit["kept"]],
        "移水后仍有未获批准的重叠或出现新的短接触",
    )
    return moved, audit, before, after


def map_moves(rows, audit):
    """同一整颗水必须为两端共用，改变坐标来源标识但绝不改变角色或掩码。"""
    wanted = {i for move in audit["moves"] for i in move["source_atoms"]}
    mapping = {}
    count = 0
    for row in rows:
        if row["hybrid_resname"] != "WAT":
            continue
        count += 1
        require(
            row["role"] == "shared"
            and row["lambda0_atom"]
            and row["lambda1_atom"]
            and row["lambda0_atom"] == row["source_a_atom"],
            "水分子未被两端完整共享",
        )
        src = row["source_a_atom"]
        if src in wanted:
            row["coordinate_source"] = "A_water_relocated"
            mapping[src] = row["hybrid_atom"]
    require(count == 3 * audit["count"] and wanted == mapping.keys(), "混合体系缺少水原子")
    for move in audit["moves"]:
        move["hybrid_atoms"] = [mapping[i] for i in move["source_atoms"]]
