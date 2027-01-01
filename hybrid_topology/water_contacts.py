"""只读检查 A 水盒中的突变残基。对 A 原构象及移植后的 B 各算一次，按 A 水氧编号合并。

重原子使用对应物理拓扑中的 Amber 12–6 系数。含氢短接触单独检查，不把氢键当成
重原子重叠。这里的能量只是单对排斥筛查值，不是自由能或完整的非键能。
"""

import math
from collections import defaultdict

import numpy as np
from fep_common import require

from .ion_pairs import _squared_distances
from .validation import lj_coefficients

CONTACT_FIELDS = (
    "oxygen",
    "water_residue",
    "endpoint",
    "residue",
    "resname",
    "atom",
    "atom_name",
    "water_atom",
    "water_name",
    "distance_A",
    "lj_kcal",
    "severity",
    "cause",
)


def inventory(a):
    """严格按拓扑读取 O、H1、H2。仅支持同一种三点水及单原子 Na⁺、Cl⁻。"""
    waters = []
    for res in a.parm.residues[a.residues :]:
        if res.name.upper() in {"NA+", "CL-"} and len(res.atoms) == 1:
            continue
        require(
            res.name == "WAT"
            and [x.atomic_number for x in res.atoms] == [8, 1, 1]
            and all(h in res.atoms[0].bond_partners for h in res.atoms[1:]),
            f"溶剂残基 {res.idx + 1} 不是标准三点水，不能安全移水",
        )
        waters.append([x.idx for x in res.atoms])
    require(waters, "A/B 物理端点缺少三点水")
    ids = np.asarray(waters, dtype=int)
    types = np.asarray(a.parm.parm_data["ATOM_TYPE_INDEX"])[ids]
    require(np.all(types == types[0]), "水分子非键类型不统一")
    # 允许水跨越周期边界，拒绝损坏的分子及不完整的重启。
    hh = _squared_distances(a.box, a.xyz[ids[:, 1]] - a.xyz[ids[:, 2]], 2.0)
    require(np.all((hh >= 1.2**2) & (hh < 2.0**2)), "水分子的 H–H 几何异常")
    lengths = _squared_distances(a.box, a.xyz[ids[:, 1:]] - a.xyz[ids[:, :1]], 1.2)
    require(np.all((lengths >= 0.8**2) & (lengths <= 1.2**2)), "水分子的 O–H 几何异常")
    return ids


def by_oxygen(contacts):
    groups = defaultdict(list)
    for row in contacts:
        groups[row["oxygen"]].append(row)
    return dict(sorted(groups.items()))


def _record(a, oxygen, end, atom, w, distance, severity, cause, lj=""):
    water = a.parm.atoms[w]
    res = atom.residue
    return dict(
        oxygen=int(oxygen + 1),
        water_residue=water.residue.idx + 1,
        endpoint=end,
        residue=res.idx + 1,
        resname=res.name,
        atom=atom.idx + 1,
        atom_name=atom.name,
        water_atom=int(w + 1),
        water_name=water.name,
        distance_A=round(distance, 6),
        lj_kcal=lj,
        severity=severity,
        cause=cause,
    )


def contacts(a, b, placed, cfg, waters=None):
    """编号从 1 开始。B 侧溶质用 B 编号，所有水均用 A 编号，绝不拼接 B 的水盒。"""
    ids = inventory(a) if waters is None else waters
    b_oxygen = next((r.atoms[0] for r in b.parm.residues[b.residues :] if r.name == "WAT"), None)
    require(b_oxygen is not None and b_oxygen.atomic_number == 8, "B 缺少水氧类型")
    oxy = a.xyz[ids[:, 0]]
    hard = cfg["clash_review_angstrom"]
    hcut = cfg["hard_hydrogen_A"]
    lj_cut = cfg["lj_review_kcal"]
    out = []
    ow = None
    for end, system, xyz, changed, water in (
        ("A", a, a.xyz, placed.changed_a, ids[0, 0]),
        ("B", b, placed.xyz, placed.changed_b, b_oxygen.idx),
    ):
        parm = system.parm
        types = parm.parm_data["ATOM_TYPE_INDEX"]
        ot = types[water] - 1
        coeff = lj_coefficients(parm, (ot, ot))
        require(ow is None or np.allclose(ow, coeff, rtol=1e-8, atol=0), "A/B 水氧参数不一致")
        ow = coeff
        for i in sorted(changed):
            atom = parm.atoms[i]
            heavy = atom.atomic_number > 1
            radius = hcut + 1.2
            if heavy:
                c12, c6 = lj_coefficients(parm, (types[i] - 1, ot))
                require(c12 >= 0 and c6 >= 0, "不支持负的 LJ 系数")
                # 解 c12/r^12 - c6/r^6 = lj_cut；不依赖经验半径截断。
                limit = (
                    (2 * c12 / (math.hypot(c6, 2 * math.sqrt(c12 * lj_cut)) + c6)) ** (1 / 6)
                    if c12
                    else 0
                )
                radius = max(radius, limit, hard)
            d2 = _squared_distances(a.box, oxy - xyz[i], radius)
            for j in np.flatnonzero(d2 <= radius**2 + 1e-10):
                o = ids[j, 0]
                if heavy:
                    d = math.sqrt(d2[j])
                    inv = max(d, 1e-6) ** -6
                    lj = inv * (c12 * inv - c6)
                    if d < hard or lj >= lj_cut:
                        level = "BLOCK" if d < hard or lj >= cfg["lj_block_kcal"] else "REVIEW"
                        out.append(
                            _record(
                                a,
                                o,
                                end,
                                atom,
                                o,
                                d,
                                level,
                                "DISTANCE" if d < hard else "LJ",
                                round(float(lj), 5),
                            )
                        )
                others = ids[j, 1:] if heavy else ids[j]
                ds = _squared_distances(a.box, a.xyz[others] - xyz[i], hcut)
                for k in np.flatnonzero(ds < hcut**2):
                    out.append(
                        _record(a, o, end, atom, others[k], math.sqrt(ds[k]), "BLOCK", "HYDROGEN")
                    )
    return sorted(out, key=lambda r: (r["oxygen"], r["severity"], r["distance_A"], r["endpoint"]))
