"""在 Amber 原子编号与原始 PDB 位点间建立对应，并比较初态及两轮末态的几何。
用周期晶胞最短距离处理跨边界的原子对，角度由连续的最短键向量计算。
"""

import math
import re
from collections import defaultdict
from itertools import product

from fep_common import require

from leap_build.quality import IONS

from . import ROUNDS

# 初态与每一轮使用明确列名，便于跨表核对。
FRAMES = ("build", *ROUNDS)
PAIR_FIELDS = (
    "kind",
    "region",
    "atom_1",
    "atom_2",
    "amber_atom_1",
    "amber_atom_2",
    *(f"{frame}_A" for frame in FRAMES),
    "review_min2",
)
ION_FIELDS = (
    "species",
    "atom_index",
    *(f"{frame}_{part}_A" for frame in FRAMES for part in ("cd3", "vhh")),
    "min2_cd3_site",
    "min2_vhh_site",
    "min2_solute_site",
    "min2_solute_A",
    "min2_ion_atom",
    "min2_ion_A",
    "at_interface_build",
    "at_interface_min2",
    "solute_short_min2",
    "ion_short_min2",
    "review_min2",
)
WATER_FIELDS = ("water_oxygen", "solute_atom", "solute_site", "distance_A")


def site(row):
    return f"{row['pdb_chain']}{row['pdb_resseq']}"


def atom_map(top, rows):
    return {
        j: (i, f"{site(row)}.{top.atom_names[j]}")
        for i, row in enumerate(rows)
        for j in range(top.residue_starts[i], top.residue_starts[i + 1])
    }


def hydrogen(name):
    return name.lstrip("0123456789").startswith("H")


def neighbors(cell, xyz, indices, radius):
    """分数坐标网格。基于倒格矢长度选择网格宽度，同时支持直角和截角八面体盒。"""
    sizes = [max(1, int(1 / (radius * n))) for n in cell.reciprocal_norms]

    def bucket(i):
        x, y, z = xyz[3 * i : 3 * i + 3]
        w = z / cell.cz
        v = (y - cell.cy * w) / cell.by
        u = (x - cell.bx * v - cell.cx * w) / cell.ax
        return tuple(math.floor(q * n) % n for q, n in zip((u, v, w), sizes))

    grid = defaultdict(list)
    for i in indices:
        grid[bucket(i)].append(i)

    def search(i):
        choices = [{(q + s) % n for s in (-1, 0, 1)} for q, n in zip(bucket(i), sizes)]
        for key in product(*choices):
            for j in grid.get(key, ()):
                if j != i and (d := cell.distance(xyz, i, j)) <= radius:
                    yield j, d

    return search


def _vector(frame, a, b):
    state, cell = frame
    xyz = state.coordinates
    x, y, z = (xyz[3 * b + i] - xyz[3 * a + i] for i in range(3))
    if math.hypot(x, y, z) <= cell.fast_radius:
        return x, y, z
    w = z / cell.cz
    v = (y - w * cell.cy) / cell.by
    u = (x - v * cell.bx - w * cell.cx) / cell.ax
    distance = cell.distance(xyz, a, b)
    ranges = []
    for f, n in zip((u, v, w), cell.reciprocal_norms):
        bound = distance * n + 1e-10
        ranges.append(range(math.ceil(f - bound), math.floor(f + bound) + 1))
    return min(
        (
            (x - i * cell.ax - j * cell.bx - k * cell.cx, y - j * cell.by - k * cell.cy, z - k * cell.cz)
            for i, j, k in product(*ranges)
        ),
        key=lambda r: math.hypot(*r),
    )


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def ss_angles(frame, atoms):
    """返回两端 CB–SG–SG 夹角和有符号 CB–SG–SG–CB 二面角 χ3。"""
    a, b, c, d = atoms
    left, middle, right = [_vector(frame, i, j) for i, j in ((a, b), (b, c), (c, d))]
    n1, n2 = _cross(left, middle), _cross(middle, right)
    require(math.hypot(*n1) > 1e-10 and math.hypot(*n2) > 1e-10, "二硫键原子重合或共线，无法确定 χ3")
    angles = [
        math.degrees(math.atan2(math.hypot(*n), -_dot(v, middle))) for n, v in ((n1, left), (n2, right))
    ]
    chi3 = math.degrees(math.atan2(_dot(_cross(n1, n2), middle) / math.hypot(*middle), _dot(n1, n2)))
    return (*angles, chi3)


def distances(frames, a, b):
    return [cell.distance(state.coordinates, a, b) for state, cell in frames]


def link_geometry(top, rows, frames, cfg):
    index = {site(row): i for i, row in enumerate(rows)}
    result = []
    for i, row in enumerate(rows):
        if i and rows[i - 1]["pdb_chain"] == row["pdb_chain"]:
            result.append(("C-N", i - 1, i, "C", "N"))
        other = row["disulfide_partner_pdb"]
        if other and i < index[other]:
            result.append(("SG-SG", i, index[other], "SG", "SG"))
    records = []
    for kind, i, j, left, right in result:
        ss = kind == "SG-SG"
        a, b = top.atom(i, left), top.atom(j, right)
        limits = cfg["disulfide_range_angstrom" if ss else "peptide_range_angstrom"]
        row = dict(link=kind, site_i=site(rows[i]), site_j=site(rows[j]), amber_i=i + 1, amber_j=j + 1)
        for label, frame, d in zip(FRAMES, frames, distances(frames, a, b), strict=True):
            flags = [] if limits[0] <= d <= limits[1] else ["LENGTH"]
            row[label + "_A"] = f"{d:.4f}"
            angles = ("", "", "")
            if ss:
                angles = ss_angles(frame, (top.atom(i, "CB"), a, b, top.atom(j, "CB")))
                lo, hi = cfg["cb_sg_sg_range_deg"]
                if not all(lo <= value <= hi for value in angles[:2]):
                    flags.append("ANGLE")
                if abs(abs(angles[2]) - 90) > cfg["chi3_deviation_deg"]:
                    flags.append("CHI3")
            for name, value in zip(("cb_sg_sg", "sg_sg_cb", "chi3"), angles):
                row[f"{label}_{name}_deg"] = f"{value:.3f}" if ss else ""
            row[label + "_flags"] = "|".join(flags)
        row["review_min2"] = int(bool(row["min2_flags"]))
        records.append(row)
    return records


def leap_pairs(top, rows, warnings):
    """LEaP 的日志使用 leap_resseq，不能直接当作拓扑内残基编号。"""
    by_leap = {int(r["leap_resseq"]): i for i, r in enumerate(rows)}
    require(len(by_leap) == len(rows), "LEaP 残基号有重复")
    pairs = set()
    for warning in warnings:
        if warning["code"] != "CLOSE_CONTACT":
            continue
        fields = re.findall(r"\.R<\S+\s+(\d+)>\.A<(\S+)\s+\d+>", warning["message"])
        require(len(fields) == 2, f"无法识别原始短接触 {warning['message']}")
        a, b = sorted(top.atom(by_leap[int(index)], name) for index, name in fields)
        require(a != b, "原始短接触的两个原子重复")
        pairs.add((a, b))
    return sorted(pairs)


def pair_records(kind, pairs, atoms, rows, frames, cutoff):
    output = []
    for a, b in pairs:
        i, first = atoms[a]
        j, second = atoms[b]
        vhh = [rows[k]["pdb_chain"] == "H" for k in (i, j)]
        region = "VHH" if all(vhh) else "interface" if any(vhh) else "CD3"
        d = distances(frames, a, b)
        output.append(
            dict(
                zip(
                    PAIR_FIELDS,
                    (
                        kind,
                        region,
                        first,
                        second,
                        a + 1,
                        b + 1,
                        *(f"{x:.4f}" for x in d),
                        int(d[-1] < cutoff),
                    ),
                    strict=True,
                )
            )
        )
    return output


def his_pairs(top, rows, atoms, frames, cutoff):
    """取各帧中所有跨链 HIS 环短接触的并集，能区分原有与新出现的异常。"""
    if len({r["pdb_chain"] for r in rows}) < 2:
        return []
    heavy = [a for a in atoms if not hydrogen(top.atom_names[a])]
    rings = [
        top.atom(i, name)
        for i, row in enumerate(rows)
        if row["resname"] == "HIS"
        for name in ("CG", "CD2", "CE1", "ND1", "NE2")
    ]
    pairs = set()
    for state, cell in frames:
        search = neighbors(cell, state.coordinates, heavy, cutoff)
        for a in rings:
            for b, d in search(a):
                if d < cutoff and rows[atoms[a][0]]["pdb_chain"] != rows[atoms[b][0]]["pdb_chain"]:
                    pairs.add(tuple(sorted((a, b))))
    return sorted(pairs)


def interface_ions(top, rows, atoms, frames, ions, cfg):
    """每帧筛查全部离子，只展开界面或短接触候选。游离态不填 CD3 距离。"""
    expected = {
        top.residue_starts[i]: IONS[name.upper()]
        for i, name in enumerate(top.residue_names)
        if i >= top.solute_nres and name.upper() in IONS
    }
    registered = {int(row["atom_index"]) - 1: row["species"] for row in ions}
    require(
        len(registered) == len(ions) and registered == expected,
        "初始离子清单与拓扑不符",
    )
    if not expected:
        return []
    cutoff = cfg["interface_radius_angstrom"]
    solute_cut = cfg["ion_solute_min_angstrom"]
    ion_cut = cfg["ion_ion_min_angstrom"]
    heavy = [j for j in atoms if not hydrogen(top.atom_names[j])]
    groups = {
        j: "vhh" if rows[atoms[j][0]]["pdb_chain"] == "H" else "cd3"
        for j in heavy
        if rows[atoms[j][0]]["resname"] != "NME"
    }
    sides = [[j for j in groups if groups[j] == key] for key in ("cd3", "vhh")]
    candidates = {int(r["atom_index"]) - 1 for r in ions if r["at_interface"] == "1"}
    for state, cell in frames:
        search = neighbors(cell, state.coordinates, heavy, max(cutoff, solute_cut))
        other = neighbors(cell, state.coordinates, expected, ion_cut)
        for i in expected:
            if i in candidates:
                continue
            near = list(search(i))
            if (
                any(d < solute_cut for _, d in near)
                or len({groups[j] for j, d in near if j in groups and d <= cutoff}) == 2
                or any(d < ion_cut for _, d in other(i))
            ):
                candidates.add(i)

    def nearest(frame, i, indices):
        state, cell = frame
        return min(
            ((cell.distance(state.coordinates, i, j), j) for j in indices if i != j),
            default=(math.inf, None),
        )

    records = []
    for i in sorted(candidates):
        row = dict(species=expected[i], atom_index=i + 1)
        for name, frame in zip(FRAMES, frames, strict=True):
            cd3, vhh = (nearest(frame, i, side) for side in sides)
            for key, (d, j) in (("cd3", cd3), ("vhh", vhh)):
                row[f"{name}_{key}_A"] = f"{d:.4f}" if j is not None else ""
                if name == "min2":
                    row[f"min2_{key}_site"] = atoms[j][1] if j is not None else ""
            if name in ("build", "min2"):
                row[f"at_interface_{name}"] = int(max(cd3[0], vhh[0]) <= cutoff)
        distance, atom = nearest(frames[-1], i, heavy)
        separation, other = nearest(frames[-1], i, expected)
        row.update(
            min2_solute_site=atoms[atom][1],
            min2_solute_A=f"{distance:.4f}",
            min2_ion_atom=other + 1 if other is not None else "",
            min2_ion_A=f"{separation:.4f}" if other is not None else "",
            solute_short_min2=int(distance < solute_cut),
            ion_short_min2=int(separation < ion_cut),
            review_min2=int(row["at_interface_min2"] or distance < solute_cut or separation < ion_cut),
        )
        records.append(row)
    return records


def water_contacts(top, atoms, frame, cutoff):
    """用周期网格筛出末态水氧与溶质重原子的近距离重叠，不把水氢当作独立碰撞。"""
    state, cell = frame
    heavy = [j for j in atoms if not hydrogen(top.atom_names[j])]
    search = neighbors(cell, state.coordinates, heavy, cutoff)
    records = []
    for i in range(top.solute_nres, len(top.residue_names)):
        if top.residue_names[i].upper() in IONS:
            continue
        oxygen = top.atom(i, "O")
        for j, dist in search(oxygen):
            if dist < cutoff:
                records.append(
                    dict(
                        water_oxygen=oxygen + 1,
                        solute_atom=j + 1,
                        solute_site=atoms[j][1],
                        distance_A=f"{dist:.4f}",
                    )
                )
    return records
