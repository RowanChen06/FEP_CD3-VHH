"""在 Amber 原子编号与原始 PDB 位点间建立对应，并比较初态及四轮末态的几何。
用周期晶胞最短距离处理跨边界的原子对；角度由连续的最短键向量计算。
"""

import math
import re
from collections import defaultdict
from itertools import product

from fep_common import require

from . import ROUNDS

# min3 对应 min3_sd，保留原有末态列名 after，现对应第五帧 min4。
FRAMES = ("before", *tuple(ROUNDS.values())[:-1], "after")
PAIR_FIELDS = (
    "kind",
    "region",
    "atom_1",
    "atom_2",
    "amber_atom_1",
    "amber_atom_2",
    *(f"{frame}_A" for frame in FRAMES),
    "review_after",
)
ION_FIELDS = (
    "species",
    "atom_index",
    *(f"{frame}_{part}_A" for frame in FRAMES for part in ("cd3", "vhh")),
    "at_interface_after",
    "review_after",
)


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
        row["review_after"] = int(bool(row["after_flags"]))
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
    """仅追踪建模时已标注的界面离子，逐帧重新定位两侧最近重原子。"""
    flagged = [r for r in ions if r["at_interface"] == "1"]
    if not flagged:
        return []
    groups = [[], []]
    for a, (i, _) in atoms.items():
        if not hydrogen(top.atom_names[a]) and rows[i]["resname"] != "NME":
            groups[int(rows[i]["pdb_chain"] == "H")].append(a)
    records = []
    for ion in flagged:
        index = int(ion["atom_index"]) - 1
        require(
            top.residue_starts[len(rows)] <= index < len(top.atom_names)
            and top.atom_names[index].upper() == ion["species"].upper(),
            "初始离子与拓扑不符",
        )
        values = [
            min(cell.distance(state.coordinates, index, a) for a in group)
            for state, cell in frames
            for group in groups
        ]
        at_interface = max(values[-2:]) <= cfg["interface_radius_angstrom"]
        review = at_interface or min(values[-2:]) < cfg["ion_solute_min_angstrom"]
        records.append(
            dict(
                zip(
                    ION_FIELDS,
                    (
                        ion["species"],
                        index + 1,
                        *(f"{v:.4f}" for v in values),
                        int(at_interface),
                        int(review),
                    ),
                    strict=True,
                )
            )
        )
    return records
