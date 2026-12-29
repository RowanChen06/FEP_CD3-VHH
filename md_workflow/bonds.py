"""第 6 步的键长复核。按拓扑平衡键长检查末态，区分溶质重原子键、含氢共价键和水。
保留每类偏差最大的一对以及全部超限项，供升温启用 SHAKE 前检查。
"""

import math
import re
from array import array
from bisect import bisect_right
from collections import Counter
from itertools import chain

from amber_io import amber_float
from fep_common import require

from .geometry import hydrogen


def bonds_with_hydrogen(path, top):
    """补读 Amber 拓扑的含氢键表，含水分子 H–H 距离项。原子编号存为 3 倍偏移量。"""
    fields = {
        "POINTERS": array("i"),
        "BOND_EQUIL_VALUE": array("d"),
        "BONDS_INC_HYDROGEN": array("i"),
    }
    data = None
    width = 0
    with path.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith("%FLAG "):
                data = fields.get(line.split()[1])
                width = 0
            elif data is not None and line.startswith("%FORMAT"):
                match = re.match(r"%FORMAT\(\s*\d+\s*[IED](\d+)", line, re.I)
                require(match, f"无法读取键表字段 {line.strip()}")
                width = int(match[1])
                convert = int if data.typecode == "i" else amber_float
            elif data is not None and not line.startswith("%") and line.strip():
                require(width > 0, "键表缺少有效的字段宽度")
                line = line.rstrip()
                data.extend(convert(line[i : i + width]) for i in range(0, len(line), width))

    n = len(top.atom_names)
    pointers = fields["POINTERS"]
    table, lengths = fields["BONDS_INC_HYDROGEN"], fields["BOND_EQUIL_VALUE"]
    require(
        len(pointers) >= 3 and pointers[0] == n and 3 * pointers[2] == len(table) > 0,
        "拓扑含氢键数或原子数与 POINTERS 不一致",
    )
    it = iter(table)
    for a, b, k in zip(it, it, it, strict=True):
        require(
            0 <= a < 3 * n
            and 0 <= b < 3 * n
            and a != b
            and a % 3 == b % 3 == 0
            and 1 <= k <= len(lengths)
            and math.isfinite(lengths[k - 1])
            and lengths[k - 1] > 0,
            "含氢键的原子偏移或平衡长度无效",
        )
        i, j = a // 3, b // 3
        a_h, b_h = hydrogen(top.atom_names[i]), hydrogen(top.atom_names[j])
        require(a_h or b_h, "含氢键表出现两个重原子")
        if i < top.residue_starts[top.solute_nres]:
            kind = "solute_XH"
        else:
            kind = "water_HH" if a_h and b_h else "water_OH"
        yield kind, i, j, lengths[k - 1]


def check_bonds(path, top, atoms, frame, cfg):
    """统计各类键数及偏差。坐标使用周期最短距离，不修改拓扑和坐标。"""
    state, cell = frame
    count, flagged, worst = Counter(), Counter(), {}
    outliers = []
    heavy = (("solute_heavy", *bond) for bond in top.heavy_bonds)
    for kind, i, j, target in chain(heavy, bonds_with_hydrogen(path, top)):
        key = "heavy" if kind == "solute_heavy" else "hydrogen"
        limit = cfg[f"{key}_bond_deviation_angstrom"]
        length = cell.distance(state.coordinates, i, j)
        delta = abs(length - target)
        item = (delta, kind, i, j, target, length, limit)
        count[kind] += 1
        if kind not in worst or delta > worst[kind][0]:
            worst[kind] = item
        if delta > limit:
            flagged[kind] += 1
            outliers.append(item)

    def label(i):
        if i in atoms:
            return atoms[i][1]
        residue = bisect_right(top.residue_starts, i) - 1
        return f"{top.residue_names[residue]}:{residue + 1}.{top.atom_names[i]}"

    # 有超限项的类别已经包含最坏原子对，避免重复。
    outliers.extend(row for kind, row in worst.items() if not flagged[kind])
    return [
        dict(
            kind=kind,
            checked_in_group=count[kind],
            flagged_in_group=flagged[kind],
            atom_1=label(i),
            atom_2=label(j),
            amber_atom_1=i + 1,
            amber_atom_2=j + 1,
            target_A=target,
            min2_A=round(length, 7),
            deviation_A=round(delta, 7),
            limit_A=limit,
            review_min2=int(delta > limit),
        )
        for delta, kind, i, j, target, length, limit in sorted(outliers, reverse=True)
    ]
