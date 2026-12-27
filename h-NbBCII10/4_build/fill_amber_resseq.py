"""第 4 步的编号回填模块，由 run_leap_build.py 自动调用。
匹配 PDB、LEaP 与 Amber 拓扑，检查相对坐标，再向第 4 步写入完整编号表。"""

from itertools import combinations
from math import dist

from amber_io import base_name, check_topology
from fep_common import require, write_csv


def fill_amber_resseq(case, rows, pdb, matched, top, state, destination):
    require(len(rows) == len(pdb) == top.solute_nres, "Wrong number of solute residues")
    anchors, filled = [], []
    for i, (site, original) in enumerate(pdb.items()):
        row = rows[i]
        require(
            (row["pdb_chain"], int(row["pdb_resseq"]), " ") == site,
            f"Residue ordering mismatch: {site}",
        )
        name = base_name(top.residue_names[i])
        require(name == original.name, f"Incorrect template at {site}")
        anchor = "N" if name == "NME" else "CA"
        j = 3 * top.atom(i, anchor)
        anchors.append((site, original.atoms[anchor], state.coordinates[j : j + 3]))
        filled.append(
            dict(row, leap_resseq=matched[site].number, amber_resseq=i + 1, amber_resname=name)
        )
    # 通常溶剂化只产生整体平移，先线性核对。若整体有旋转，再逐对核对距离。
    _, p0, x0 = anchors[0]
    shift = tuple(x - p for p, x in zip(p0, x0))
    if not all(dist(tuple(x - p for p, x in zip(pa, xa)), shift) <= 0.01 for _, pa, xa in anchors):
        for (a, pa, xa), (b, pb, xb) in combinations(anchors, 2):
            require(abs(dist(pa, pb) - dist(xa, xb)) <= 0.02, f"Coordinate mismatch at {a}, {b}")
    # 第 3 步保留 CD3-NME。H 链使用自由羧基，LEaP 可在此处补上 OXT。
    last = len(rows) - 1
    require(rows[last]["pdb_chain"] == "H", "VHH 末端缺失")
    carbon = top.atom(last, "C")
    oxygen = top.atom(last, "OXT")
    require(
        any({a, b} == {carbon, oxygen} for a, b, _ in top.heavy_bonds), "VHH C 末端缺少 C–OXT 键"
    )
    for i, site in enumerate(pdb):
        names = top.atom_names[top.residue_starts[i] : top.residue_starts[i + 1]]
        require(
            len(names) == len(set(names)) and set(names) == matched[site].atoms.keys(),
            f"正式拓扑与检查阶段原子清单不一致 {site}",
        )
        require(i == last or "OXT" not in names, f"非 VHH 末端出现 OXT {site}")
    check_topology(case, top, filled)
    write_csv(destination, filled)
