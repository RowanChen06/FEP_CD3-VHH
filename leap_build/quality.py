"""从正式拓扑和初始坐标检查水、离子、端基与关键键长。距离使用周期性最短距离。

水分子不参与距离循环。每对离子只算一次，输出坐标沿用 inpcrd 的精度。
几何异常只报告，结构身份或电荷错误会停止写出。
"""

import math
from collections import Counter
from itertools import combinations, product

from .config import AVOGADRO, WATER

IONS = {"NA+": "Na+", "NA": "Na+", "CL-": "Cl-", "CL": "Cl-"}
ION_FIELDS = (
    "species",
    "amber_resseq",
    "atom_index",
    "x_A",
    "y_A",
    "z_A",
    "nearest_solute_atom",
    "solute_min_A",
    "nearest_ion_atom",
    "ion_min_A",
    "cd3_min_A",
    "vhh_min_A",
    "at_interface",
    "flags",
)


def warning(code, message, source="topology", line="", severity="REVIEW"):
    return dict(source=source, line=line, severity=severity, code=code, message=message)


def distance_text(x):
    return f"{x:.4f}" if math.isfinite(x) else ""


def expected_charge(pdb):
    """标准蛋白模板的积分电荷。每条自由 N 端贡献 +1，NME 不带电，VHH 羧基贡献 −1。"""
    side_chains = {"ARG": 1, "LYS": 1, "HIP": 1, "ASP": -1, "GLU": -1}
    n_termini = len({site[0] for site in pdb})
    return n_termini - 1 + sum(side_chains.get(r.name, 0) for r in pdb.values())


def inspect_bath(top, state, cell, cfg, charge, pairs, log_volume):
    """核对离子数、单原子离子、水模型、周期盒和最终净电荷。"""
    counts = Counter()
    ions = []
    for i in range(top.solute_nres, len(top.residue_names)):
        label = top.residue_names[i].upper()
        start, end = top.residue_starts[i : i + 2]
        if label in IONS:
            if end != start + 1:
                raise ValueError(f"{label} 残基 {i + 1} 不是单原子离子")
            ions.append((i, start, IONS[label]))
            counts[IONS[label]] += 1
        elif label in {"WAT", "HOH", "TIP3", "TIP3P"} and end - start == WATER[cfg.water_model][2]:
            counts["water"] += 1
        else:
            raise ValueError(f"水模型或溶剂标签不匹配：{i + 1} {label}")
    na, cl = counts["Na+"], counts["Cl-"]
    if not counts["water"] or (na, cl) != (pairs + max(-charge, 0), pairs + max(charge, 0)):
        raise ValueError(f"溶质电荷 {charge} e 和 {pairs} 对盐与拓扑不符：{counts}")
    if abs(top.total_charge) > 0.02 or not math.isfinite(top.total_charge):
        raise ValueError(f"最终体系净电荷异常：{top.total_charge} e")
    angle = 109.47122 if cfg.box_shape == "truncated_octahedron" else 90.0
    if any(abs(a - angle) > 0.1 for a in state.box[3:]):
        raise ValueError(f"正式周期盒角度与 {cfg.box_shape} 不符：{state.box[3:]}")
    if not math.isclose(cell.volume, log_volume, rel_tol=0.005, abs_tol=0.1):
        raise ValueError(f"晶胞体积 {cell.volume:.3f} 与 LEaP 报告 {log_volume:.3f} 不符")
    unit = 1e27 / (AVOGADRO * cell.volume)
    return ions, dict(
        solute_charge_e=charge,
        final_charge_e=round(top.total_charge, 6),
        box_volume_A3=round(cell.volume, 3),
        probe_volume_A3=round(log_volume, 3),
        salt_pairs=pairs,
        counterion="Na+" if charge < 0 else "Cl-" if charge else "",
        counterions=abs(charge),
        na_count=na,
        cl_count=cl,
        water_count=counts["water"],
        realized_salt_M=round(pairs * unit, 6),
        mobile_ion_strength_M=round((na + cl) * unit / 2, 6),
    )


def ion_distances(top, rows, ions, state, cell, cfg):
    """界面离子须同时靠近 CD3 和 VHH。自由态界面字段留空，NME 不算界面。"""
    xyz = state.coordinates
    labels = []
    bound = any(row["pdb_chain"] != "H" for row in rows)
    for k, row in enumerate(rows):
        ch = row["pdb_chain"]
        group = "cap" if row["resname"] == "NME" else "vhh" if ch == "H" else "cd3"
        for j in range(top.residue_starts[k], top.residue_starts[k + 1]):
            atom = top.atom_names[j]
            if not atom.lstrip("0123456789").startswith("H"):
                labels.append((j, group, f"{ch}{row['pdb_resseq']}.{atom}"))
    alerts = []
    ion_min = {i: (math.inf, -1) for _, i, _ in ions}
    close = set()
    pair_count = 0
    for (_, i, _), (_, j, _) in combinations(ions, 2):
        d = cell.distance(xyz, i, j)
        ion_min[i] = min(ion_min[i], (d, j))
        ion_min[j] = min(ion_min[j], (d, i))
        if d < cfg.ion_ion_min_angstrom:
            pair_count += 1
            close.update((i, j))
            alerts.append(warning("ION_ION_SHORT", f"离子原子 {i + 1} 与 {j + 1} 距离 {d:.4f} Å"))
    records = []
    nearest = math.inf
    interface_counts = Counter()
    for k, i, species in ions:
        best = dict(vhh=math.inf, cd3=math.inf, cap=math.inf)
        closest, atom_label = math.inf, ""
        for j, group, label in labels:
            d = cell.distance(xyz, i, j)
            if d < closest:
                closest, atom_label = d, label
            if d < best[group]:
                best[group] = d
        nearest = min(nearest, closest)
        at_interface = max(best["cd3"], best["vhh"]) <= cfg.interface_radius_angstrom
        flags = []
        if at_interface:
            interface_counts[species] += 1
            flags.append("INTERFACE_ION")
            alerts.append(
                warning(
                    "INTERFACE_ION",
                    f"{species} 原子 {i + 1} 距 CD3 {best['cd3']:.4f} Å、VHH {best['vhh']:.4f} Å",
                )
            )
        if closest < cfg.ion_solute_min_angstrom:
            flags.append("ION_SOLUTE_SHORT")
            alerts.append(
                warning(
                    "ION_SOLUTE_SHORT",
                    f"{species} 原子 {i + 1} 至 {atom_label} 距离 {closest:.4f} Å",
                )
            )
        if i in close:
            flags.append("ION_ION_SHORT")
        d, other = ion_min[i]
        x, y, z = xyz[3 * i : 3 * i + 3]
        records.append(
            dict(
                species=species,
                amber_resseq=k + 1,
                atom_index=i + 1,
                x_A=f"{x:.7f}",
                y_A=f"{y:.7f}",
                z_A=f"{z:.7f}",
                nearest_solute_atom=atom_label,
                solute_min_A=distance_text(closest),
                nearest_ion_atom=other + 1 if other >= 0 else "",
                ion_min_A=distance_text(d),
                cd3_min_A=distance_text(best["cd3"]),
                vhh_min_A=distance_text(best["vhh"]),
                at_interface=int(at_interface) if bound else "",
                flags="|".join(flags),
            )
        )
    metrics = dict(
        min_ion_solute_A=distance_text(nearest),
        min_ion_ion_A=distance_text(min((x[0] for x in ion_min.values()), default=math.inf)),
        short_ion_pairs=pair_count,
        short_ion_solute=sum("ION_SOLUTE_SHORT" in r["flags"] for r in records),
        interface_na=interface_counts["Na+"] if bound else "",
        interface_cl=interface_counts["Cl-"] if bound else "",
    )
    return records, metrics, alerts


def protein_geometry(top, rows, state, cell, cfg):
    """初始肽键/封端与二硫键筛查范围沿用第 6 步。"""
    keys = [r["pdb_chain"] + r["pdb_resseq"] for r in rows]
    index = {key: i for i, key in enumerate(keys)}
    issues = []
    for i, r in enumerate(rows):
        if i and r["pdb_chain"] == rows[i - 1]["pdb_chain"]:
            d = cell.distance(state.coordinates, top.atom(i - 1, "C"), top.atom(i, "N"))
            if not 1.15 <= d <= 1.60:
                issues.append(warning("PEPTIDE_LENGTH", f"{keys[i - 1]}–{keys[i]} C–N {d:.4f} Å"))
        partner = r["disulfide_partner_pdb"]
        if partner and i < index[partner]:
            d = cell.distance(state.coordinates, top.atom(i, "SG"), top.atom(index[partner], "SG"))
            if not 1.80 <= d <= 2.30:
                issues.append(warning("SS_LENGTH", f"{keys[i]}–{partner} Sγ–Sγ {d:.4f} Å"))
    # 复核原先 HIS 评估中提示的跨链接触（例如 D89 附近）。每个环只报最近的一对。
    if len({r["pdb_chain"] for r in rows}) > 1:
        heavy = [
            (i, j)
            for i in range(len(rows))
            for j in range(top.residue_starts[i], top.residue_starts[i + 1])
            if not top.atom_names[j].lstrip("0123456789").startswith("H")
        ]
        for i, row in enumerate(rows):
            if row["resname"] != "HIS":
                continue
            ring = [top.atom(i, name) for name in ("CG", "ND1", "CD2", "CE1", "NE2")]
            d, k, a, b = min(
                (cell.distance(state.coordinates, a, b), k, a, b)
                for k, b in heavy
                if rows[k]["pdb_chain"] != row["pdb_chain"]
                for a in ring
            )
            if d < cfg.his_contact_min_angstrom:
                issues.append(
                    warning(
                        "HIS_SHORT_CONTACT",
                        f"{keys[i]}.{top.atom_names[a]}–{keys[k]}.{top.atom_names[b]} {d:.4f} Å",
                    )
                )
    return issues


def image_gap(top, state, cell):
    """未折回的初始溶质重原子与非零周期镜像的最短距离。适用于直角盒及截角八面体。

    先用同一原子在相邻晶胞的距离作为上界。若能找到更近的原子对，平移向量
    的长度至多为溶质包围盒对角线加上界。用倒格矢限制平移范围，再按投影剪枝。
    """
    xyz = state.coordinates
    atoms = {
        j: tuple(xyz[3 * j : 3 * j + 3])
        for j in range(top.residue_starts[top.solute_nres])
        if not top.atom_names[j].lstrip("0123456789").startswith("H")
    }
    spans = [max(axis) - min(axis) for axis in zip(*atoms.values())]
    first = next(iter(atoms))
    best = cell.ax
    pair = (first, first)
    bound = math.hypot(*spans) + best
    limits = [math.floor(bound * norm + 1e-10) for norm in cell.reciprocal_norms]
    candidates = []
    for i, j, k in product(*(range(-n, n + 1) for n in limits)):
        if (i, j, k) <= (0, 0, 0):  # 正负镜像给出相同最小距离
            continue
        shift = (i * cell.ax + j * cell.bx + k * cell.cx, j * cell.by + k * cell.cy, k * cell.cz)
        lower = math.hypot(*(max(0, abs(x) - span) for x, span in zip(shift, spans)))
        if lower < best:
            candidates.append((lower, shift))
    for lower, shift in sorted(candidates):
        if lower >= best:
            break
        length = math.hypot(*shift)
        dx, dy, dz = shift
        along = sorted(
            ((x * dx + y * dy + z * dz) / length, idx) for idx, (x, y, z) in atoms.items()
        )
        for high, a in reversed(along):
            if length + along[0][0] - high >= best:
                break
            x, y, z = atoms[a]
            point = (x - dx, y - dy, z - dz)
            for low, b in along:
                if length + low - high >= best:
                    break
                d = math.dist(point, atoms[b])
                if d < best:
                    best, pair = d, (a, b)
    return best, pair[0] + 1, pair[1] + 1


def check_view(path, atom_count):
    """复核可视化 PDB 的完整性。正式分析使用拓扑和 inpcrd。"""
    with path.open(encoding="ascii") as handle:
        count = sum(line.startswith(("ATOM  ", "HETATM")) for line in handle)
    if count != atom_count:
        raise ValueError(f"可视化 PDB 原子数 {count} 与拓扑 {atom_count} 不符")
