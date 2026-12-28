"""在序列化前后检查互斥端点，逐项验收 λ=0、1 的原子、LJ、成键参数和排除表。
只有跨端点、零力常数的人工角和二面角可以清理。跨端点共价键及非零项均停止构建。
"""

from collections import Counter
from itertools import product

import numpy as np
from fep_common import require

BONDED = {
    "BONDS": (2, ("BOND_FORCE_CONSTANT", "BOND_EQUIL_VALUE")),
    "ANGLES": (3, ("ANGLE_FORCE_CONSTANT", "ANGLE_EQUIL_VALUE")),
    "DIHEDRALS": (
        4,
        (
            "DIHEDRAL_FORCE_CONSTANT",
            "DIHEDRAL_PERIODICITY",
            "DIHEDRAL_PHASE",
            "SCEE_SCALE_FACTOR",
            "SCNB_SCALE_FACTOR",
        ),
    ),
}


def bonded_terms(parm, active, family):
    arity, parameter_fields = BONDED[family]
    terms = Counter()
    omitted = 0
    data = parm.parm_data
    for suffix in ("INC_HYDROGEN", "WITHOUT_HYDROGEN"):
        values = data[f"{family}_{suffix}"]
        for index in range(0, len(values), arity + 1):
            atoms = values[index : index + arity]
            mapped = [active.get(abs(atom) // 3) for atom in atoms]
            if None in mapped:
                omitted += 1
                continue
            parameter = values[index + arity] - 1
            coeffs = tuple(round(data[field][parameter], 8) for field in parameter_fields)
            signs = (atoms[2] < 0, atoms[3] < 0) if arity == 4 else ()
            order = tuple(mapped)
            if arity < 4 or not signs[1]:
                order = min(order, order[::-1])
            terms[order, signs, coeffs] += 1
    return terms, omitted


def excluded_pairs(parm, active):
    excluded = set()
    entries = parm.parm_data["EXCLUDED_ATOMS_LIST"]
    offset = 0
    for atom, count in enumerate(parm.parm_data["NUMBER_EXCLUDED_ATOMS"]):
        if atom in active:
            a = active[atom]
            for other in entries[offset : offset + count]:
                b = active.get(other - 1)
                if other > 0 and b is not None:
                    excluded.add((min(a, b), max(a, b)))
        offset += count
    require(offset == len(entries), "Amber 排除表长度异常")
    return excluded


def crosses_endpoints(indices, masks):
    state_a, state_b = masks
    return any(index in state_a for index in indices) and any(index in state_b for index in indices)


def topology_endpoint_sets(masks):
    return [
        {atom - 1 for atom in masks["atom_indices_1_based"][name]} for name in ("timask1", "timask2")
    ]


def clean_cross_endpoint_terms(hybrid, masks):
    """只移除沿共价键路径自动补出的跨端点零力常数项。"""
    groups = topology_endpoint_sets(masks)
    for bond in hybrid.bonds:
        require(
            not crosses_endpoints((bond.atom1.idx, bond.atom2.idx), groups),
            "发现 A 与 B 互斥原子间的共价键",
        )

    identity = {index: index for index in range(len(hybrid.atoms))}
    old_exclusions = excluded_pairs(hybrid, identity)
    removed = {"angles": [], "dihedrals": []}
    synthetic = []
    for family, arity, constant in (("angles", 3, "k"), ("dihedrals", 4, "phi_k")):
        for term in getattr(hybrid, family):
            indices = tuple(getattr(term, f"atom{i}").idx for i in range(1, arity + 1))
            if not crosses_endpoints(indices, groups):
                continue
            atom_ids = [index + 1 for index in indices]
            require(
                term.type is not None and getattr(term.type, constant) == 0,
                f"跨端点 {family} {atom_ids} 的力常数非零，请核对端点映射",
            )
            record = {"atoms_1_based": atom_ids}
            if family == "dihedrals":
                record["active_14"] = not term.improper and not term.ignore_end
                record["scee"] = term.type.scee
                record["scnb"] = term.type.scnb
            removed[family].append(record)
            synthetic.append(term)

    if synthetic:
        for term in synthetic:
            term.delete()
        # 清理后仍保留原拓扑的非键排除，避免意外恢复普通非键相互作用。
        hybrid.remake_parm()
        current = excluded_pairs(hybrid, identity)
        for left, right in sorted(old_exclusions - current):
            hybrid.atoms[left].exclude(hybrid.atoms[right])
    return removed, old_exclusions


def verify_cross_endpoint_terms(hybrid, masks, expected_exclusions):
    """以 ParmEd 写出后重新读回的原始参数数组复核。"""
    groups = topology_endpoint_sets(masks)
    for family, (arity, _) in BONDED.items():
        for suffix in ("INC_HYDROGEN", "WITHOUT_HYDROGEN"):
            values = hybrid.parm_data[f"{family}_{suffix}"]
            for offset in range(0, len(values), arity + 1):
                atom_ids = [abs(atom) // 3 for atom in values[offset : offset + arity]]
                require(
                    not crosses_endpoints(atom_ids, groups),
                    f"写出后仍含跨端点 {family} 项 {[i + 1 for i in atom_ids]}",
                )
    identity = {index: index for index in range(len(hybrid.atoms))}
    actual = excluded_pairs(hybrid, identity)
    require(
        actual == expected_exclusions,
        f"清理后非键排除表变化，缺 {len(expected_exclusions - actual)} 项，多 {len(actual - expected_exclusions)} 项",
    )


def lj_coefficients(parm, pair):
    data = parm.parm_data
    a, b = pair
    index = data["NONBONDED_PARM_INDEX"][a * parm.ptr("NTYPES") + b] - 1
    require(index >= 0, "当前实现要求标准 Amber 12–6 LJ 参数")
    return (data["LENNARD_JONES_ACOEF"][index], data["LENNARD_JONES_BCOEF"][index])


def compare_topologies(hybrid, reference, active, tolerance):
    n = len(reference.atoms)
    require(len(active) == n and set(active.values()) == set(range(n)), "物理端点映射非一一对应")
    require(np.allclose(hybrid.box, reference.box, rtol=0, atol=1e-6), "物理参考与混合体系的周期盒不同")
    h_indices = np.fromiter(active.keys(), dtype=int)
    r_indices = np.fromiter(active.values(), dtype=int)
    require(
        np.allclose(hybrid.coordinates[h_indices], reference.coordinates[r_indices], rtol=0, atol=1e-6),
        "物理参考与混合体系的活动原子坐标不一致",
    )
    for column in ("ATOM_NAME", "AMBER_ATOM_TYPE", "ATOMIC_NUMBER"):
        h, r = hybrid.parm_data[column], reference.parm_data[column]
        require(all(h[i] == r[j] for i, j in active.items()), f"物理端点 {column} 不匹配")
    require(
        all(hybrid.atoms[i].residue.name == reference.atoms[j].residue.name for i, j in active.items()),
        "投影后的残基模板不匹配",
    )
    for column in ("CHARGE", "MASS"):
        h, r = np.asarray(hybrid.parm_data[column]), np.asarray(reference.parm_data[column])
        require(np.allclose(h[h_indices], r[r_indices], rtol=0, atol=1e-7), f"物理端点 {column} 不匹配")
    ha = hybrid.parm_data["ATOM_TYPE_INDEX"]
    ra = reference.parm_data["ATOM_TYPE_INDEX"]
    mappings = {(ha[i] - 1, ra[j] - 1) for i, j in active.items()}
    for (h1, r1), (h2, r2) in product(mappings, repeat=2):
        require(
            np.allclose(
                lj_coefficients(hybrid, (h1, h2)),
                lj_coefficients(reference, (r1, r2)),
                rtol=3e-8,
                atol=1e-7,
            ),
            "物理端点的 LJ 成对参数不匹配",
        )

    identity = {i: i for i in range(n)}
    omitted = []
    for family in BONDED:
        actual, removed = bonded_terms(hybrid, active, family)
        expected, _ = bonded_terms(reference, identity, family)
        missing, extra = expected - actual, actual - expected
        require(
            not missing and not extra,
            f"{family} 不匹配，缺 {sum(missing.values())} 项，多 {sum(extra.values())} 项",
        )
        omitted.append(removed)
    expected = excluded_pairs(reference, identity)
    actual = excluded_pairs(hybrid, active)
    require(
        actual == expected,
        f"非键排除表不匹配，缺 {len(expected - actual)} 项，多 {len(actual - expected)} 项",
    )
    charge = sum(hybrid.atoms[i].charge for i in active)
    require(abs(charge) < tolerance, f"路径的有效端点净电荷异常 {charge:.6f} e")
    return charge, omitted


def check_contacts(parm, softcore, active, box, cfg):
    """仅测量物理端点中实际存在的软核重原子，忽略 1–2、1–3、1–4 以及其他排除对。"""
    # 直接使用已展开核验的 scmask，避免漏掉与蛋白同时去耦的离子。
    soft = {index - 1 for index in softcore}
    require(soft.issubset(active), "软核掩码包含不属于当前物理端点的原子")
    targets = {i for i in soft if parm.atoms[i].atomic_number > 1}
    excluded = {i: set() for i in targets}
    for i, j in excluded_pairs(parm, {idx: idx for idx in active}):
        if i in targets:
            excluded[i].add(j)
        if j in targets:
            excluded[j].add(i)
    xyz = parm.coordinates
    flags = []
    for bond in parm.bonds:
        left, right = bond.atom1.idx, bond.atom2.idx
        if left not in active or right not in active or (left in soft) == (right in soft):
            continue
        distance = float(np.linalg.norm(box.delta(xyz[left] - xyz[right])))
        if abs(distance - bond.type.req) > cfg["bond_review_angstrom"]:
            flags.append(dict(issue="GRAFT_BOND", atom1=left + 1, atom2=right + 1, distance_A=distance))
    # 只对阈值以内的点做精确周期检查。半径小于半盒高时分数坐标舍入不会漏检。
    limit = cfg["clash_review_angstrom"]
    require(limit < box.cell.fast_radius, "非键检查阈值超出半盒高")
    heavy = np.array([i for i in active if parm.atoms[i].atomic_number > 1], dtype=int)
    seen = set()
    for i in sorted(targets):
        d = (xyz[heavy] - xyz[i]) @ box.inverse
        d = (d - np.rint(d)) @ box.matrix
        distances = np.einsum("ij,ij->i", d, d)
        for k in np.flatnonzero(distances < limit**2):
            j = int(heavy[k])
            pair = tuple(sorted((i, j)))
            if j == i or j in excluded[i] or pair in seen:
                continue
            seen.add(pair)
            flags.append(
                dict(
                    issue="SOFTCORE_CONTACT",
                    atom1=i + 1,
                    atom2=j + 1,
                    distance_A=float(np.sqrt(distances[k])),
                )
            )
    return flags


def probe_input(label, endpoint, masks, cfg):
    """只生成端点探针输入，不启动 PMEMD。探针不替代物理投影检查或正式窗口平衡。"""
    lines = [
        f"Endpoint {label} lambda {endpoint}",
        "&cntrl",
        "  imin=1, maxcyc=1, ncyc=1, ntmin=2, ntpr=1,",
        "  irest=0, ntx=1, ntb=1, ntp=0, igb=0, ntc=1, ntf=1,",
        f"  cut={cfg['cutoff_angstrom']}, icfe=1, ifsc=1, clambda={endpoint:.1f},",
        "  gti_add_sc=1, gti_bat_sc=1, gti_output=1,",
    ]
    lines.extend(f"  {key}='{masks[key]}'," for key in ("timask1", "timask2", "scmask1", "scmask2"))
    return "\n".join(lines + ["/", ""])
