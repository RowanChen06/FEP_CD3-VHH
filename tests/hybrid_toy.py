"""构造带水与离子的极小 Amber 图，仅测试参数映射。虚拟键和坐标无物理意义。"""

from itertools import combinations
from types import SimpleNamespace

import numpy as np
import parmed as pmd
from parmed.amber import AmberParm

from hybrid_topology.geometry import Box, Physical
from hybrid_topology.plan import Change, Edge, Plan

SYMBOLS = {
    "ALA": "A",
    "SER": "S",
    "THR": "T",
    "ASP": "D",
    "HIE": "H",
    "GLY": "G",
    "PRO": "P",
    "LYS": "K",
}
CHARGES = {"ASP": -1, "LYS": 1}


def molecule(sequence, offset=0.0, angle=90.0, water_count=1):
    mol = pmd.Structure()
    xyz = []
    types = {}
    adjacency = {}
    mol.bond_types.append(pmd.BondType(110.0, 1.4))
    mol.bond_types.append(pmd.BondType(110.0, 1.05))
    mol.angle_types.append(pmd.AngleType(45.0, 109.5))
    mol.dihedral_types.append(pmd.DihedralType(0.2, 3, 0, scee=1.2, scnb=2.0))

    def atom(name, z, position, q=0.0):
        typ = {1: "H", 6: "CT", 7: "N", 8: "O", 11: "Na+", 17: "Cl-"}[z]
        mass = {1: 1, 6: 12, 7: 14, 8: 16, 11: 23, 17: 35}[z]
        if typ not in types:
            types[typ] = pmd.AtomType(typ, len(types) + 1, mass, z)
            types[typ].set_lj_params(0.15, 1.6)
        x = pmd.Atom(name=name, type=typ, atomic_number=z, mass=mass, charge=q)
        x.atom_type = types[typ]
        mol.add_atom(x, resname, number)
        xyz.append(position)
        adjacency[x.idx] = []
        return x

    def bond(x, y):
        h = min(x.atomic_number, y.atomic_number) == 1
        mol.bonds.append(pmd.Bond(x, y, type=mol.bond_types[int(h)]))
        adjacency[x.idx].append(y.idx)
        adjacency[y.idx].append(x.idx)

    last = None
    charge = 0
    for number, resname in enumerate(sequence, 1):
        k = number * 4.0 + offset
        q = CHARGES.get(resname, 0)
        charge += q
        n = atom("N", 7, (k, 0, 0))
        if last is not None:
            bond(last, n)
        if resname != "PRO":
            bond(n, atom("H", 1, (k, -0.8, 0.2)))
        ca = atom("CA", 6, (k + 1.3, 0.45, 0), q)
        bond(n, ca)
        if resname == "GLY":
            bond(ca, atom("HA2", 1, (k + 1.5, 1.0, 1.0)))
            bond(ca, atom("HA3", 1, (k + 1.5, 1.0, -1.0)))
        else:
            bond(ca, atom("HA", 1, (k + 1.5, 0.0, 1.0)))
            cb = atom("CB", 6, (k + 1.3, 1.85, 0))
            bond(ca, cb)
            bond(cb, atom("HB", 1, (k + 1.3, 2.1, -1.0)))
            if resname != "ALA":
                side = atom(
                    "OG" if resname == "SER" else "OG1" if resname == "THR" else "CG",
                    8 if resname in {"SER", "THR"} else 6,
                    (k + 1.6, 3.2, 0.35),
                )
                bond(cb, side)
                if resname == "THR":
                    bond(cb, atom("CG2", 6, (k + 0.1, 2.2, 0.55)))
                bond(side, atom("HG", 1, (k + 1.8, 3.6, 1.3)))
                if resname in ("ASP", "HIE", "LYS"):
                    bond(side, atom("OD1", 8, (k + 1.3, 4.5, 0.1)))
        last = atom("C", 6, (k + 2.6, 0.0, -0.12))
        bond(ca, last)
        bond(last, atom("O", 8, (k + 2.85, -1.2, -0.25)))
    solute = len(mol.atoms)
    for j, around in adjacency.items():
        for i, k in combinations(around, 2):
            mol.angles.append(
                pmd.Angle(mol.atoms[i], mol.atoms[j], mol.atoms[k], type=mol.angle_types[0])
            )
        for k in around:
            if k <= j:
                continue
            for i in around:
                for last_atom in adjacency[k]:
                    if i != k and last_atom != j:
                        mol.dihedrals.append(
                            pmd.Dihedral(
                                *(mol.atoms[x] for x in (i, j, k, last_atom)),
                                type=mol.dihedral_types[0],
                            )
                        )
    for z, resname, count, q in (
        (11, "Na+", 3 + max(-charge, 0), 1),
        (17, "Cl-", 3 + max(charge, 0), -1),
    ):
        for m in range(count):
            number += 1
            atom(resname, z, (10 + 20 * m, 25 * q, 17 + 3 * m), q)
    resname = "WAT"
    for water in range(water_count):
        number += 1
        x = 10.0 + water * 4
        oxygen = atom("O", 8, (x, 9.0, 10.0), -0.8)
        for index in range(2):
            bond(oxygen, atom(f"H{index + 1}", 1, (x + index, 10.0 - index, 10.0), 0.4))
    mol.bond_types.claim()
    mol.coordinates = np.array(xyz)
    mol.box = np.array([90.0, 90.0, 90.0, angle, angle, angle])
    parm = AmberParm.from_structure(mol)
    return Physical(parm, parm.coordinates, Box(parm.box), len(sequence), solute)


def fixture(a_names, b_names, angle=90.0):
    a = molecule(a_names, angle=angle)
    b = molecule(b_names, 3.0, angle=angle)
    changes = tuple(
        Change(i, i, SYMBOLS[x], SYMBOLS[y], x, y)
        for i, (x, y) in enumerate(zip(a_names, b_names, strict=True), 1)
        if x != y
    )
    delta = sum(
        CHARGES.get(y, 0) - CHARGES.get(x, 0) for x, y in zip(a_names, b_names, strict=True)
    )
    edge = Edge("case", "parent_vs_offspring", "a", "b", "parent_vs_offspring/a/case", "", "a", "b")
    plan = Plan(
        edge,
        SimpleNamespace(name="a", system="VHH"),
        SimpleNamespace(name="b", system="VHH"),
        changes,
        delta,
        ("COION",) if delta else (),
    )
    return plan, a, b


def write_bath(path, endpoint, edit=None):
    """在临时目录内写入合成的 Amber 小轨迹，可插入离子对等测试情形。"""
    from synthetic_nc import make_trajectory

    from md_workflow.config import dynamics

    try:
        from netCDF4 import Dataset
    except ImportError:
        from scipy.io import netcdf_file as Dataset

    p = dynamics()["npt3"]
    n = p["frames"]
    dt = p["dt_ps"] * p["ntwx"]
    make_trajectory(path, len(endpoint.parm.atoms), n, p["end_ps"], dt)
    with Dataset(str(path), "a") as nc:
        v = nc.variables
        v["coordinates"][:] = np.repeat(endpoint.xyz[None, :, :], n, axis=0)
        for key, values, unit in (
            ("cell_lengths", endpoint.box.values[:3], "angstrom"),
            ("cell_angles", endpoint.box.values[3:], "degree"),
        ):
            v[key][:] = np.tile(values, (n, 1))
            v[key].units = unit
        v["coordinates"].units = "angstrom"
        v["time"].units = "picosecond"
        if edit is not None:
            edit(v)


def confirmed_end(plan, a, b, cfg):
    """只为不涉及抽帧的底层单元测试构造有效原投影。实际检查几何并保留摘要。"""
    from hybrid_topology import geometry, protein, sidechains

    placed = geometry.graft(a, b, plan.changes, cfg)
    report = protein.Screen(a, b, cfg).check(a, placed)
    if report.status == "BLOCK":
        raise AssertionError(report.hits)
    return dict(
        decision_id="synthetic",
        candidate="C000",
        method="END",
        selection=sidechains._result(a, b, placed, report, 0, 0, [], []),
    )


def confirm_sidechains(plans, cfg):
    """在测试临时目录生成真实候选，再模拟人工填写 YES。"""
    from fep_common import read_csv, write_csv

    from hybrid_topology import cli, sidechain_review

    args = SimpleNamespace(mode="side-suggest", jobs=1, verify_all=False)
    results = cli.run_groups(plans, args, cfg)
    if not all(r["status"] == "SUGGESTED" for r in results):
        raise AssertionError(results)
    dest = plans[0].workspace
    table = dest / sidechain_review.TABLE
    rows = read_csv(table)
    if not all(r["confirmed"] == "PENDING" for r in rows):
        raise AssertionError("unexpected approval")
    write_csv(table, [dict(r, confirmed="YES", note="synthetic") for r in rows])
    return dest


def clear_solvent():
    """为已知没有盐离子冲突的小体系提供手工 CLEAR，构建仍要实际复核接触。"""
    return dict(source_id="synthetic", clearance="confirmed", decisions=[])


def confirm_clear(plans, cfg):
    """合成测试先模拟侧链审批，再逐项检查本支 CLEAR 确认并返回后续表目录。"""
    from fep_common import read_csv, write_csv

    from hybrid_topology import cli, solvent_ion_review

    root = confirm_sidechains(plans, cfg)
    args = SimpleNamespace(mode="salt-suggest", jobs=1, verify_all=False)
    results = cli.run_groups(plans, args, cfg)
    if not all(r["status"] == "SUGGESTED" for r in results):
        raise AssertionError(results)
    table = root / solvent_ion_review.TABLE
    rows = read_csv(table)
    if len(rows) != len(plans) or not all(
        r["severity"] == "CLEAR" and r["confirmed"] == "PENDING" for r in rows
    ):
        raise AssertionError(rows)
    write_csv(table, [dict(r, confirmed="YES") for r in rows])
    return plans[0].after_ions
