"""加载通过第 9 步检查的端点，构建两端物理投影，并对磁盘回读后的混合拓扑验收。
移水和离子建议只读取物理端点。仅显式 --run 才组装已确认的体系，不会写回上游或运行窗口采样。
"""

import json
import math
import tempfile
from dataclasses import asdict
from pathlib import Path

import numpy as np
import parmed
from amber_io import base_name
from fep_common import require, write_csv
from parmed.amber import AmberParm, Rst7

from md_workflow.selection import selected

from . import sidechains, solvent_sites, water_apply
from .assembly import assemble, make_masks, reference_b
from .geometry import Box, Physical
from .ion_pairs import validated_ions
from .plan import risk_flags
from .single_point import compare_single_point
from .validation import (
    check_contacts,
    clean_cross_endpoint_terms,
    compare_topologies,
    probe_input,
    verify_cross_endpoint_terms,
)
from .water_contacts import CONTACT_FIELDS


def dump(path, data):
    path.write_text(
        json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )


def load_physical(case, meta, cfg):
    rows, metrics = meta
    parm = AmberParm(str(case.directory(4) / "system.prmtop"))
    require(
        not (
            parm.cmaps
            or parm.has_NBFIX()
            or parm.has_1012()
            or parm.parm_data.get("LENNARD_JONES_CCOEF")
        ),
        "目前只支持不含 CMAP、NBFIX 或特殊非键项的标准 Amber 拓扑",
    )
    restart = Rst7.open(str(selected(case).file("rst7")))
    xyz = np.asarray(restart.coordinates, dtype=float).reshape(-1, 3)
    require(
        len(xyz) == len(parm.atoms) == metrics["total_atoms"] and np.isfinite(xyz).all(),
        "拓扑与重启坐标不符",
    )
    require(restart.hasvels, "NPT 重启缺少速度")
    box = Box(restart.box)
    require(cfg["cutoff_angstrom"] < box.cell.fast_radius, "截断距离超出周期盒安全范围")
    parm.coordinates = xyz
    parm.box = box.values
    for i, row in enumerate(rows):
        require(
            base_name(parm.residues[i].name) == row["amber_resname"],
            f"Amber 残基 {i + 1} 模板与映射不符",
        )
    solute = parm.residues[len(rows)].atoms[0].idx
    require(
        abs(math.fsum(atom.charge for atom in parm.atoms[:solute]) - metrics["solute_charge_e"])
        < cfg["charge_tolerance_e"],
        "溶质实际电荷与建模记录不符",
    )
    require(
        abs(math.fsum(atom.charge for atom in parm.atoms)) < cfg["charge_tolerance_e"],
        "原始体系净电荷不为零",
    )
    return Physical(parm, xyz, box, len(rows), solute)


def serialize(work, parm, rows, plan):
    """剔除跨端点的人工零项，再以实际写出、回读后的原子顺序展开掩码。"""
    folder = work / "validation"
    folder.mkdir()
    masks = make_masks(parm, rows, plan)
    removed, excluded = clean_cross_endpoint_terms(parm, masks)
    parm.write_parm(str(work / "hybrid.prmtop"))
    restart = Rst7(natom=len(rows), title="Hybrid A to B in A periodic cell", time=0.0)
    restart.coordinates = parm.coordinates
    restart.box = parm.box
    restart.write(str(work / "hybrid.rst7"), netcdf=False)
    loaded = AmberParm(str(work / "hybrid.prmtop"))
    state = Rst7.open(str(work / "hybrid.rst7"))
    coords = state.coordinates.reshape(-1, 3)
    require(
        not state.hasvels
        and np.allclose(coords, parm.coordinates, atol=6e-8, rtol=0)
        and np.allclose(state.box, parm.box, atol=6e-8, rtol=0),
        "重读混合体系时坐标、速度或盒子有误",
    )
    loaded.coordinates = coords
    loaded.box = state.box
    require(make_masks(loaded, rows, plan) == masks, "重读时掩码或配对发生变化")
    verify_cross_endpoint_terms(loaded, masks, excluded)
    dump(
        folder / "cross_endpoint_14.json",
        dict(
            status="PASS",
            removed_angles=removed["angles"],
            removed_dihedrals=removed["dihedrals"],
            removed_active_14_terms=sum(x["active_14"] for x in removed["dihedrals"]),
            remaining_cross_endpoint_terms=0,
            preserved_excluded_pairs=len(excluded),
        ),
    )
    dump(work / "masks.json", masks)
    write_csv(work / "atom_mapping.csv", rows)
    return loaded, masks


def build(work, plan, a, b, cfg, *, approved=(), water=None, sidechain=None, solvent=None):
    a, placed = sidechains.replay(plan, a, b, cfg, sidechain, materialize=True)
    delta = math.fsum(x.charge for x in b.parm.atoms[: b.solute]) - math.fsum(
        x.charge for x in a.parm.atoms[: a.solute]
    )
    require(abs(delta - plan.delta) < cfg["charge_tolerance_e"], "实际电荷变化与转换计划不符")
    a, salt_audit = solvent_sites.apply(a, b, placed, cfg, solvent, materialize=True)
    require(
        not {r["atom"] for r in approved}.intersection(d["atom"] for d in solvent["decisions"]),
        "已复核的普通离子不得参与补偿",
    )
    coions = validated_ions(a, b, placed, plan.delta, cfg, approved)
    require(sum(r["charge_e"] for r in coions) == plan.delta, "离子未补偿全部净电荷")
    a, audit, before, after = water_apply.apply(a, b, placed, cfg, water)
    solvent_sites.check_after_water(a, solvent, cfg)
    dump(work / "sidechain_selection.json", sidechain)
    table = [asdict(x) | {"mutation": x.mutation} for x in plan.changes]
    write_csv(work / "mutations.csv", table)
    parm, rows = assemble(a, b, placed, coions)
    solvent_sites.map_moves(rows, salt_audit)
    dump(work / "solvent_ion_relocation.json", salt_audit)
    water_apply.map_moves(rows, audit)
    dump(work / "water_relocation.json", audit)
    mapped = {r["source_a_atom"]: r["hybrid_atom"] for r in rows if r["role"] == "a_coion"}
    for ion in coions:
        ion["hybrid_atom"] = mapped[ion["atom"]]
    dump(work / "coions.json", dict(delta_charge_e=plan.delta, mode=cfg["mode"], selected=coions))
    loaded, masks = serialize(work, parm, rows, plan)
    del parm
    checks, alerts = [], []
    flags = list(risk_flags(plan.changes, plan.delta, cfg))
    if sidechain["selection"]["status"] == "REVIEW":
        flags.append("PROTEIN_CONTACT")
    if salt_audit["kept"]:
        flags.append("SOLVENT_ION_CONTACT")
    folder = work / "validation"
    write_csv(folder / "water_before.csv", before, CONTACT_FIELDS)
    write_csv(folder / "water_after.csv", after, CONTACT_FIELDS)
    for k in (0, 1):
        label = masks[f"lambda{k}"]
        active = {
            r["hybrid_atom"] - 1: r[f"lambda{k}_atom"] - 1
            for r in rows
            if r[f"lambda{k}_atom"] is not None
        }
        ref = a.parm if k == 0 else reference_b(a, b, placed, {x["atom"] - 1 for x in coions})
        q, omitted = compare_topologies(loaded, ref, active, cfg["charge_tolerance_e"])
        softcore = masks["atom_indices_1_based"][f"scmask{k + 1}"]
        contacts = check_contacts(loaded, softcore, active, a.box, cfg)
        flags.extend(row["issue"] for row in contacts)
        alerts.extend({"lambda": k, **item} for item in contacts)
        report = {
            "lambda": k,
            "reference": label,
            "natom": len(active),
            "water_count": sum(res.name == "WAT" for res in ref.residues),
            "net_charge_e": f"{q:.8f}",
            "topology_status": "PASS",
            "geometry_status": "REVIEW" if contacts else "PASS",
            "inactive_bonds": omitted[0],
            "inactive_angles": omitted[1],
            "inactive_dihedrals": omitted[2],
            "numeric_engine": cfg["single_point"],
            "numerical_status": "NOT_RUN",
            "energy_max_error": "",
            "force_max_error": "",
            "force_rms_error": "",
            "pmemd_status": "NOT_RUN",
        }
        if cfg["single_point"] != "off":
            with tempfile.TemporaryDirectory(dir=work, prefix=".projection-") as scratch:
                errors = compare_single_point(
                    loaded,
                    ref,
                    active,
                    cfg["single_point"],
                    cfg["cutoff_angstrom"],
                    Path(scratch),
                    folder / f"lambda{k}_projection.log",
                    np,
                )
            require(
                errors[0] <= cfg["energy_tolerance_kcal_mol"]
                and errors[1] <= cfg["force_tolerance_kcal_mol_A"],
                f"λ={k} 物理投影单点能量/力超出容差 {errors}",
            )
            report.update(
                numerical_status="PASS",
                energy_max_error=errors[0],
                force_max_error=errors[1],
                force_rms_error=errors[2],
            )
        (folder / f"lambda{k}.in").write_text(probe_input(label, k, masks, cfg), encoding="ascii")
        checks.append(report)
    write_csv(folder / "endpoint_validation.csv", checks)
    write_csv(
        folder / "geometry_review.csv", alerts, ("lambda", "issue", "atom1", "atom2", "distance_A")
    )
    return dict(
        quality="REVIEW" if flags else "PASS",
        review_codes="|".join(sorted(set(flags))),
        hybrid_natom=len(rows),
        coion_count=len(coions),
        water_count=audit["count"],
        moved_waters=len(audit["moves"]),
        moved_solvent_ions=len(salt_audit["moves"]),
        kept_waters=len(audit["kept"]),
        parmed=parmed.__version__,
        numerical_status=checks[0]["numerical_status"],
        pmemd_status="NOT_RUN",
    )
