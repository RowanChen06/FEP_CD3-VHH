#!/usr/bin/env python3
"""第 9 步，检查 NPT 末态能否用于后续评估。
按清单核验拓扑、重启、H 链突变、周期盒和重原子键长。仅复合物统计界面接触。
按端点输出 PASS、REVIEW 或 FAIL。本步不计算结合自由能。"""

import math
import os
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path
from tempfile import NamedTemporaryFile

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
from amber_io import load_build
from fep_common import ROOT, main, verify, write_csv
from md_protocol import DYNAMICS, completed
from residues import AA, check_sequence

SHORT_CONTACT_A = 2.4
BOND_DEVIATION_A = 0.5
INTERFACE_A = 4.0
FIELDS = (
    "framework",
    "design_id",
    "parent_id",
    "system",
    "mutations",
    "status",
    "notes",
    "topology_path",
    "restart_path",
    "mapping_path",
    "npt3_expected_step",
    "npt3_last_step",
    "topology_natom",
    "restart_natom",
    "solute_nres",
    "restart_format",
    "restart_time_ps",
    "has_velocities",
    "box_a_A",
    "box_b_A",
    "box_c_A",
    "box_alpha_deg",
    "box_beta_deg",
    "box_gamma_deg",
    "box_volume_A3",
    "mutations_amber",
    "disulfides",
    "max_solute_heavy_bond_deviation_A",
    "solute_heavy_bond_outliers",
    "interface_heavy_pairs_within_4A",
    "closest_interface_pair_within_4A",
    "min_interface_distance_within_4A",
    "generated_sha256",
)


def interface(top, rows, cell, xyz):
    """Periodic neighbor grid in fractional coordinates, including triclinic boxes."""
    sizes = [max(1, int(1.0 / (INTERFACE_A * norm))) for norm in cell.reciprocal_norms]

    def bucket(i):
        x, y, z = xyz[3 * i : 3 * i + 3]
        w = z / cell.cz
        v = (y - cell.cy * w) / cell.by
        u = (x - cell.bx * v - cell.cx * w) / cell.ax
        return tuple(math.floor(q * n) % n for q, n in zip((u, v, w), sizes))

    antigen, antibody, labels = defaultdict(list), [], {}
    for k, row in enumerate(rows):
        if row["resname"] == "NME":
            continue
        for i in range(top.residue_starts[k], top.residue_starts[k + 1]):
            atom = top.atom_names[i]
            if atom.lstrip("0123456789").startswith("H"):
                continue
            labels[i] = f"{row['pdb_chain']}{row['pdb_resseq']}.{atom}"
            if row["pdb_chain"] == "H":
                antibody.append(i)
            else:
                antigen[bucket(i)].append(i)
    count, minimum, pair = 0, math.inf, ""
    for i in antibody:
        here = bucket(i)
        neighbors = [{(value + shift) % n for shift in (-1, 0, 1)} for value, n in zip(here, sizes)]
        for key in product(*neighbors):
            for j in antigen.get(key, ()):
                distance = cell.distance(xyz, i, j)
                if distance <= INTERFACE_A:
                    count += 1
                    if distance < minimum:
                        minimum, pair = distance, f"{labels[j]}-{labels[i]}"
    return count, minimum, pair


def report(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        pending = Path(handle.name)
    try:
        write_csv(pending, rows, FIELDS)
        os.replace(pending, path)
    finally:
        pending.unlink(missing_ok=True)


def check(case, args):
    if args.dry_run:
        print(
            f"  npt3.rst7 + npt3.out + topology/map -> endpoint_check.csv, "
            f"H changes: {case.row['mutations'] or 'parent'}"
        )
        return
    build = case.directory(4)
    npt = case.directory(8)
    row = dict(
        framework=ROOT.name,
        design_id=case.name,
        parent_id=case.row["parent_id"],
        system=case.system,
        mutations=case.row["mutations"],
        generated_sha256=case.source["sha256"],
        topology_path=(build / "system.prmtop").relative_to(ROOT),
        restart_path=(npt / "npt3.rst7").relative_to(ROOT),
        mapping_path=(build / "residue_map.csv").relative_to(ROOT),
        npt3_expected_step=DYNAMICS["npt3"][0],
    )
    notes = []
    try:
        top, rows, _ = load_build(case)
        row.update(topology_natom=len(top.atom_names), solute_nres=top.solute_nres)
        for stage, name in [
            (5, "min"),
            (6, "check"),
            (7, "heat"),
            (8, "npt1"),
            (8, "npt2"),
            (8, "npt3"),
        ]:
            verify(case, stage, name)
        state, cell, final_step = completed(npt, "npt3", top)
        row.update(
            npt3_last_step=final_step,
            restart_natom=state.natom,
            restart_format=state.kind,
            restart_time_ps=state.time,
            has_velocities=state.velocities,
            box_volume_A3=f"{cell.volume:.3f}",
        )
        box_fields = ("box_a_A", "box_b_A", "box_c_A", "box_alpha_deg", "box_beta_deg", "box_gamma_deg")
        row.update(zip(box_fields, (f"{v:.6f}" for v in state.box)))
        h = [r for r in rows if r["pdb_chain"] == "H"]
        edits = check_sequence(case, "".join(AA[r["resname"]] for r in h))
        row["mutations_amber"] = " ".join(
            f"{edit}=:{h[pos - 1]['amber_resseq']}({h[pos - 1]['amber_resname']})"
            for pos, edit in edits.items()
        )
        row["disulfides"] = sum(bool(r["disulfide_partner_pdb"]) for r in rows) // 2
        deviations = [
            abs(cell.distance(state.coordinates, a, b) - length) for a, b, length in top.heavy_bonds
        ]
        outliers = sum(value > BOND_DEVIATION_A for value in deviations)
        row.update(
            max_solute_heavy_bond_deviation_A=f"{max(deviations):.4f}",
            solute_heavy_bond_outliers=outliers,
        )
        if outliers:
            notes.append(f"{outliers} solute heavy bonds deviate by >{BOND_DEVIATION_A} A")
        if case.bound:
            count, d, pair = interface(top, rows, cell, state.coordinates)
            row.update(
                interface_heavy_pairs_within_4A=count,
                closest_interface_pair_within_4A=pair,
                min_interface_distance_within_4A=f"{d:.4f}" if count else "",
            )
            if not count:
                notes.append("No CD3-VHH heavy-atom contacts within 4 A")
            elif d < SHORT_CONTACT_A:
                notes.append(f"{pair} below {SHORT_CONTACT_A} A")
        row["status"] = "REVIEW" if notes else "PASS"
    except (OSError, ValueError, KeyError, RuntimeError, IndexError) as error:
        notes.append(str(error))
        row["status"] = "FAIL"
    row["notes"] = " | ".join(notes)
    report(case.directory(9) / "endpoint_check.csv", [row])
    print(f"  {row['status']} {row['notes']}")
    return row


def summarize(rows, system):
    report(HERE / f"endpoint_summary_{system}.csv", rows)


if __name__ == "__main__":
    sys.exit(main(9, check, __doc__, summarize))
