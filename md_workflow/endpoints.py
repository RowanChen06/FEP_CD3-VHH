"""第 9 步。验证完整重启链与末段的时间、速度、盒子和拓扑，映射突变并测量界面。
仅写出核验表，不修改输入坐标。--status 只读重新检查，--dry-run 只预览。
"""

import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from amber_io import load_build
from fep_common import ROOT, STAGES, digest, verify, write_csv
from residues import AA, check_sequence

from .config import dynamics, endpoint
from .engine import completed
from .geometry import atom_map, hydrogen, neighbors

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
    "interface_cutoff_angstrom",
    "short_contact_angstrom",
    "bond_deviation_angstrom",
    "interface_heavy_pairs",
    "closest_interface_pair",
    "min_interface_distance_A",
    "generated_sha256",
    "npt3_receipt_sha256",
)


def interface(top, rows, cell, xyz, cutoff=4.0):
    """用与第 6 步一致的周期网格统计抗原–VHH 接触，排除 NME 和氢。"""
    atoms = atom_map(top, rows)
    antigen, antibody = [], []
    for atom, (res, _) in atoms.items():
        if rows[res]["resname"] == "NME" or hydrogen(top.atom_names[atom]):
            continue
        (antibody if rows[res]["pdb_chain"] == "H" else antigen).append(atom)
    search = neighbors(cell, xyz, antigen, cutoff)
    count, minimum, pair = 0, math.inf, ""
    for i in antibody:
        for j, d in search(i):
            count += 1
            if d < minimum:
                minimum, pair = d, f"{atoms[j][1]}-{atoms[i][1]}"
    return count, minimum, pair


def prepare(args):
    args.endpoint = endpoint()
    args.last = dynamics()["npt3"]
    if args.dry_run:
        print(
            f"检查末态 {args.last['end_ps']:g} ps，界面半径 {args.endpoint['interface_cutoff_angstrom']:g} Å"
        )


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
    cfg = args.endpoint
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
        npt3_expected_step=args.last["nstlim"],
        **cfg,
    )
    notes = []
    try:
        record = verify(case, 8, "npt3")
        row["npt3_receipt_sha256"] = digest(record)
        top, rows, _ = load_build(case)
        row.update(topology_natom=len(top.atom_names), solute_nres=top.solute_nres)
        state, cell, final_step = completed(npt, "npt3", top, args.last)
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
        outliers = sum(value > cfg["bond_deviation_angstrom"] for value in deviations)
        row.update(
            max_solute_heavy_bond_deviation_A=f"{max(deviations):.4f}",
            solute_heavy_bond_outliers=outliers,
        )
        if outliers:
            notes.append(f"{outliers} solute heavy bonds deviate by >{cfg['bond_deviation_angstrom']} A")
        if case.bound:
            count, d, pair = interface(
                top, rows, cell, state.coordinates, cfg["interface_cutoff_angstrom"]
            )
            row.update(
                interface_heavy_pairs=count,
                closest_interface_pair=pair,
                min_interface_distance_A=f"{d:.4f}" if count else "",
            )
            if not count:
                notes.append(
                    f"No CD3-VHH heavy-atom contacts within {cfg['interface_cutoff_angstrom']} A"
                )
            elif d < cfg["short_contact_angstrom"]:
                notes.append(f"{pair} below {cfg['short_contact_angstrom']} A")
        row["status"] = "REVIEW" if notes else "PASS"
    except (OSError, ValueError, KeyError, RuntimeError, IndexError) as error:
        notes.append(str(error))
        row["status"] = "FAIL"
    row["notes"] = " | ".join(notes)
    if not args.status:
        report(case.directory(9) / "endpoint_check.csv", [row])
    print(f"  {row['status']} {row['notes']}")
    return row


def summarize(rows, system):
    report(ROOT / STAGES[9] / f"endpoint_summary_{system}.csv", rows)
