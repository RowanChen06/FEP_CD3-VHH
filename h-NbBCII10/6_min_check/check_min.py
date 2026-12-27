#!/usr/bin/env python3
"""第 6 步，用 CPPTRAJ 对比建模与最小化后的两帧结构。
提取能量和梯度，检查键长、主链 RMSD 和短接触。仅复合物检查抗原界面。
分析输出完整不代表已经适合升温，请先查看异常记录。"""

import math
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
from amber_io import amber_float, check_restart, load_build
from fep_common import main, publish, require, verify, write_csv
from md_protocol import minimum_records, render


def two_frames(path):
    rows = [
        line.split()
        for line in path.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    require(
        len(rows) == 2
        and all(
            len(row) >= 2 and int(row[0]) == i and all(math.isfinite(amber_float(x)) for x in row[1:])
            for i, row in enumerate(rows, 1)
        ),
        f"Expected two valid frames in {path}",
    )


def link_geometry(top, rows, before, after):
    """Record peptide and SG distances, including originally distorted links."""
    output = []
    for i, row in enumerate(rows):
        if i and rows[i - 1]["pdb_chain"] == row["pdb_chain"]:
            a, b = top.atom(i - 1, "C"), top.atom(i, "N")
            output.append(("C-N", a, b, i - 1, i, 1.15, 1.60))
    lookup = {f"{r['pdb_chain']}{r['pdb_resseq']}": i for i, r in enumerate(rows)}
    for i, row in enumerate(rows):
        other = row["disulfide_partner_pdb"]
        if other and i < lookup[other]:
            j = lookup[other]
            output.append(("SG-SG", top.atom(i, "SG"), top.atom(j, "SG"), i, j, 1.8, 2.3))
    result = []
    for kind, a, b, i, j, low, high in output:
        d1, d2 = [cell.distance(state.coordinates, a, b) for state, cell in (before, after)]
        result.append(
            dict(
                link=kind,
                amber_i=i + 1,
                amber_j=j + 1,
                before_A=f"{d1:.4f}",
                after_A=f"{d2:.4f}",
                review_after=int(not low <= d2 <= high),
            )
        )
    return result


def check(case, args):
    template = HERE / ("check.in" if case.bound else "check_vhh.in")
    if args.dry_run:
        print(render(template, case).rstrip())
        return
    top, rows, build = load_build(case)
    minimum = verify(case, 5, "min")
    before = build.parent / "system.inpcrd"
    after = minimum.parent / "min.rst7"
    log = minimum.parent / "min.out"
    geometry = link_geometry(top, rows, check_restart(before, top), check_restart(after, top))
    first, final = minimum_records(log)
    metrics = ["backbone_rmsd.dat"]
    contacts = ["solute_short_contacts.txt"]
    if case.bound:
        metrics.extend(["interface_contacts.dat", "interface_ca_rmsd.dat"])
        contacts.append("interface_short_contacts.txt")
    inputs = [build, minimum, template, before, after, log]
    outputs = ["check.in", "min_log.tsv", "link_geometry.csv", "cpptraj.log", *metrics]
    with publish(case, 6, "check", inputs, outputs) as work:
        if work is None:
            return
        write_csv(work / "link_geometry.csv", geometry)
        print(f"  Links to review after minimization: {sum(r['review_after'] for r in geometry)}")
        with (work / "min_log.tsv").open("w", encoding="ascii") as stream:
            stream.write(
                "record\tstep\tenergy_kcal_mol\trms_gradient\tgmax\tgmax_atom\tgmax_atom_index\n"
            )
            stream.write("first_logged\t" + "\t".join(first) + "\n")
            stream.write("final\t" + "\t".join(final) + "\n")
        (work / "check.in").write_text(render(template, case, rows), encoding="ascii")
        (work / "before.inpcrd").symlink_to(before)
        (work / "after.rst7").symlink_to(after)
        (work / "system.prmtop").symlink_to(build.parent / "system.prmtop")
        cmd = [args.executable, "-p", "system.prmtop", "-i", "check.in"]
        with (work / "cpptraj.log").open("w") as output:
            result = subprocess.run(cmd, cwd=work, stdout=output, stderr=subprocess.STDOUT)
        for link in ("before.inpcrd", "after.rst7", "system.prmtop"):
            (work / link).unlink()
        text = (work / "cpptraj.log").read_text(errors="replace")
        require(
            result.returncode == 0 and not re.search(r"(?im)^\s*error:", text),
            f"CPPTRAJ failed, inspect {work / 'cpptraj.log'}",
        )
        for name in metrics:
            two_frames(work / name)
        for name in contacts:  # an empty report may simply mean no contacts below 2 A
            require((work / name).is_file(), f"Missing {name}")
        print("  Review short contacts, gradients and RMSD before heating.")


if __name__ == "__main__":
    sys.exit(main(6, check, __doc__))
