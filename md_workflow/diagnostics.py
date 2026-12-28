"""第 6 步。比较建模初态和三轮最小化末态，逐项追踪第 4 步的几何预警。
三轮日志均进入明细，最终梯度和几何取自 min3_sd。仅复合物做界面分析。
"""

import csv
import json
import math
import re
import subprocess

from amber_io import amber_float, check_restart, load_build
from fep_common import ROOT, STAGES, publish, read_csv, require, verify, write_csv

from . import geometry as geo
from .config import FINAL_MIN, MIN_RESTART, ROUNDS, review, rounds
from .engine import render
from .logs import read_metrics, review_issues
from .review import disposition

COORDINATES = ("before.inpcrd", *(f"{label}.rst7" for label in ROUNDS))


def prepare(args):
    args.cfg = review()
    args.atoms = rounds()[FINAL_MIN]["restraint_atoms"]
    if args.dry_run:
        print(f"第 6 步比较 system.inpcrd → min1.rst7 → min.rst7 → {MIN_RESTART}。核查三轮日志。")
        print(json.dumps(args.cfg, sort_keys=True))


def frame_values(path, minimum_columns=1):
    rows = [
        line.split()
        for line in path.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    require(len(rows) == len(COORDINATES), f"预期建模初态与三轮末态共四帧 {path}")
    result = []
    for index, row in enumerate(rows, 1):
        values = [amber_float(x) for x in row[1:]]
        require(
            int(row[0]) == index
            and len(values) >= minimum_columns
            and all(math.isfinite(x) and x >= 0 for x in values),
            f"CPPTRAJ 帧号或指标无效 {path}",
        )
        result.append(values)
    return result


def heavy_pairs(paths):
    """允许无短接触的空报告。未知格式不能默认为通过。"""
    result = set()
    for path in paths:
        for line in path.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            match = re.search(
                r"^\s*[1-4]\s+Warning:\s+Atoms\s+(\d+):\S+\s+and\s+(\d+):\S+\s+are close", line, re.I
            )
            require(match, f"无法解析 CPPTRAJ 短接触报告 {path}: {line}")
            a, b = sorted(int(x) - 1 for x in match.groups())
            require(a >= 0 and a != b, f"无效的原子对 {path}: {line}")
            result.add((a, b))
    return sorted(result)


def compare(work, case, top, rows, frames, build, metrics, cfg):
    links = geo.link_geometry(top, rows, frames, cfg)
    write_csv(work / "link_geometry.csv", links)
    atoms = geo.atom_map(top, rows)
    warnings = read_csv(build / "build_warnings.csv")
    leap = geo.pair_records(
        "LEAP",
        geo.leap_pairs(top, rows, warnings),
        atoms,
        rows,
        frames,
        cfg["leap_contact_min_angstrom"],
    )
    his = geo.pair_records(
        "HIS",
        geo.his_pairs(top, rows, atoms, frames, cfg["his_contact_min_angstrom"]),
        atoms,
        rows,
        frames,
        cfg["his_contact_min_angstrom"],
    )
    paths = [work / "solute_short_contacts.txt"]
    if case.bound:
        paths.append(work / "interface_short_contacts.txt")
    heavy = geo.pair_records(
        "HEAVY", heavy_pairs(paths), atoms, rows, frames, cfg["heavy_contact_min_angstrom"]
    )
    for name, table in (("leap", leap), ("his", his), ("heavy", heavy)):
        write_csv(work / f"{name}_contacts.csv", table, geo.PAIR_FIELDS)
    ions = geo.interface_ions(top, rows, atoms, frames, read_csv(build / "initial_ions.csv"), cfg)
    write_csv(work / "interface_ions.csv", ions, geo.ION_FIELDS)
    backbone = frame_values(work / "backbone_rmsd.dat")[-1][0]
    issues = review_issues(metrics, cfg)
    summary = dict(
        final_restart=MIN_RESTART,
        min3_converged=metrics[-1]["converged"],
        rms_review=cfg["rms_review"],
        gmax_review=cfg["gmax_review"],
        backbone_rmsd_A=backbone,
        interface_rmsd_A="",
        interface_contacts="",
        leap_pairs=len(leap),
    )
    for data in metrics:
        final = data["final"]
        label = data["round"]
        summary.update(
            {
                label + "_steps": final["step"],
                label + "_rms": final["rms_gradient"],
                label + "_gmax": final["gmax"],
                label + "_gmax_site": final["gmax_site"],
            }
        )
    if case.bound:
        summary["interface_rmsd_A"] = frame_values(work / "interface_ca_rmsd.dat")[-1][0]
        native, new, _ = frame_values(work / "interface_contacts.dat", 3)[-1][:3]
        require(native.is_integer() and new.is_integer(), "界面接触数应为整数")
        summary["interface_contacts"] = int(native + new)
        if not summary["interface_contacts"]:
            issues.append("NO_INTERFACE")
    for name, entries in (
        ("peptide_flags", [r for r in links if r["link"] == "C-N"]),
        ("ss_flags", [r for r in links if r["link"] == "SG-SG"]),
        ("leap_remaining", leap),
        ("his_flags", his),
        ("interface_ions", ions),
        ("heavy_flags", heavy),
    ):
        summary[name] = sum(r["review_after"] for r in entries)
        if summary[name]:
            issues.append(name.upper())
    summary.update(quality="REVIEW" if issues else "PASS", review_codes="|".join(issues))
    return summary


def check_input(template, case, atoms, markers, rows=None):
    """CPPTRAJ 与几何分析按同一顺序读取坐标，防止末帧误用第二轮。"""
    text = render(template, case, rows, atoms=atoms, markers=markers)
    inputs = tuple(re.findall(r"(?im)^[ \t]*trajin[ \t]+(\S+)", text))
    require(inputs == COORDINATES, f"CPPTRAJ 四帧坐标顺序不匹配 {template}")
    return text


def check(case, args):
    directory = ROOT / STAGES[6]
    template = directory / ("check.in" if case.bound else "check_vhh.in")
    cfg = args.cfg
    markers = dict(
        HEAVY_CUT=cfg["heavy_contact_min_angstrom"], INTERFACE_CUT=cfg["interface_cutoff_angstrom"]
    )
    if args.dry_run:
        print(check_input(template, case, args.atoms, markers).rstrip())
        return
    minimum = verify(case, 5, FINAL_MIN)
    top, rows, build = load_build(case)
    base = build.parent
    sources = {
        "before.inpcrd": base / "system.inpcrd",
        **{name: minimum.parent / name for name in COORDINATES[1:]},
        "system.prmtop": base / "system.prmtop",
    }
    data_files = [minimum.parent / f"{name}_metrics.json" for name in ROUNDS]
    inputs = [
        build,
        minimum,
        template,
        *sources.values(),
        *data_files,
        base / "build_warnings.csv",
        base / "initial_ions.csv",
    ]
    outputs = [
        "check.in",
        "min_log.tsv",
        "link_geometry.csv",
        "cpptraj.log",
        "backbone_rmsd.dat",
        "leap_contacts.csv",
        "his_contacts.csv",
        "heavy_contacts.csv",
        "interface_ions.csv",
        "check_summary.json",
    ]
    if case.bound:
        outputs.extend(["interface_contacts.dat", "interface_ca_rmsd.dat"])
    with publish(case, 6, "check", inputs, outputs, settings=cfg) as work:
        if work is not None:
            metrics = [read_metrics(case, label) for label in ROUNDS]
            require([d["round"] for d in metrics] == list(ROUNDS.values()), "三轮最小化记录不匹配")
            with (work / "min_log.tsv").open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                keys = list(metrics[0]["first"])
                writer.writerow(["round", "record", *keys, "maxcyc", "drms", "converged", "issues"])
                for data in metrics:
                    for key in ("first", "final"):
                        writer.writerow(
                            [
                                data["round"],
                                key,
                                *(data[key][k] for k in keys),
                                data["maxcyc"],
                                data["drms"],
                                data["converged"],
                                "|".join(data["issues"]),
                            ]
                        )
            frames = [check_restart(sources[name], top) for name in COORDINATES]
            text = check_input(template, case, args.atoms, markers, rows)
            (work / "check.in").write_text(text, encoding="ascii")
            for name, path in sources.items():
                (work / name).symlink_to(path)
            with (work / "cpptraj.log").open("w") as output:
                result = subprocess.run(
                    [args.executable, "-p", "system.prmtop", "-i", "check.in"],
                    cwd=work,
                    stdout=output,
                    stderr=subprocess.STDOUT,
                )
            for name in sources:
                (work / name).unlink()
            log = (work / "cpptraj.log").read_text(errors="replace")
            require(
                result.returncode == 0 and not re.search(r"(?im)^\s*error:", log), f"CPPTRAJ 失败 {work}"
            )
            summary = compare(work, case, top, rows, frames, base, metrics, cfg)
            (work / "check_summary.json").write_text(
                json.dumps(summary, indent=2, allow_nan=False) + "\n"
            )
    status = disposition(case)
    print(f"  {case.name} {case.system} {status}")
    return {"status": status}
