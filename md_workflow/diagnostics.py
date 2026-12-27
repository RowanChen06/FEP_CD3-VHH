"""第 6 步。比较初始结构、第一轮和第二轮末态，逐项追踪第 4 步的几何预警。
按体系分开检查，两轮日志均进入明细。仅复合物做界面分析。发现异常时保留证据供复核。
"""

import csv
import json
import math
import re
import subprocess

from amber_io import amber_float, check_restart, load_build
from fep_common import ROOT, STAGES, publish, read_csv, require, verify, write_csv

from . import geometry as geo
from .config import ROUNDS, review, rounds
from .engine import render
from .review import disposition


def prepare(args):
    args.cfg = review()
    args.atoms = rounds()["min"]["restraint_atoms"]
    if args.dry_run:
        print("第 6 步比较 system.inpcrd → min1.rst7 → min.rst7。两轮均核查能量、RMS 梯度和 GMAX。")
        print(json.dumps(args.cfg, sort_keys=True))


def three_frames(path, minimum_columns=1):
    rows = [
        line.split()
        for line in path.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    require(len(rows) == 3, f"预期初始结构与两轮末态共三帧 {path}")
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
                r"^\s*[123]\s+Warning:\s+Atoms\s+(\d+):\S+\s+and\s+(\d+):\S+\s+are close", line, re.I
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
    backbone = three_frames(work / "backbone_rmsd.dat")[-1][0]
    issues = [f"{data['round']}_{code}" for data in metrics for code in data["issues"]]
    if metrics[-1]["final"]["gmax"] > cfg["gmax_review"]:
        issues.append("GMAX")
    summary = dict(
        backbone_rmsd_A=backbone, interface_rmsd_A="", interface_contacts="", leap_pairs=len(leap)
    )
    for data in metrics:
        final = data["final"]
        label = data["round"]
        summary.update(
            {
                label + "_steps": final["step"],
                label + "_rms": final["rms_gradient"],
                label + "_gmax": final["gmax"],
            }
        )
    summary["min2_gmax_site"] = metrics[-1]["final"]["gmax_site"]
    if case.bound:
        summary["interface_rmsd_A"] = three_frames(work / "interface_ca_rmsd.dat")[-1][0]
        native, new, _ = three_frames(work / "interface_contacts.dat", 3)[-1][:3]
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


def check(case, args):
    directory = ROOT / STAGES[6]
    template = directory / ("check.in" if case.bound else "check_vhh.in")
    cfg = args.cfg
    markers = dict(
        HEAVY_CUT=cfg["heavy_contact_min_angstrom"], INTERFACE_CUT=cfg["interface_cutoff_angstrom"]
    )
    if args.dry_run:
        print(render(template, case, atoms=args.atoms, markers=markers).rstrip())
        return
    minimum = verify(case, 5, "min")
    top, rows, build = load_build(case)
    base = build.parent
    sources = {
        "before.inpcrd": base / "system.inpcrd",
        "min1.rst7": minimum.parent / "min1.rst7",
        "after.rst7": minimum.parent / "min.rst7",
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
            metrics = [json.loads(path.read_text()) for path in data_files]
            require([d["round"] for d in metrics] == list(ROUNDS.values()), "两轮最小化记录不匹配")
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
            frames = [
                check_restart(sources[name], top)
                for name in ("before.inpcrd", "min1.rst7", "after.rst7")
            ]
            text = render(template, case, rows, atoms=args.atoms, markers=markers)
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
