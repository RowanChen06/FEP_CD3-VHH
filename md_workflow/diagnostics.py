"""第 6 步。核对建模初态到两轮末态的几何，跟踪第 4 步预警。
每轮按打印步统计末段梯度波动和 GMAX 原子频次。用 min2 实际末态验收。
"""

import csv
import json
import math
import re
import subprocess
from collections import Counter
from statistics import median, pstdev

from amber_io import amber_float, check_restart, load_build
from fep_common import ROOT, STAGES, publish, read_csv, require, verify, write_csv

from . import geometry as geo
from .bonds import check_bonds
from .config import FINAL_MIN, MIN_RESTART, ROUNDS, review, rounds
from .engine import render
from .logs import abnormal_stop, gradient_trace, review_issues, trace_metrics
from .review import TAIL_FIELDS, disposition

COORDINATES = ("system.inpcrd", *(f"{label}.rst7" for label in ROUNDS))


def prepare(args):
    args.cfg = review()
    args.atoms = rounds()[FINAL_MIN]["restraint_atoms"]
    if args.dry_run:
        print("第 6 步比较 " + " → ".join(COORDINATES))
        print(f"按轮统计末 {args.cfg['tail_points']} 个打印点和 GMAX 原子频次，验收 {MIN_RESTART}。")
        print(json.dumps(args.cfg, sort_keys=True))


def frame_values(path, minimum_columns=1):
    rows = [
        line.split()
        for line in path.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    require(len(rows) == len(COORDINATES), f"预期建模初态与各轮末态共 {len(COORDINATES)} 帧 {path}")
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
                r"^\s*(\d+)\s+Warning:\s+Atoms\s+(\d+):\S+\s+and\s+(\d+):\S+\s+are close",
                line,
                re.IGNORECASE,
            )
            require(
                match and 1 <= int(match[1]) <= len(COORDINATES),
                f"无法解析 CPPTRAJ 短接触报告 {path}: {line}",
            )
            a, b = sorted(int(x) - 1 for x in match.groups()[1:])
            require(a >= 0 and a != b, f"无效的原子对 {path}: {line}")
            result.add((a, b))
    return sorted(result)


def within_limits(point, cfg):
    return point["rms_gradient"] <= cfg["rms_review"] and point["gmax"] <= cfg["gmax_review"]


def gradient_statistics(points, cfg):
    """同一轮内按唯一打印步计数。原子按 Amber 编号区分，平局时依次看全轮次数和编号。"""
    require(points, "没有有效的梯度打印记录")
    tail = points[-cfg["tail_points"] :]
    by_atom = {p["gmax_atom_index"]: p for p in points}
    counts = Counter(p["gmax_atom_index"] for p in points)
    recent = Counter(p["gmax_atom_index"] for p in tail)
    ordered = sorted(counts, key=lambda i: (-recent[i], -counts[i], i))
    frequencies = [
        {
            "gmax_atom_index": i,
            "gmax_atom": by_atom[i]["gmax_atom"],
            "gmax_site": by_atom[i]["gmax_site"],
            "count": counts[i],
            "point_count": len(points),
            "fraction": counts[i] / len(points),
            "tail_count": recent[i],
            "tail_points": len(tail),
            "tail_fraction": recent[i] / len(tail),
        }
        for i in ordered
    ]
    passed = sum(within_limits(p, cfg) for p in tail)
    top = frequencies[0]
    peak = max(tail, key=lambda point: point["gmax"])
    stats = {
        "point_count": len(points),
        "tail_requested": cfg["tail_points"],
        "tail_count": len(tail),
        "tail_first_step": tail[0]["step"],
        "tail_last_step": tail[-1]["step"],
        "tail_pass_count": passed,
        "tail_pass_fraction": passed / len(tail),
        "tail_gmax_peak_step": peak["step"],
        "tail_gmax_peak_site": peak["gmax_site"],
        "tail_gmax_peak_atom_index": peak["gmax_atom_index"],
        "tail_top_atom_index": top["gmax_atom_index"],
        "tail_top_site": top["gmax_site"],
        "tail_top_count": top["tail_count"],
        "tail_top_fraction": top["tail_fraction"],
        "tail_top_ties": sum(n == top["tail_count"] for n in recent.values()),
    }
    for name, key in (("rms", "rms_gradient"), ("gmax", "gmax")):
        values = [p[key] for p in tail]
        prefix = f"tail_{name}_"
        stats[prefix + "min"] = min(values)
        stats[prefix + "median"] = median(values)
        stats[prefix + "max"] = max(values)
        # 只有一个点时无法判断波动，不写成标准差为零。
        stats[prefix + "std"] = pstdev(values) if len(values) > 1 else ""
    return stats, frequencies


def gradient_reports(work, folder, top, rows, cfg):
    """从原始日志复核历史指标，只向当前第 6 步工作目录写明细。"""
    history, tails, frequencies = [], [], []
    settings = rounds()
    with (work / "min_log.tsv").open("w", newline="") as handle:
        writer = None
        for name in ROUNDS:
            log = folder / f"{name}.out"
            points, warnings = gradient_trace(log, settings[name], top, rows)
            data = trace_metrics(points, warnings, settings[name])
            saved = json.loads((folder / f"{name}.metrics.json").read_text())
            require(
                all(saved[key] == value for key, value in data.items()),
                f"最小化日志与已保存指标不一致 {log}",
            )
            data.update(warnings)
            history.append(data)
            stats, atoms = gradient_statistics(points, cfg)
            tails.append(dict(round=name, ntpr=settings[name]["ntpr"], **stats, **warnings))
            frequencies.extend(dict(round=name, **atom) for atom in atoms)
            shared = {
                "maxcyc": data["maxcyc"],
                "drms": data["drms"],
                "converged": data["converged"],
                "issues": "|".join(data["issues"]),
            }
            for index, point in enumerate(points):
                record = "final" if index == len(points) - 1 else "first" if index == 0 else "print"
                row = {
                    "round": name,
                    "record": record,
                    **point,
                    **shared,
                    "in_tail": index >= len(points) - stats["tail_count"],
                    "within_limits": within_limits(point, cfg),
                }
                if writer is None:
                    writer = csv.DictWriter(
                        handle, fieldnames=list(row), delimiter="\t", lineterminator="\n"
                    )
                    writer.writeheader()
                writer.writerow(row)
    write_csv(work / "gradient_tail.csv", tails)
    write_csv(work / "gmax_frequency.csv", frequencies)
    return history, {key: tails[-1][key] for key in TAIL_FIELDS}


def interface_metrics(work, cfg, issues):
    """保留率的分母为建模初态的原子对数。新接触不能抵消原有接触的丢失。"""
    rmsd = frame_values(work / "interface_ca_rmsd.dat")[-1][0]
    frames = frame_values(work / "interface_contacts.dat", 3)
    initial = frames[0][0]
    require(
        frames[0][1] == 0
        and all(a.is_integer() and b.is_integer() and a <= initial for a, b, *_ in frames),
        "CPPTRAJ 初始接触数或逐帧接触数无效",
    )
    native, new, closest = frames[-1][:3]
    retained = native / initial if initial else None
    if rmsd > cfg["interface_rmsd_max_angstrom"]:
        issues.append("INTERFACE_RMSD")
    if not initial:
        issues.append("NO_INITIAL_INTERFACE")
    elif retained < cfg["native_contact_fraction_min"]:
        issues.append("NATIVE_CONTACT_LOSS")
    if native + new == 0:
        issues.append("NO_INTERFACE")
    return dict(
        interface_rmsd_A=rmsd,
        interface_contacts=int(native + new),
        interface_initial_contacts=int(initial),
        interface_native_contacts=int(native),
        interface_new_contacts=int(new),
        interface_native_fraction=retained if retained is not None else "",
        interface_min_A=closest,
    )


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
    initial_ions = read_csv(build / "initial_ions.csv")
    ions = geo.interface_ions(top, rows, atoms, frames, initial_ions, cfg)
    write_csv(work / "interface_ions.csv", ions, geo.ION_FIELDS)
    bonds = check_bonds(build / "system.prmtop", top, atoms, frames[-1], cfg)
    write_csv(work / "bond_checks.csv", bonds)
    water = geo.water_contacts(top, atoms, frames[-1], cfg["water_contact_min_angstrom"])
    write_csv(work / "water_contacts.csv", water, geo.WATER_FIELDS)
    backbone = frame_values(work / "backbone_rmsd.dat")[-1][0]
    issues = review_issues(metrics, cfg)
    if backbone > cfg["backbone_rmsd_max_angstrom"]:
        issues.append("BACKBONE_RMSD")
    last = metrics[-1]["final"]
    band = "WITHIN_LIMITS" if within_limits(last, cfg) else "REVIEW"
    if last["rms_gradient"] > cfg["rms_priority"] or last["gmax"] > cfg["gmax_priority"]:
        band = "PRIORITY"
    summary = dict(
        final_restart=MIN_RESTART,
        rms_review=cfg["rms_review"],
        gmax_review=cfg["gmax_review"],
        rms_priority=cfg["rms_priority"],
        gmax_priority=cfg["gmax_priority"],
        gradient_band=band,
        backbone_rmsd_A=backbone,
        interface_rmsd_A="",
        interface_contacts="",
        leap_pairs=len(leap),
        ions_checked=len(initial_ions),
        interface_ions=sum(r["at_interface_min2"] for r in ions),
        new_interface_ions=sum(r["at_interface_min2"] and not r["at_interface_build"] for r in ions),
        ion_solute_short=sum(r["solute_short_min2"] for r in ions),
        ion_ion_short=sum(r["ion_short_min2"] for r in ions),
        water_flags=len(water),
    )
    for data in metrics:
        final = data["final"]
        label = data["round"]
        summary.update(
            {
                label + "_steps": final["step"],
                label + "_converged": data["converged"],
                label + "_reached_limit": data["reached_limit"],
                label + "_linmin_restarts": data["linmin_restarts"],
                label + "_repeated_linmin_failure": data["repeated_linmin_failure"],
                label + "_rms": final["rms_gradient"],
                label + "_gmax": final["gmax"],
                label + "_gmax_site": final["gmax_site"],
                label + "_gmax_atom_index": final["gmax_atom_index"],
            }
        )
    if case.bound:
        summary.update(interface_metrics(work, cfg, issues))
    for name, entries in (
        ("peptide_flags", [r for r in links if r["link"] == "C-N"]),
        ("ss_flags", [r for r in links if r["link"] == "SG-SG"]),
        ("leap_remaining", leap),
        ("his_flags", his),
        ("heavy_flags", heavy),
        ("bond_flags", bonds),
    ):
        summary[name] = sum(r["review_min2"] for r in entries)
        if summary[name]:
            issues.append(name.upper())
    for name in ("interface_ions", "ion_solute_short", "ion_ion_short", "water_flags"):
        if summary[name]:
            issues.append(name.upper())
    quality = "REVIEW" if issues else "PASS"
    if any(abnormal_stop(data) for data in metrics):
        quality = "FAIL"
    summary.update(quality=quality, review_codes="|".join(issues))
    return summary


def check_input(template, case, atoms, markers, rows=None):
    """CPPTRAJ 与几何分析按同一顺序读取坐标，防止误用历史末态。"""
    text = render(template, case, rows, atoms=atoms, markers=markers)
    inputs = tuple(re.findall(r"(?im)^[ \t]*trajin[ \t]+(\S+)", text))
    require(inputs == COORDINATES, f"CPPTRAJ 坐标帧或顺序不匹配 {template}")
    return text


def check_outputs(case):
    """初次发布和后续校验使用相同的必备产物清单。"""
    outputs = [
        "check.in",
        "min_log.tsv",
        "gradient_tail.csv",
        "gmax_frequency.csv",
        "link_geometry.csv",
        "bond_checks.csv",
        "water_contacts.csv",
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
    return outputs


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
        "system.inpcrd": base / "system.inpcrd",
        **{name: minimum.parent / name for name in COORDINATES[1:]},
        "system.prmtop": base / "system.prmtop",
    }
    data_files = [
        minimum.parent / (name + suffix)
        for name in ROUNDS
        for suffix in (".metrics.json", ".out", ".engine.log")
    ]
    inputs = [
        build,
        minimum,
        template,
        *sources.values(),
        *data_files,
        base / "build_warnings.csv",
        base / "initial_ions.csv",
    ]
    outputs = check_outputs(case)
    with publish(case, 6, "check", inputs, outputs, settings=cfg) as work:
        if work is not None:
            metrics, tail = gradient_reports(work, minimum.parent, top, rows, cfg)
            frames = [check_restart(sources[name], top) for name in COORDINATES]
            require(
                all(
                    math.isclose(x, y, abs_tol=1e-4)
                    for state, _ in frames[1:]
                    for x, y in zip(state.box, frames[0][0].box, strict=True)
                ),
                "最小化期间周期盒变化，不能交给升温",
            )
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
                result.returncode == 0 and not re.search(r"(?im)^\s*error:", log),
                f"CPPTRAJ 失败 {work}",
            )
            summary = compare(work, case, top, rows, frames, base, metrics, cfg)
            summary.update(tail)
            (work / "check_summary.json").write_text(
                json.dumps(summary, indent=2, allow_nan=False) + "\n"
            )
    status = disposition(case)
    print(f"  {case.name} {case.system} {status}")
    return {"status": status, "checked": True}
