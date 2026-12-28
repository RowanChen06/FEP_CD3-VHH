"""第 10 步命令行。按转换选择复合物和游离态，按 A 端分组复用拓扑。
预览只读清单和第 4 步映射。正式构建按任务隔离，失败后继续其他任务并保留诊断。
"""

import argparse
import json
import os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256

import fep_common
from fep_common import SYSTEMS, digest, require

from leap_build.report import _write_reports

from .config import load
from .plan import HERE, metadata, paired_plans, select
from .records import (
    MANIFEST_NAME,
    check_destination,
    endpoint_paths,
    identity,
    publication,
    verify_disulfides,
    verify_endpoint,
    verify_result,
)

FIELDS = (
    "comparison_id",
    "transformation_id",
    "system",
    "step_from",
    "step_to",
    "mutations",
    "delta_charge_e",
    "status",
    "quality",
    "review_codes",
    "hybrid_natom",
    "coion_count",
    "parmed",
    "numerical_status",
    "pmemd_status",
    "directory",
    "error",
)


def result(plan):
    return dict(
        plan.identity,
        directory=plan.directory.relative_to(HERE).as_posix(),
        review_codes="|".join(plan.flags),
    )


def group(plans, cfg, mode, deep, disulfides=None):
    """单个工作进程只缓存一个 A 端。共享输入按文件摘要确认后复用。"""
    fep_common.STRICT_VERIFY = deep
    original = None
    seen = None
    rows = []
    for plan in plans:
        row = result(plan)
        rows.append(row)
        try:
            if not (plan.directory / MANIFEST_NAME).is_file():
                check_destination(plan.directory)
                if mode == "status":
                    row.update(status="PENDING")
                    continue
                missing = [
                    case.name for case in (plan.a, plan.b) if not endpoint_paths(case)[-1].is_file()
                ]
                if missing:
                    row.update(status="WAITING", error=f"等待第 9 步末态报告 {', '.join(missing)}")
                    continue
            files = endpoint_paths(plan.a)
            if seen is None:
                verify_endpoint(plan.a, disulfides)
                seen = [digest(path) for path in files]
            else:
                require([digest(path) for path in files] == seen, "A 端输入变化，不能继续复用")
            verify_endpoint(plan.b, disulfides)
            if mode == "check":
                row.update(status="READY")
                continue
            expected = identity(plan, cfg)
            if mode == "status":
                row.update(verify_result(plan.directory, expected), status="VERIFIED")
                continue
            with publication(plan, expected) as (work, outcome):
                if work is None:
                    row.update(outcome, status="SKIP")
                    continue
                from .build import build, load_physical

                if original is None:
                    original = load_physical(plan.a, metadata(plan.a), cfg)
                mutant = load_physical(plan.b, metadata(plan.b), cfg)
                try:
                    outcome.update(build(work, plan, original, mutant, cfg))
                finally:
                    del mutant
                if disulfides is not None:
                    disulfides.check_unchanged()
            row.update(outcome, status="BUILT")
        except Exception as exc:
            # ParmEd 和可选数值引擎各有自己的异常类型。单个坏端点不能打断其他任务。
            row.update(status="FAIL", quality="FAIL", error=f"{type(exc).__name__} {exc}")
        finally:
            details = row.get("quality", "") if row.get("quality") != row.get("status") else ""
            print(
                f"  {plan.a.system} {plan.a.name} -> {plan.b.name} {row.get('status', '')} "
                f"{details} {row.get('error', '')}".rstrip(),
                flush=True,
            )
    return rows


def run_groups(plans, args, cfg):
    grouped = defaultdict(list)
    for plan in plans:
        grouped[plan.a.name, plan.a.system].append(plan)
    fep_common.STRICT_VERIFY = args.verify_all
    candidates = {
        case.name: case
        for p in plans
        if (p.directory / MANIFEST_NAME).is_file()
        or (args.mode != "status" and all(endpoint_paths(c)[-1].is_file() for c in (p.a, p.b)))
        for case in (p.a, p.b)
    }
    disulfides = verify_disulfides(list(candidates.values()), args.verify_all) if candidates else None
    tasks = [(items, cfg, args.mode, args.verify_all, disulfides) for items in grouped.values()]
    count = min(args.jobs, len(tasks))
    if count <= 1:
        return [row for task in tasks for row in group(*task)]
    # ParmEd 和 sander 有可变的进程级状态，各组用独立进程。
    with ProcessPoolExecutor(max_workers=count) as pool:
        futures = [pool.submit(group, *task) for task in tasks]
        return [row for future in futures for row in future.result()]


def summary(rows, args):
    if args.all:
        suffix = "" if args.system == "both" else "_" + args.system
    else:
        key = json.dumps([sorted(set(args.comparison)), args.system])
        suffix = "_selection_" + sha256(key.encode()).hexdigest()[:12]
    name = f"hybrid_build_summary{suffix}.csv"
    _write_reports(HERE, {name: (FIELDS, rows)})
    print(f"汇总 {HERE / name}")


def main(description):
    parser = argparse.ArgumentParser(description=description, allow_abbrev=False)
    select_arg = parser.add_mutually_exclusive_group(required=True)
    select_arg.add_argument("--all", action="store_true", help="所有已启用的比较")
    select_arg.add_argument("--comparison", action="append", metavar="ID", help="比较编号，可重复指定")
    modes = parser.add_mutually_exclusive_group(required=True)
    for flag, value, help_text in (
        ("--dry-run", "preview", "仅预览方向、突变、编号、电荷和输出路径，不依赖第 9 步"),
        ("--check-inputs", "check", "只读核验第 9 步末态及全部交接记录"),
        ("--status", "status", "只读核验已经发布的混合拓扑"),
        ("--run", "run", "构建缺失的混合拓扑，并写出本批汇总"),
    ):
        modes.add_argument(flag, dest="mode", action="store_const", const=value, help=help_text)
    parser.add_argument("--verify-all", action="store_true", help="对大文件也重算 SHA-256")
    parser.add_argument("--system", choices=(*SYSTEMS, "both"), default="both")
    parser.add_argument(
        "--jobs", type=int, default=os.environ.get("FEP_HYBRID_JOBS", "1"), help="并行 A 端组数"
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs 应为正整数")
    try:
        cfg = load()
        selection, lookup = select(args.comparison)
    except (ValueError, OSError, KeyError, RuntimeError) as exc:
        parser.error(str(exc))
    plans, rows, cache = [], [], {}
    systems = SYSTEMS if args.system == "both" else (args.system,)
    for edge in selection:
        try:
            for plan in paired_plans(edge, lookup, cache, cfg):
                if plan.a.system not in systems:
                    continue
                plans.append(plan)
                if args.mode == "preview":
                    details = " ".join(
                        f"{c.mutation}(:{c.amber} {c.template_a}->{c.template_b})" for c in plan.changes
                    )
                    ions = (
                        f" {abs(plan.delta)}×{'Na+' if plan.delta > 0 else 'Cl-'}" if plan.delta else ""
                    )
                    print(
                        f"{edge.comparison}/{edge.step or 'direct'} {plan.a.system} {edge.a} -> {edge.b} "
                        f"{details} ΔQ={plan.delta:+d} e{ions} {'|'.join(plan.flags) or '-'} "
                        f"-> {plan.directory.relative_to(HERE)}"
                    )
        except (ValueError, OSError, KeyError, IndexError, RuntimeError) as exc:
            print(f"FAIL {edge.comparison} {exc}")
            for system in systems:
                rows.append(
                    dict(
                        comparison_id=edge.comparison,
                        transformation_id=edge.step,
                        system=system,
                        step_from=edge.a,
                        step_to=edge.b,
                        status="FAIL",
                        quality="FAIL",
                        error=str(exc),
                    )
                )
    if args.mode != "preview":
        try:
            rows.extend(run_groups(plans, args, cfg))
        except fep_common.ERRORS as exc:
            parser.error(str(exc))
    if args.mode == "run":
        summary(rows, args)
    statuses = Counter(row["status"] for row in rows)
    fail = statuses["FAIL"]
    review = sum(row.get("quality") == "REVIEW" for row in rows)
    waiting = statuses["WAITING"]
    counts = f"{len(selection)} 个转换，{len(selection) * len(systems)} 个体系，其中 {sum(p.delta != 0 for p in plans)} 个改变净电荷"
    if args.mode == "preview":
        print(
            f"{counts}，{sum(bool(p.flags) for p in plans)} 个有预先复核提示，{fail} 个计划错误。只读预览。"
        )
    elif args.mode == "check":
        print(f"{counts}，{statuses['READY']} 个输入就绪，{waiting} 个等待上游，{fail} 个失败")
    elif args.mode == "status":
        print(
            f"{counts}，{statuses['VERIFIED']} 个已核验，{statuses['PENDING']} 个未构建，"
            f"{review} 个待复核，{fail} 个失败"
        )
    else:
        print(
            f"{counts}，{statuses['BUILT']} 个新建，{statuses['SKIP']} 个复用，"
            f"{waiting} 个等待上游，{review} 个待复核，{fail} 个失败"
        )
    return int(bool(fail or review or waiting))
