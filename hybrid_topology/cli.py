"""第 10 步命令行。按转换选择复合物和游离态，按 A 端分组复用拓扑。
预览只读清单和第 4 步映射。变电荷时先生成离子确认表，批量校验后才能显式构建。
"""

import argparse
import csv
import json
import os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256

import fep_common
from fep_common import SYSTEMS, digest, require

from leap_build.report import _write_reports
from md_workflow import segments, selection

from . import ion_review
from .config import load
from .plan import HERE, metadata, paired_plans, select
from .records import (
    MANIFEST_NAME,
    check_destination,
    endpoint_paths,
    identity,
    publication,
    trajectory_digest,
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


class Source:
    """同一个 A 端的所有转换只载入一次结构、至多扫描一次 NPT。"""

    def __init__(self, case, cfg, disulfides):
        self.case = case
        self.cfg = cfg
        self.disulfides = disulfides
        self.seen = self.original = self.stats = None

    def verify(self):
        files = endpoint_paths(self.case)
        if self.seen is None:
            verify_endpoint(self.case, self.disulfides)
            self.seen = [(path, digest(path)) for path in files]
        else:
            require([(path, digest(path)) for path in files] == self.seen, "A 端输入变化，不能继续复用")

    def physical(self):
        if self.original is None:
            from .build import load_physical

            self.original = load_physical(self.case, metadata(self.case), self.cfg)
        return self.original

    def propose(self, plan, source_id):
        from .build import load_physical
        from .geometry import graft
        from .ion_pairs import candidates, scan_pairs

        a = self.physical()
        if self.stats is None:
            target = selection.selected(self.case)
            params = None
            if target.version != segments.BASE:
                _, params = segments.checked(self.case, target.version)
            self.stats = scan_pairs(a, target.file("nc"), self.cfg, params=params)
        b = load_physical(plan.b, metadata(plan.b), self.cfg)
        placed = graft(a, b, plan.changes, self.cfg)
        pool = candidates(a, b, placed, plan.delta, self.cfg, self.stats)
        return ion_review.evidence(plan, source_id, pool)


def _ions(row, plan, expected, source, mode, deep, book):
    """建议与验表不进入构建路径。结果仅绑定当前这支的决定，备注不影响复用。"""
    require(book is not None, "缺少离子确认表，请先 --suggest")
    source_id = ion_review.source_id(expected)
    if mode == "suggest":
        details = None if deep else book.existing(plan, source_id)
        if details is None:
            details = source.propose(plan, source_id)
        proposed = ion_review.suggestions(details)
        row.update(
            status="SUGGESTED" if proposed[0]["hint"] == "CHECK" else "NO_VALID_SET",
            proposal=details,
            ions=" ".join(r["suggested_atom"] for r in proposed),
        )
        return
    approved = book.approved(plan, source_id)
    if mode == "review":
        if deep:
            require(
                source.propose(plan, source_id) == book.existing(plan, source_id),
                "重新计算的离子证据与明细不符，请核对再 --suggest",
            )
        row.update(status="APPROVED", ions=" ".join(str(r["atom"]) for r in approved))
        return
    expected["ion_review"] = approved


def _check_tables(disulfides, book):
    for table in (disulfides, book):
        if table is not None:
            table.check_unchanged()


def group(plans, cfg, mode, deep, disulfides=None, book=None):
    """同组只复用一个 A 端，B 端按转换加载。建议由主进程统一合并。"""
    fep_common.STRICT_VERIFY = deep
    source = Source(plans[0].a, cfg, disulfides)
    rows = []
    for plan in plans:
        row = result(plan)
        rows.append(row)
        try:
            if not (plan.directory / MANIFEST_NAME).is_file():
                if mode in ("status", "run"):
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
            source.verify()
            verify_endpoint(plan.b, disulfides)
            if mode == "check":
                if plan.delta:
                    trajectory_digest(plan.a)
                row.update(status="READY")
                continue
            expected = identity(plan, cfg)
            if plan.delta:
                _ions(row, plan, expected, source, mode, deep, book)
            if mode in ("suggest", "review"):
                continue
            _check_tables(disulfides, book)
            if mode == "status":
                row.update(verify_result(plan.directory, expected), status="VERIFIED")
                continue
            require(mode == "run", "仅 --run 可构建混合拓扑")
            with publication(plan, expected, reviews=(disulfides, book)) as (work, outcome):
                if work is None:
                    _check_tables(disulfides, book)
                    row.update(outcome, status="SKIP")
                    continue
                from .build import build, load_physical

                original = source.physical()
                mutant = load_physical(plan.b, metadata(plan.b), cfg)
                try:
                    outcome.update(
                        build(work, plan, original, mutant, cfg, approved=expected.get("ion_review", ()))
                    )
                finally:
                    del mutant
            row.update(outcome, status="BUILT")
        except Exception as exc:
            # ParmEd 和可选数值引擎各有自己的异常类型。单个坏端点不能打断其他任务。
            row.update(status="FAIL", quality="FAIL", error=f"{type(exc).__name__} {exc}")
        finally:
            details = row.get("quality", "") if row.get("quality") != row.get("status") else ""
            print(
                f"  {plan.a.system} {plan.a.name} -> {plan.b.name} {row.get('status', '')} "
                f"{row.get('ions', details)} {row.get('error', '')}".rstrip(),
                flush=True,
            )
    return rows


def _reports_present(plan):
    # 一条支路尚未确认时，交由 group 单独报错，仍检查其他就绪的端点。
    try:
        return all(endpoint_paths(c)[-1].is_file() for c in (plan.a, plan.b))
    except (*fep_common.ERRORS, csv.Error, TypeError):
        return False


def run_groups(plans, args, cfg):
    charged = [plan for plan in plans if plan.delta]
    if args.mode in ("suggest", "review"):
        plans = charged
        if not plans:
            print("所选转换均不改变净电荷，无需离子确认表。")
            return []
    fep_common.STRICT_VERIFY = args.verify_all
    book = None
    if charged and (
        args.mode in ("suggest", "review", "run")
        or (args.mode == "status" and any((p.directory / MANIFEST_NAME).is_file() for p in charged))
    ):
        book = ion_review.Review(HERE)
    if args.mode == "run":
        # 在整个批次开始前检查所有需要人工决定的支路，防止已有部分产物才发现缺行。
        for p in charged:
            require(ion_review.key(p) in book.rows, f"{ion_review.key(p)} 缺少离子确认，请先 --suggest")
            book.approved(p, ion_review.source_id(identity(p, cfg)))

    grouped = defaultdict(list)
    for plan in plans:
        grouped[plan.a.name, plan.a.system].append(plan)
    candidates = {
        case.name: case
        for p in plans
        if (p.directory / MANIFEST_NAME).is_file()
        or (args.mode != "status" and _reports_present(p))
        for case in (p.a, p.b)
    }
    disulfides = verify_disulfides(list(candidates.values()), args.verify_all) if candidates else None
    tasks = [(items, cfg, args.mode, args.verify_all, disulfides, book) for items in grouped.values()]
    count = min(args.jobs, len(tasks))
    if count <= 1:
        rows = [row for task in tasks for row in group(*task)]
    else:
        # ParmEd 和 sander 有可变的进程级状态，各组用独立进程。
        with ProcessPoolExecutor(max_workers=count) as pool:
            futures = [pool.submit(group, *task) for task in tasks]
            rows = [row for future in futures for row in future.result()]
    _check_tables(disulfides, book)
    if args.mode == "suggest":
        if any(row["status"] in ("FAIL", "WAITING") for row in rows):
            print("本批未全部就绪，保留原表。可用 --comparison 或 --system 缩小选择。")
        else:
            batches = [row.pop("proposal") for row in rows]
            lookup = {ion_review.key(p): p for p in charged}
            require(load() == cfg, "生成建议期间参数发生变化")
            for details in batches:
                task = tuple(details[0][k] for k in ion_review.KEY)
                require(
                    details[0]["source_id"] == ion_review.source_id(identity(lookup[task], cfg)),
                    f"{task} 生成建议期间输入发生变化",
                )
            book.save(batches)
            print(f"人工确认 {HERE / ion_review.TABLE}，只读明细 {HERE / ion_review.DETAILS}")
    return rows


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
        ("--suggest", "suggest", "从 A 端 NPT 末段生成离子建议与明细，保留人工决定，不构建"),
        ("--check-review", "review", "只读核验已选变电荷任务的离子确认表，不构建"),
        ("--status", "status", "只读核验已经发布的混合拓扑"),
        ("--run", "run", "构建缺失的混合拓扑，并写出本批汇总"),
    ):
        modes.add_argument(flag, dest="mode", action="store_const", const=value, help=help_text)
    parser.add_argument(
        "--verify-all", action="store_true", help="重算大文件摘要，建议和验表模式还会重新扫描轨迹"
    )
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
    if rows and args.mode in ("suggest", "run"):
        print("所选转换存在计划错误，未写入建议或构建混合拓扑。")
        return 1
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
    counts = f"{len(selection)} 个转换，{len(selection) * len(systems)} 个体系，其中 {sum(p.delta != 0 for p in plans)} 个改变净电荷，需确认 {sum(abs(p.delta) for p in plans)} 个离子"
    if args.mode == "preview":
        print(
            f"{counts}，{sum(bool(p.flags) for p in plans)} 个有预先复核提示，{fail} 个计划错误。只读预览。"
        )
    elif args.mode == "check":
        print(f"{counts}，{statuses['READY']} 个输入就绪，{waiting} 个等待上游，{fail} 个失败")
    elif args.mode == "suggest":
        print(
            f"{counts}，{statuses['SUGGESTED']} 个有建议，{statuses['NO_VALID_SET']} 个无合格组合，"
            f"{waiting} 个等待上游，{fail} 个失败。仅生成建议，未构建。"
        )
    elif args.mode == "review":
        print(
            f"{counts}，{statuses['APPROVED']} 个已确认，{waiting} 个等待上游，{fail} 个失败。只读验表。"
        )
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
    return int(bool(fail or review or waiting or statuses["NO_VALID_SET"]))
