"""第 11 步入口。区分只读预览、写输入、调用 Amber 验证及正式采样，绝不自动启动上游。"""

import argparse
import sys
from contextlib import ExitStack

from fep_common import SYSTEMS

from hybrid_topology import config as hybrid
from hybrid_topology.plan import DEFAULT_BATCH, identifier
from hybrid_topology.records import MANIFEST_NAME

from .config import check, labels, load
from .handoff import STAGE, plans_for, verified_jobs
from .runner import validate_selected, windows
from .storage import confirm_inputs, locked, safe, window


def parse(description, argv):
    parser = argparse.ArgumentParser(description=description, allow_abbrev=False)
    select = parser.add_mutually_exclusive_group(required=True)
    select.add_argument("--all", action="store_true", help="本框架全部启用比较")
    select.add_argument("--comparison", action="append", metavar="ID", help="比较编号，可重复")
    parser.add_argument("--transformation", help="只选择指定比较的某一段")
    parser.add_argument("--system", choices=(*SYSTEMS, "both"), default="both")
    parser.add_argument("--batch", default=DEFAULT_BATCH, help="第 10 步的批次名，须与所选拓扑一致")
    parser.add_argument("--label", default="default", help="独立批次名。改参数时指定新名字")
    parser.add_argument(
        "--lambda",
        dest="lambdas",
        type=float,
        action="append",
        help="可重复，仅缩小执行选择，始终输出完整能量矩阵",
    )
    parser.add_argument("--replica", type=int, action="append", help="从 1 开始，可重复")
    parser.add_argument("--jobs", type=int, help="最多同时使用的 GPU 数")
    parser.add_argument("--gpus", help="environment/server.env 允许范围内的卡号或 UUID，逗号分隔")
    parser.add_argument("--verify-all", action="store_true", help="深度核验上游完成记录")
    parser.add_argument(
        "--accept-review",
        action="append",
        default=[],
        metavar="CODE",
        help="只在 --validate 时确认已查看第 10 步的几何或突变复核项，可重复",
    )
    modes = parser.add_mutually_exclusive_group(required=True)
    for flag, mode, help_text in (
        ("--dry-run", "preview", "只按第 4 步元数据预览，不需要已构建的混合拓扑"),
        ("--check-inputs", "check", "只读核验第 10 步交接记录、侧链、移水和离子决定"),
        ("--status", "status", "只读核对已准备的窗口、端点验收和已发布的分段"),
        ("--prepare", "prepare", "只生成第 11 步输入，不调用 PMEMD"),
        (
            "--validate",
            "validate",
            "联合弛豫局部蛋白和水，调用 PMEMD 核验端点、离子移动和约束，不做正式采样",
        ),
        ("--run", "run", "通过端点验证后逐窗独立最小化、平衡及 FEP 生产，复用合格分段"),
    ):
        modes.add_argument(flag, dest="mode", action="store_const", const=mode, help=help_text)
    args = parser.parse_args(argv)
    if args.jobs is not None and args.jobs < 1:
        parser.error("--jobs 应为正整数")
    if args.transformation and len(args.comparison or []) != 1:
        parser.error("--transformation 须对应单个 --comparison")
    if args.accept_review and args.mode != "validate":
        parser.error("--accept-review 只用于 --validate")
    return args


def choose(cfg, delta, args):
    grid = labels(cfg, delta)
    reps = list(range(1, cfg["windows"]["replicas"] + 1))
    if args.lambdas:
        check(
            all(0 <= x <= 1 and round(x, 4) == x and f"{x:.4f}" in grid for x in args.lambdas),
            f"所选 λ 不在网格内 {grid}",
        )
        grid = [x for x in grid if float(x) in args.lambdas]
    if args.replica:
        check(set(args.replica) <= set(reps), "重复编号超出配置")
        reps = [x for x in reps if x in args.replica]
    return [(rep, label) for rep in reps for label in grid]


def run(args):
    cfg, hcfg = load(), hybrid.load()
    identifier(args.label)
    identifier(args.batch)
    plans = plans_for(args, hcfg)
    if args.mode == "preview":
        total = 0
        for p in plans:
            n = len(choose(cfg, p.delta, args))
            total += n
            print(
                f"{p.edge.comparison}/{p.edge.step or 'direct'} {p.a.system} {p.mutations} "
                f"ΔQ={p.delta:+d} e {abs(p.delta)} 个离子，{n} 个任务，"
                f"每构象 {len(labels(cfg, p.delta))} 个状态，"
                f"{'ACES26 + 单侧下限' if p.delta else '常规软核'}"
            )
        print(f"FEP / MBAR 共 {total} 个窗口任务。仅预览，未核实上游可运行性。")
        return True
    if args.mode == "status":
        for p in plans:
            if not (p.directory / MANIFEST_NAME).is_file():
                print(f"WAITING 第 10 步 {p.directory}")
        plans = [p for p in plans if (p.directory / MANIFEST_NAME).is_file()]
        if not plans:
            return True
    jobs = verified_jobs(plans, cfg, hcfg, args)
    chosen = {j.key: choose(cfg, j.plan.delta, args) for j in jobs}
    for j in jobs:
        print(
            f"已核验 {j.key} ΔQ={j.plan.delta:+d} e，补偿离子 "
            f"{[r['hybrid_atom'] for r in j.ions]}，水冲突记录 {len(j.source['water_review']['decisions'])}，待复核 {j.reviews}"
        )
    if args.mode == "check":
        return True
    if args.mode == "status":
        for job in jobs:
            batch = chosen[job.key]
            existing = [(rep, lam) for rep, lam in batch if safe(window(job, rep, lam)).exists()]
            if len(existing) != len(batch):
                print(f"PENDING {job.key} {len(batch) - len(existing)} 个窗口尚未准备")
            chosen[job.key] = existing
            if existing:
                check(
                    (job.dest / "run_manifest.json").is_file(), f"存在窗口但缺少批次记录 {job.key}"
                )
        jobs = [j for j in jobs if (j.dest / "run_manifest.json").exists()]
    with ExitStack() as stack:
        if args.mode != "status":
            for job in sorted(jobs, key=lambda j: j.key):
                stack.enter_context(locked(job))
        for job in jobs:
            confirm_inputs(job, chosen[job.key], prepare=args.mode == "prepare")
        if args.mode == "prepare":
            print(f"仅生成第 11 步输入 {STAGE}，未启动计算")
            return True
        if args.mode == "validate":
            return validate_selected(jobs, args)
        return windows(jobs, chosen, args)


def main(description, argv=None):
    args = parse(description, argv)
    try:
        return 0 if run(args) else 1
    except (OSError, KeyError, IndexError, RuntimeError, ImportError, ValueError, TypeError) as exc:
        print(f"第 11 步停止，{type(exc).__name__} {exc}", file=sys.stderr)
        return 1
