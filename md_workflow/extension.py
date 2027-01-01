"""第 8 步可选的无约束 NPT 续跑。--suggest 只登记计划，人工填写 EXTEND 和原因后
--run 才可启动。原始三段及第 9 步一律只读。--export 单独导出去水副本，不申请 GPU。
"""

import argparse
import csv
import json
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import fep_common as common
from amber_io import load_build
from fep_common import digest, require
from local_runtime import dispatch, engine, workers

from .config import _positive, _read, _table
from .engine import completed
from .logs import BAD_LOG
from .segments import (
    BASE,
    OUTPUTS,
    PLAN,
    append_rows,
    checked,
    evidence,
    locked,
    mdin,
    parameters,
    parse,
    rows,
    segment,
    table,
    version,
    versions,
)
from .trajectory import check_trajectory, reader


def settings():
    raw = (common.ROOT.parent / "config/simulation_config.toml").read_bytes()
    cfg = _table(_read(raw), "npt_extension", {"duration_ps", "analysis_block_ps", "inherit_npt3"})
    require(cfg["inherit_npt3"] is True, "续跑必须继承无约束 NPT3 设置")
    for name in ("duration_ps", "analysis_block_ps"):
        _positive(name, cfg[name], integer=True)
    return cfg


def suggest(case, source, duration):
    previous, params = checked(case, source)
    parameters(params, duration)
    return dict(
        design_id=case.name,
        system=case.system,
        source=source,
        source_sha256=digest(previous.record),
        duration_ps=str(duration),
        decision="PENDING",
        reason="",
    )


def planned(case, source):
    key = (case.name, case.system, source)
    item = rows(8, PLAN).get(key)
    require(item is not None, f"{key} 未登记，请先 --suggest")
    require(item["decision"] in {"EXTEND", "PENDING", "HOLD"}, f"{key} 续跑决定无效")
    require(item["duration_ps"].isdecimal(), f"{key} 时长应为整数 ps")
    return item


def task(case, item):
    previous, before = checked(case, item["source"])
    require(digest(previous.record) == item["source_sha256"], "计划绑定的来源记录已变化")
    duration = int(item["duration_ps"])
    params = parameters(before, duration)
    number = parse(previous.version)[0] + 1
    target = segment(case, version(number, duration))
    chain = versions(case)
    if len(chain) > number:
        require(chain[number] == target.version, "同一轮已有其他时长的续跑，不能覆盖或分叉")
        checked(case, target.version)
        return None
    require(chain[-1] == previous.version, "必须从上一次有效末态接续")
    return previous, before, target, params


def verify_frames(path, top, state, params):
    """首次发布时分块核验全轨迹，拒绝中途非有限值、无效盒或不同步的末态。"""
    import numpy as np

    check_trajectory(path, params, len(top.atom_names))
    with reader()(path) as dataset:
        for name in ("coordinates", "cell_lengths", "cell_angles"):
            if name != "coordinates":
                require(dataset.variables[name].shape == (params["frames"], 3), f"{name} 维度错误")
            for offset in range(0, params["frames"], 16):
                arr = np.ma.asarray(dataset.variables[name][offset : offset + 16]).copy()
                require(
                    not np.ma.is_masked(arr)
                    and np.isfinite(arr).all()
                    and np.max(np.abs(arr)) < 1e20,
                    f"{name} 含异常值",
                )
                if name != "coordinates":
                    require(
                        (arr > 0).all() and (name != "cell_angles" or (arr < 180).all()),
                        f"无效周期盒 {name}",
                    )
            if name == "coordinates":
                reference = np.asarray(state.coordinates).reshape(-1, 3)
            else:
                reference = state.box[:3] if name == "cell_lengths" else state.box[3:]
            require(
                np.allclose(arr[-1], reference, rtol=1e-6, atol=0.002),
                f"轨迹与重启末态不同步 {name}",
            )


def run_one(case, item, device, executable, revision, reviews):
    with locked(case.directory(8)):
        current = task(case, item)
        if current is None:
            print(f"SKIP verified {case.name} {case.system}")
            return
        previous, before, target, params = current
        context = evidence(case, previous, target, params)
        top, _, build = load_build(case)
        _, cell, _ = completed(previous.directory, previous.stem, top, before)
        require(params["cutoff_angstrom"] < cell.fast_radius, "续跑起始周期盒过小")
        block = settings()["analysis_block_ps"]
        stride = params["ntwx"] * params["dt_ps"]
        n = round(block / stride)
        require(n > 0 and abs(n * stride - block) < 1e-8, "分块长度需要是保存帧间隔的整数倍")
        text = mdin(case, params)
        source = item["source"]
        require(planned(case, source) == item, "排队期间续跑计划变化")
        reviews.check_unchanged()
        work = target.directory
        require(work.resolve() == work, f"不接受重定向的目录 {work}")
        # 独占新目录。失败或中断也保留现场，后续任务不会以 -O 覆盖它。
        work.mkdir(parents=True, exist_ok=False)
        target.file("in").write_text(text, encoding="ascii")
        start = datetime.now().astimezone().isoformat()
        topology = build.parent / "system.prmtop"
        links = (topology, previous.file("rst7"))
        for path in links:
            (work / path.name).symlink_to(path)
        cmd = [
            executable,
            "-i",
            target.file("in").name,
            "-p",
            topology.name,
            "-c",
            previous.file("rst7").name,
            "-o",
            target.file("out").name,
            "-r",
            target.file("rst7").name,
            "-x",
            target.file("nc").name,
            "-inf",
            target.file("mdinfo").name,
        ]
        print(f"RUN {case.name} {case.system} {target.version} {device}", flush=True)
        log = target.file("engine.log")
        try:
            with log.open("x") as stream:
                result = subprocess.run(
                    cmd,
                    cwd=work,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    check=False,
                    env=dict(os.environ, CUDA_VISIBLE_DEVICES=device),
                )
        finally:
            for path in links:
                (work / path.name).unlink(missing_ok=True)
        end = datetime.now().astimezone().isoformat()
        require(
            result.returncode == 0 and not BAD_LOG.search(log.read_text(errors="replace")),
            f"Amber 续跑失败，保留现场 {work}",
        )
        state, _, _ = completed(work, target.stem, top, params)
        verify_frames(target.file("nc"), top, state, params)
        require(target.file("mdinfo").stat().st_size, f"缺少续跑快照 {work}")
        outputs = {target.file(k).name: digest(target.file(k)) for k in OUTPUTS}
        require(target.file("in").read_text("ascii") == text, "续跑输入在运行期间变化")
        checked(case, source)
        reviews.check_unchanged()
        require(
            planned(case, source) == item and evidence(case, previous, target, params) == context,
            "运行期间续跑计划或来源文件变化，请保留现场",
        )
        # 分块仅为后续检查提供帧号，完成模拟不代表平衡已通过。
        meta = dict(
            context,
            outputs=outputs,
            status="DONE",
            start_ps=before["end_ps"],
            blocks_1based=[
                [k + 1, min(k + n, params["frames"])] for k in range(0, params["frames"], n)
            ],
            trajectory=target.file("nc").relative_to(common.ROOT).as_posix(),
            trajectory_bytes=target.file("nc").stat().st_size,
            engine=Path(executable).name,
            gpu=device,
            started_at=start,
            finished_at=end,
            commit=revision,
            script_sha256=digest(Path(__file__)),
        )
        tmp = work / ".manifest.tmp"
        tmp.write_text(json.dumps(meta, indent=2, sort_keys=True, allow_nan=False) + "\n")
        tmp.rename(target.record)
        print(f"DONE {case.name} {case.system} {target.version}", flush=True)


def run(args):
    common.STRICT_VERIFY = args.verify_all
    cfg = settings()
    parse(args.source)
    require(args.jobs is None or args.jobs > 0, "--jobs 必须为正整数")
    require(
        args.suggest or args.duration_ps is None, "修改时长请在 --suggest 时指定或编辑未执行的计划"
    )
    cases = common.cases(args, 8)
    if args.suggest:
        duration = args.duration_ps if args.duration_ps is not None else cfg["duration_ps"]
        proposals = [suggest(c, args.source, duration) for c in cases]
        append_rows(8, PLAN, proposals)
        print("请人工填写 duration_ps、decision=EXTEND 和 reason，保留来源摘要。")
        return 0

    pending = []
    book = rows(8, PLAN)
    matched = 0
    for case in cases:
        key = (case.name, case.system, args.source)
        if key not in book:
            require(not args.design or args.system == "both", f"{key} 缺少计划")
            continue
        matched += 1
        item = planned(case, args.source)
        spec = task(case, item)
        label = f"{case.name} {case.system}"
        if spec is None:
            target = segment(case, version(parse(args.source)[0] + 1, int(item["duration_ps"])))
            print(f"SKIP verified {label} {target.version}")
            if args.export:
                from .extension_export import export

                export(case, target)
            continue
        previous, before, target, params = spec
        print(
            f"PENDING {label} {item['decision']} {previous.version} -> {target.version} "
            f"{before['end_ps']:g} -> {params['end_ps']:g} ps, {params['frames']} frames"
        )
        require(not args.export, f"尚未完成不可导出 {label}")
        if args.dry_run:
            print(mdin(case, params).rstrip())
        if args.run and item["decision"] == "EXTEND":
            require(item["reason"].strip(), f"请填写续跑原因 {label}")
            pending.append((case, item))
        elif args.run and args.design and args.system != "both":
            raise ValueError(f"尚未批准续跑 {label}")
    require(matched, f"没有匹配的续跑计划，请先 --suggest 并核对 {table(8)}")
    if not pending:
        return 0
    reviews = common.disulfide_review().preflight([c for c, _ in pending], args, stage=8)
    reader()
    executable = engine(8)
    git = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=common.ROOT, text=True, capture_output=True, check=False
    )
    revision = git.stdout.strip() if git.returncode == 0 else None

    def execute(pair, device):
        case, item = pair
        try:
            run_one(case, item, device, executable, revision, reviews)
            return True
        except (*common.ERRORS, csv.Error, TypeError, OverflowError) as error:
            print(f"FAILED {case.name} {case.system} {error}", file=sys.stderr)
            return False

    with workers(8, args, len(pending)) as slots:
        return int(not all(dispatch(pending, slots, execute)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--extend", required=True, action="store_true")
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--design", action="append")
    choice.add_argument("--all", action="store_true")
    parser.add_argument("--system", choices=(*common.SYSTEMS, "both"), default="both")
    parser.add_argument("--source", default=BASE, help="从 npt3 或 ext01_2ns 等确切版本继续")
    parser.add_argument("--duration-ps", type=int, help="首次登记的时长，默认读取配置")
    parser.add_argument("--gpus")
    parser.add_argument("--jobs", type=int)
    parser.add_argument("--verify-all", action="store_true")
    mode = parser.add_mutually_exclusive_group(required=True)
    for flag in ("suggest", "dry-run", "status", "run", "export"):
        mode.add_argument("--" + flag, action="store_true")
    try:
        return run(parser.parse_args())
    except (*common.ERRORS, csv.Error, TypeError, OverflowError) as exc:
        parser.error(str(exc))
