"""按 environment/server.env 选取 PMEMD 和空闲 CUDA 卡。所有子进程在第 11 步新目录内运行。"""

import os
import subprocess
from pathlib import Path

from fep_common import digest
from local_runtime import dispatch, engine, workers

from .config import check
from .restraints import disang

# 与第 8 步共用 PMEMD、GPU 锁和显卡可见范围。仅复用调度接口，不会调第 8 步脚本。
CUDA_PROFILE = 8


def executable():
    path = Path(engine(CUDA_PROFILE))
    return path, {"sha256": digest(path), "amber_tag": os.environ.get("FEP_AMBER_TAG", "")}


def execute(
    job,
    binary,
    gpu,
    folder,
    mdin,
    top,
    start,
    wall,
    forces=None,
    restart="restart.rst7",
    *,
    reference=None,
):
    job.unchanged()
    (folder / "mdin").write_text(mdin, encoding="ascii")
    restraint = disang(job) if wall else None
    if wall:
        (folder / "ions.RST").write_text(restraint, encoding="ascii")
    command = [
        str(binary),
        "-i",
        "mdin",
        "-o",
        "mdout",
        "-p",
        str(top),
        "-c",
        str(start),
        "-r",
        str(restart),
        "-inf",
        "mdinfo",
    ]
    if reference is not None:
        command += ["-ref", str(reference)]
    else:
        command += ["-frc", str(forces)] if forces else ["-x", "trajectory.nc"]
    with (folder / "engine.log").open("x") as log:
        process = subprocess.run(
            command,
            cwd=folder,
            check=False,
            env=dict(os.environ, CUDA_VISIBLE_DEVICES=gpu),
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    check(
        process.returncode == 0,
        f"PMEMD 退出码 {process.returncode}，查看 {folder}/engine.log 和 mdout",
    )
    check(
        (folder / "mdin").read_text(encoding="ascii") == mdin
        and (not wall or (folder / "ions.RST").read_text(encoding="ascii") == restraint),
        f"执行中的参数或约束被修改 {folder}",
    )
    job.unchanged()


def scheduled(items, args, function):
    if not items:
        print("没有待计算任务，未查询或占用显卡")
        return []
    with workers(CUDA_PROFILE, args, len(items)) as devices:
        return dispatch(items, devices, function)
