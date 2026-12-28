"""本机并发调度。按允许范围和实时负载选卡，同一张卡串行处理端点。
只为待运行的任务申请资源，子进程分别设置 CUDA_VISIBLE_DEVICES。
"""

import csv
import fcntl
import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
from pathlib import Path
from queue import SimpleQueue
from threading import local

GPU_STAGES = (5, 7, 8)


def engine(stage, preview=False):
    """在调度前只查找一次本阶段程序，避免数十个端点重复报同一环境错误。"""
    tools = {
        4: ("TLEAP", "tleap"),
        5: ("PMEMD_MIN", "pmemd.cuda"),
        6: ("CPPTRAJ", "cpptraj"),
        7: ("PMEMD", "pmemd.cuda"),
        8: ("PMEMD", "pmemd.cuda"),
    }
    if stage not in tools:
        return None
    variable, default = tools[stage]
    binary = os.environ.get(variable, default)
    if preview:
        return binary
    found = shutil.which(binary)
    if not found:
        raise RuntimeError(f"未找到 {binary}。请在 environment/server.env 核对 {variable}。")
    return os.path.abspath(found)


def ids(text):
    if text == "auto":
        return None
    values = [s.strip() for s in text.split(",")]
    if len(values) != len(set(values)) or not all(
        re.fullmatch(r"\d+|GPU-[a-fA-F0-9-]+", s) for s in values
    ):
        raise ValueError(f"GPU 列表为空、重复或格式不正确 {text!r}")
    return values


def gpu_inventory():
    """一次读取所有卡，用 UUID 识别物理卡，避免进程内重新编号导致串卡。"""
    cmd = [
        os.environ.get("FEP_NVIDIA_SMI", "nvidia-smi"),
        "--query-gpu=index,uuid,memory.used,utilization.gpu",
        "--format=csv,noheader,nounits",
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=15, check=True)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        raise RuntimeError(f"无法读取 NVIDIA 设备信息 {error}") from error
    cards = {}
    for row in csv.reader(result.stdout.splitlines()):
        index, uuid, used, util = [item.strip() for item in row]
        if not index.isdecimal() or not re.fullmatch(r"GPU-[a-fA-F0-9-]+", uuid):
            raise ValueError(f"无法识别 GPU 信息 {row}")
        cards[index] = (uuid, int(used), int(util))
    if not cards:
        raise ValueError("未发现 GPU")
    return cards


def eligible(cards, requested):
    """配置和用户已有的可见范围均为上限，命令行只能缩小范围。"""
    aliases = {uuid: i for i, (uuid, _, _) in cards.items()}

    def resolve(text):
        values = ids(text)
        if values is None:
            return list(cards)
        indices = [aliases.get(s, s) for s in values]
        if not set(indices) <= cards.keys() or len(set(indices)) != len(indices):
            raise ValueError(f"GPU 不存在或重复 {text}，请核对 environment/server.env")
        return indices

    visible = resolve(os.environ.get("CUDA_VISIBLE_DEVICES", "auto"))
    configured = resolve(os.environ.get("FEP_GPU_IDS", "auto"))
    allowed = [i for i in configured if i in visible]
    chosen = allowed if requested in (None, "auto") else resolve(requested)
    if not set(chosen) <= set(allowed):
        raise ValueError(f"请求的 GPU 超出允许范围 {allowed}")
    return chosen


@contextmanager
def workers(stage, args, count):
    """只为未完成的端点创建工作线程。未占到卡时不启动新的模拟。"""
    if stage not in GPU_STAGES:
        # 建模、最小化检查和末态复核从服务器配置读取并发。直接调用且未加载该配置时顺序处理。
        default = os.environ.get("FEP_CPU_JOBS", "1") if stage in (4, 6, 9) else "1"
        n = min(count, args.jobs or int(default))
        if n < 1:
            raise ValueError("CPU 并发数必须为正整数")
        yield [None] * n
        return
    cards = gpu_inventory()
    chosen = eligible(cards, args.gpus)
    lock_dir = Path(os.environ.get("FEP_GPU_LOCK_DIR", f"/tmp/fep-vhh-gpus-{os.getuid()}"))
    lock_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
    limit = min(count, args.jobs or len(chosen))
    devices = []
    with ExitStack() as stack:
        for i in chosen:
            uuid, used, util = cards[i]
            if used > int(os.environ.get("FEP_MAX_GPU_MIB", "1024")) or util > int(
                os.environ.get("FEP_MAX_GPU_UTIL", "5")
            ):
                print(f"  GPU {i} 占用 {used} MiB，利用率 {util}%，本批跳过")
                continue
            lock = stack.enter_context((lock_dir / f"{uuid}.lock").open("a"))
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                print(f"  GPU {i} 已由其他 FEP 任务占用，本批跳过")
                continue
            devices.append(uuid)
            print(f"  GPU {i} -> {uuid}")
            if len(devices) >= limit:
                break
        if not devices:
            raise RuntimeError("没有可用 GPU，本次未启动计算。请检查显卡占用或调整允许的卡号。")
        yield devices


def dispatch(selected, slots, execute):
    """线程与卡一一对应，空闲线程自动领取下一项。返回顺序与清单一致。"""
    if len(slots) == 1:
        return [execute(case, slots[0]) for case in selected]
    pool = SimpleQueue()
    for slot in slots:
        pool.put(slot)
    context = local()

    def initialize():
        context.gpu = pool.get_nowait()

    def run(case):
        return execute(case, context.gpu)

    with ThreadPoolExecutor(max_workers=len(slots), initializer=initialize) as executor:
        return list(executor.map(run, selected))
