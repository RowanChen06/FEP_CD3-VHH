"""通过 run_fep.sh 使用。setup 为新机器生成不进 Git 的配置，doctor 只读核对当前环境。
setup --his 只预览，追加 --install 才向个人目录补装缺失工具。不改 Amber 环境和项目端点。
"""

import argparse
import csv
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
from collections import defaultdict
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as package_version
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# 通过绝对路径启动时仍要能导入仓库内的框架、共享模块与环境检查。
if not __package__:
    sys.path.insert(0, str(ROOT))

from environment.his_environment import (
    FOLDERS,
    WHEELS,
    his_tools,
    install_missing,
    tools_root,
)


def framework_dirs(root):
    """按仓库一级目录中的设计清单发现框架。列目录时不加载任何框架代码。"""
    return sorted(p.parent for p in root.glob("*/design_manifest.csv") if p.is_file())


def schedulers():
    """按路径读取各框架的选卡逻辑。目录名可含点号、空格，不必是 Python 包名。"""
    modules = []
    for folder in framework_dirs(ROOT):
        path = folder / "local_runtime.py"
        if not path.is_file():
            print(
                f"[提醒] {folder.name} 缺少 local_runtime.py，跳过该框架的选卡检查。", file=sys.stderr
            )
            continue
        spec = spec_from_file_location(f"_fep_runtime_{len(modules)}", path)
        if spec is None or spec.loader is None:
            raise ImportError(f"无法加载 {path}")
        runtime = module_from_spec(spec)
        spec.loader.exec_module(runtime)
        modules.append(runtime)
    if not modules:
        raise ValueError("未找到同时含 design_manifest.csv 和 local_runtime.py 的框架")
    return modules


def setup(args):
    """只保存换机需要的变量。后续由 server.env 根据两个根目录重新推导所有工具路径。"""
    values = {"FEP_SERVER": "custom"}
    paths = {
        "AMBERHOME": args.amberhome or os.getenv("AMBERHOME"),
        "FEP_CONDA_PREFIX": args.conda_prefix
        or os.getenv("FEP_CONDA_PREFIX")
        or os.getenv("CONDA_PREFIX"),
    }
    if args.user_tools is not None:
        paths["FEP_USER_TOOLS"] = args.user_tools
    if args.conda_sh is not None:
        paths["FEP_CONDA_SH"] = args.conda_sh
    for key, path in paths.items():
        if not path or not Path(path).is_absolute() or any(c in path for c in ":\r\n"):
            raise ValueError(f"{key} 需要绝对路径，不能含冒号或换行")
        values[key] = str(Path(path))
    if args.user_tools is not None:
        tools_root(args.user_tools, values["AMBERHOME"], values["FEP_CONDA_PREFIX"])
    args.cpu_jobs = 4 if args.cpu_jobs is None else args.cpu_jobs
    args.gpu_ids = "auto" if args.gpu_ids is None else args.gpu_ids
    if args.cpu_jobs < 1:
        raise ValueError("--cpu-jobs 必须是正整数")
    for runtime in schedulers():
        runtime.ids(args.gpu_ids)
    values.update(FEP_GPU_IDS=args.gpu_ids, FEP_CPU_JOBS=str(args.cpu_jobs))
    text = "# 本机覆盖项。可继续指定 PMEMD、FEP_PYTHON 等路径，其他值由 server.env 提供。\n"
    text += "".join(f"export {k}={shlex.quote(v)}\n" for k, v in values.items())
    if args.dry_run:
        print(text, end="")
        return
    target = HERE / "server.local.env"
    if os.environ.get("FEP_CONFIG"):
        raise ValueError("FEP_CONFIG 优先于本机配置，请先取消它或直接修改指定文件")
    if os.path.lexists(ROOT / "server.local.env"):
        raise ValueError("根目录已有 server.local.env，未覆盖。请将原文件移到 environment/ 后编辑。")
    try:
        with target.open("x", encoding="utf-8") as output:
            output.write(text)
    except FileExistsError as exc:
        raise ValueError(f"已存在 {target}，未覆盖。请编辑原文件或用 --dry-run 预览。") from exc
    print(f"已创建 {target}。请用 ./run_fep.sh doctor 检查实际路径和设备。")


class Report:
    def __init__(self, strict=False):
        self.strict = strict
        self.errors = self.warnings = 0

    def issue(self, message, *, optional=False):
        if optional:
            self.warnings += 1
            print("[提醒]", message)
        else:
            self.errors += 1
            print("[失败]", message)

    def compare(self, key, actual, *, title=None, tolerance=0, contains=False):
        """普通体检报告规格差异，严格体检还将差异计为失败。可选软件单独提示。"""
        expected = os.environ.get("FEP_EXPECT_" + key)
        label = title or key
        detail = f"{label} = {actual if actual is not None else '未检测到'}"
        if expected:
            if tolerance:
                match = actual is not None and abs(float(actual) - float(expected)) <= tolerance
            elif contains:
                match = expected.casefold() in str(actual).casefold()
            else:
                match = str(actual).casefold() == expected.casefold()
            if not match:
                self.issue(f"{detail}，预期 {expected}", optional=not self.strict)
                return
        print(" ", detail)


def query(*cmd):
    result = subprocess.run(
        cmd, check=False, capture_output=True, text=True, timeout=15, env=dict(os.environ, LC_ALL="C")
    )
    if result.returncode:
        message = (result.stderr.strip() or result.stdout.strip()).splitlines()
        raise ValueError(f"{cmd[0]} 返回 {result.returncode}，{message[0] if message else '无输出'}")
    return result.stdout


def read_line(path):
    try:
        return Path(path).read_text().strip()
    except OSError:
        return None


def cpu_info():
    def fields(rows):
        for row in rows:
            yield row["field"].rstrip(":"), row.get("data")
            yield from fields(row.get("children", []))

    info = dict(fields(json.loads(query("lscpu", "-J", "-B"))["lscpu"]))
    l3 = re.match(r"\d+", info.get("L3 cache") or "")
    sockets = int(info.get("Socket(s)") or 0)
    cores = sockets * int(info.get("Core(s) per socket") or 0)
    return {
        "CPU": re.sub(r"\(R\)|\(TM\)", "", info.get("Model name") or ""),
        "SOCKETS": sockets or None,
        "CORES": cores or None,
        "THREADS": info.get("CPU(s)"),
        "NUMA": info.get("NUMA node(s)"),
        "L3_MIB": int(l3[0]) // 2**20 if l3 else None,
    }


def hardware(report):
    print("\n[主机与存储]")
    report.compare("OS", platform.freedesktop_os_release().get("PRETTY_NAME"), contains=True)
    report.compare("KERNEL", platform.release())
    report.compare("ARCH", platform.machine())
    report.compare("MODEL", read_line("/sys/class/dmi/id/product_name"), contains=True)
    report.compare("BOARD", read_line("/sys/class/dmi/id/board_name"))
    report.compare("BIOS", read_line("/sys/class/dmi/id/bios_version"))
    try:
        for key, value in cpu_info().items():
            report.compare(key, value, contains=key == "CPU")
    except (OSError, subprocess.SubprocessError, ValueError, KeyError) as exc:
        report.issue(f"无法读取 CPU 拓扑 {exc}", optional=not report.strict)
    mem = dict(re.findall(r"^(\w+):\s+(\d+) kB", read_line("/proc/meminfo") or "", re.MULTILINE))
    for field, key, tolerance in (("MemTotal", "RAM_GIB", 32), ("SwapTotal", "SWAP_GIB", 1)):
        gib = round(int(mem[field]) / 2**20, 1) if field in mem else None
        report.compare(key, gib, tolerance=tolerance)
    mounts = {
        s[1]: s[2] for s in (line.split() for line in (read_line("/proc/mounts") or "").splitlines())
    }
    for name in os.environ.get("FEP_EXPECT_DATA_MOUNTS", "").split():
        report.compare("DATA_FS", mounts.get(name), title=f"{name} 文件系统")
        if name in mounts:
            usage = shutil.disk_usage(name)
            report.compare(
                "DATA_TIB", round(usage.total / 2**40, 2), title=f"{name} 容量 (TiB)", tolerance=0.35
            )
            print(f"  {name} 可用 {usage.free / 2**30:.1f} GiB")
    interface = os.environ.get("FEP_EXPECT_NETWORK")
    if interface:
        state = read_line(f"/sys/class/net/{interface}/operstate")
        if state != "up":
            report.issue(f"网卡 {interface} 状态 {state or '未知'}", optional=not report.strict)
        else:
            print(f"  {interface} 已启用")
    print(f"  项目 {ROOT}，所在分区可用 {shutil.disk_usage(ROOT).free / 2**30:.1f} GiB")


def positive_int(name, *, minimum=1, maximum=None):
    value = int(os.environ[name])
    if value < minimum or maximum is not None and value > maximum:
        raise ValueError(f"{name} 超出范围，当前为 {value}")
    return value


def gpu_cards(tool):
    """一次查询全部设备。非 MIG 平台可能没有 ECC、MIG 查询字段。"""
    fields = "index,uuid,memory.used,utilization.gpu,name,memory.total,driver_version"
    try:
        raw = query(
            tool,
            "--query-gpu=" + fields + ",ecc.mode.current,mig.mode.current,compute_cap",
            "--format=csv,noheader,nounits",
        )
    except ValueError:
        raw = query(tool, "--query-gpu=" + fields, "--format=csv,noheader,nounits")
    cards, values = {}, defaultdict(lambda: defaultdict(list))
    uuids = set()
    for line in csv.reader(raw.splitlines()):
        row = [x.strip() for x in line]
        if len(row) not in (7, 10):
            raise ValueError("nvidia-smi 的输出字段数量不符")
        idx, uuid, used, util, name, memory, driver, ecc, mig, capability = row + [None] * (
            10 - len(row)
        )
        if (
            not idx.isdecimal()
            or not re.fullmatch(r"GPU-[a-fA-F0-9-]+", uuid)
            or idx in cards
            or uuid in uuids
        ):
            raise ValueError(f"GPU 编号或 UUID 无效或重复，卡号 {idx}")
        if not (0 <= int(used) <= int(memory) and 0 <= int(util) <= 100):
            raise ValueError(f"GPU {idx} 的显存或利用率无效")
        cards[idx] = (uuid, int(used), int(util))
        uuids.add(uuid)
        for key, value in (
            ("GPU_NAME", name),
            ("GPU_MIB", int(memory)),
            ("DRIVER", driver),
            ("ECC", ecc),
            ("MIG", mig),
            ("COMPUTE_CAP", capability),
        ):
            values[key][value].append(idx)
    if not cards:
        raise ValueError("nvidia-smi 未返回任何显卡")
    return cards, values


def gpu(report):
    print("\n[GPU 规格与当前可见范围]")
    tool = os.environ["FEP_NVIDIA_SMI"]
    cards, values = gpu_cards(tool)
    report.compare("GPU_COUNT", len(cards))
    for key, groups in values.items():
        for value, indices in groups.items():
            report.compare(
                key,
                value,
                title=f"{key}（卡 {','.join(indices)}）",
                contains=key == "GPU_NAME",
                tolerance=128 if key == "GPU_MIB" else 0,
            )
    match = None
    for args in (("--version",), ()):
        try:
            match = re.search(
                r"CUDA(?: UMD)? Version\s*:\s*([\d.]+)", query(tool, *args), re.IGNORECASE
            )
        except (OSError, ValueError, subprocess.SubprocessError):
            continue
        if match:
            break
    report.compare("CUDA", match[1] if match else None, title="驱动支持的 CUDA 上限")
    if build := os.environ.get("FEP_PMEMD_BUILD"):
        print(f"  pmemd.cuda 编译信息（来自服务器记录）= {build}")
    mib = positive_int("FEP_MAX_GPU_MIB", minimum=0)
    util = positive_int("FEP_MAX_GPU_UTIL", minimum=0, maximum=100)
    print(
        "  CUDA_VISIBLE_DEVICES =",
        os.environ.get("CUDA_VISIBLE_DEVICES", "未限定"),
        " FEP_GPU_IDS =",
        os.environ["FEP_GPU_IDS"],
    )
    choices = [runtime.eligible(cards, None) for runtime in schedulers()]
    if not choices[0] or any(choice != choices[0] for choice in choices):
        raise ValueError("各框架可见 GPU 为空或不一致，请检查配置与 CUDA_VISIBLE_DEVICES")
    free = [i for i in choices[0] if cards[i][1] <= mib and cards[i][2] <= util]
    print(f"  允许的卡号 {','.join(choices[0])}，符合负载阈值的卡号 {','.join(free) or '无'}")
    if not free:
        report.issue("允许的显卡当前均在忙。启动时会重新检查占用和锁。", optional=True)


def activation(report):
    """检查入口实际激活的解释器。Conda 只在有激活钩子的部署中使用。"""
    print("\n[运行环境]")
    for key in ("AMBERHOME", "FEP_CONDA_PREFIX"):
        report.compare(key.removeprefix("FEP_"), os.environ[key])
    report.compare("PYTHON", platform.python_version())
    configured = os.environ["FEP_PYTHON"]
    if not shutil.which(configured):
        report.issue(f"未找到可执行程序 FEP_PYTHON={configured}")
    else:
        print(f"  FEP_PYTHON = {configured}")
    if Path(sys.prefix).resolve() != Path(os.environ["FEP_CONDA_PREFIX"]).resolve():
        report.issue(
            f"Python 实际环境 {sys.prefix} 与 FEP_CONDA_PREFIX 不一致", optional=not report.strict
        )
    if script := os.environ.get("FEP_CONDA_SH"):
        if not Path(script).is_file() or not os.access(script, os.R_OK):
            report.issue(f"无法读取 Conda 初始化脚本 {script}")
        else:
            print(f"  {script} → conda activate {os.environ['FEP_CONDA_TARGET']}")
        exe = os.environ.get("CONDA_EXE")
        report.compare("CONDA_EXE", exe)
        if exe and not shutil.which(exe):
            report.issue(f"Conda 入口不可执行 {exe}")
        if os.environ["FEP_SERVER"] == "pro6000":
            missing = [
                key
                for key in ("PATH", "LD_LIBRARY_PATH", "PYTHONPATH", "PERL5LIB", "QUICK_BASIS")
                if not os.environ.get(key)
            ]
            if missing:
                report.issue(
                    f"激活后缺少 {', '.join(missing)}，请核实 amber26 钩子", optional=not report.strict
                )


def prepare_his(install):
    """与 doctor 复用同一套检查。预览与补装均不生成 environment/server.local.env。"""
    if not os.environ.get("FEP_CONDA_PREFIX"):
        raise ValueError("请通过 ./run_fep.sh setup --his 加载服务器配置")
    report = Report()
    activation(report)
    if Path(sys.prefix).resolve() != Path(os.environ["FEP_CONDA_PREFIX"]).resolve():
        raise ValueError("当前解释器并非项目配置的 Python，停止准备 HIS 工具")
    missing = his_tools(report, required=True, planning=True)
    if not missing and not report.errors:
        print("所需工具均可复用，无需安装。")
        return 0
    if missing:
        root = tools_root(os.environ.get("FEP_USER_TOOLS"), os.environ["AMBERHOME"], sys.prefix)
        print("\n[待补装]")
        for key in missing:
            dest = root / FOLDERS[key]
            print(f"  {WHEELS.get(key, key + ' 4.17')} → {dest}")
            if os.path.lexists(dest):
                report.issue(f"{dest} 已存在，未覆盖。请检查目录或使用其他 FEP_USER_TOOLS")
    if report.errors:
        print("已有路径、环境或版本异常，请先核对上面的失败项。未安装任何工具。")
        return 1
    if not install:
        print("仅预览。执行 ./run_fep.sh setup --his --install 会重新检查并补齐缺项。")
        return 0
    install_missing(root, missing)
    print("个人目录已就绪，后续启动自动识别。可执行 ./run_fep.sh doctor --his --strict 复核。")
    return 0


def tools(report):
    print("\n[Amber 与 MPI]")
    for key in ("FEP_AMBER_BIN", "FEP_AMBER_LIB", "FEP_AMBER_DAT"):
        path = Path(os.environ[key])
        if not path.is_dir() or not os.access(path, os.R_OK | os.X_OK):
            report.issue(f"{key} 目录不可读 {path}")
        else:
            print(f"  {key} = {path}")
    bindir = Path(os.environ["FEP_AMBER_BIN"])
    if bindir.is_dir():
        report.compare(
            "AMBER_ENTRIES",
            sum(not p.name.startswith(".") for p in bindir.iterdir()),
            title="bin 顶层入口数（含符号链接）",
        )
    if value := os.environ.get("AMBER_ENV"):
        if not Path(value).is_file() or not os.access(value, os.R_OK):
            report.issue(f"AMBER_ENV 不可读 {value}")
        else:
            print(f"  AMBER_ENV = {value}")
    required = ("TLEAP", "CPPTRAJ", "PMEMD_MIN", "PMEMD")
    for key in (*required, "FEP_MPIRUN", "EDGEMBAR", "edgembar-amber2dats.py"):
        value = os.environ.get(key, key)
        path = shutil.which(value)
        if path:
            print(f"  {key} = {path}")
        else:
            report.issue(f"未找到可执行程序 {key}={value}", optional=key not in required)
    if Path(os.environ["PMEMD_MIN"]).name in {"pmemd.cuda.MPI", "pmemd.cuda_DPFP.MPI"}:
        report.issue("最小化请使用单卡 PMEMD，不能使用 CUDA MPI 程序")
    mpi = os.environ["FEP_MPIRUN"]
    version = None
    if shutil.which(mpi):
        try:
            match = re.search(r"Open MPI\)\s+([\d.]+)", query(mpi, "--version"))
            version = match[1] if match else None
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            report.issue(f"无法核对 MPI 版本 {exc}", optional=True)
    report.compare("OPENMPI", version)
    jobs = positive_int("FEP_CPU_JOBS")
    groups = positive_int("FEP_HYBRID_JOBS")
    threads = positive_int("FEP_OMP_THREADS")
    print(f"  CPU 并发 {jobs}，混合拓扑分组并发 {groups}，每进程 {threads} 线程")
    if max(jobs, groups) * threads > len(os.sched_getaffinity(0)):
        report.issue("并发线程数超过本进程允许的逻辑 CPU 数，请调整并发", optional=True)


def workflow(report):
    """只调用各阶段自己的配置和依赖检查，绝不启动 tleap、CPPTRAJ 或 PMEMD。"""
    print("\n[项目参数与依赖]")
    from hybrid_topology.config import load as hybrid_config
    from hybrid_topology.config import runtime
    from leap_build.config import load_config
    from md_workflow.config import dynamics, endpoint, review, rounds
    from md_workflow.trajectory import reader
    from window_sampling.config import labels
    from window_sampling.config import load as window_config

    model = load_config()
    print(
        f"  第 3–4 步 pH {os.environ['FEP_HIS_PH']}，{model.protein_force_field}，"
        f"{model.solvation}，{model.salt_molarity:g} M {model.salt}"
    )
    for name in model.sources:
        path = Path(os.environ["FEP_AMBER_DAT"]) / "leap" / "cmd" / name
        if not path.is_file() or not os.access(path, os.R_OK):
            report.issue(f"力场文件不可读 {path}")
    minimum = " → ".join(f"{p['restraint_wt']:g} / {p['maxcyc']} 步" for p in rounds().values())
    print(
        f"  第 5–9 步 {minimum}，GMAX 复核阈值 {review()['gmax_review']:g}，"
        f"升温与 NPT 共 {dynamics()['npt3']['end_ps']:g} ps"
    )
    endpoint()
    hybrid = hybrid_config()
    print(
        f"  第 10 步 {hybrid['mode']}，取 npt3 末段 {hybrid['tail_ps']:g} ps，"
        f"异号离子接触 ≤ {hybrid['contact_angstrom']:g} Å，"
        f"排除占比 ≥ {hybrid['stable_fraction']:.0%} 或连续 ≥ {hybrid['stable_span_ps']:g} ps"
    )
    windows = window_config()
    print(
        f"  第 11 步 FEP / MBAR，等电荷 {len(labels(windows))} 窗，"
        f"变电荷 {len(labels(windows, 1))} 窗，{windows['windows']['replicas']} 个重复"
    )
    try:
        report.compare("PYMBAR", package_version("pymbar"), title="pymbar（Python 包）")
    except PackageNotFoundError:
        report.issue("未检测到 pymbar。用于后续分析，不影响第 11 步采样。", optional=True)
    for package, check in (
        ("NetCDF 读取", reader),
        ("混合拓扑", lambda: runtime(hybrid["single_point"])),
    ):
        try:
            value = check()
            print(f"  {package} {'可用' if callable(value) else value}")
        except (ImportError, OSError, RuntimeError, AttributeError, ValueError) as exc:
            report.issue(f"{package} {exc}")


def doctor(args):
    report = Report(args.strict)
    print(f"服务器配置 {os.environ['FEP_SERVER']}，文件 {args.config}")
    checks = (activation,) if args.his else (activation, hardware, gpu, tools, workflow)
    for check in checks:
        try:
            check(report)
        except (
            OSError,
            ImportError,
            ValueError,
            KeyError,
            RuntimeError,
            subprocess.SubprocessError,
        ) as exc:
            report.issue(f"{check.__name__} 检查失败，{exc}")
    his_tools(report, required=args.his)
    print(f"\n体检完成，{report.errors} 项失败，{report.warnings} 项提醒。未运行模拟。")
    if not args.his:
        print("Amber 26 的 GPU 内核与 FEP 参数仍需第 11 步 --validate 验证。")
    return int(bool(report.errors))


def main():
    parser = argparse.ArgumentParser(prog="./run_fep.sh", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list-frameworks", help="列出有设计清单的框架目录")
    init = commands.add_parser(
        "setup",
        allow_abbrev=False,
        help="生成换机配置，或用 --his 检查质子化工具",
        description="换机时指定安装根目录生成本机配置。当前服务器可直接用 --his，无需配置换机参数。",
    )
    init.add_argument(
        "--his", action="store_true", help="核对 Gemmi、PROPKA、Reduce 和字典，默认只列缺项"
    )
    action = init.add_mutually_exclusive_group()
    action.add_argument(
        "--install", action="store_true", help="仅配合 --his 使用，检查后只在个人目录补缺"
    )
    action.add_argument("--dry-run", action="store_true", help="只显示计划或配置，不写文件")
    host = init.add_argument_group("换机设置，与 --his 分开使用")
    host.add_argument("--amberhome", help="Amber 安装根目录")
    host.add_argument("--conda-prefix", help="含有 bin/python 的环境目录")
    host.add_argument("--conda-sh", help="若激活后自动加载 Amber，指定 Conda 的 etc/profile.d/conda.sh")
    host.add_argument("--user-tools", help="个人工具目录 FEP_USER_TOOLS，独立于 Amber 和 Conda")
    host.add_argument("--gpu-ids", help="auto 或逗号分隔的卡号、GPU UUID")
    host.add_argument("--cpu-jobs", type=int, help="CPU 作业并发上限，默认 4")
    check = commands.add_parser("doctor", help="核对当前机器、软件、力场文件与项目参数")
    check.add_argument(
        "--his", action="store_true", help="只核对激活环境、Gemmi、PROPKA 和 Reduce，不查询 GPU"
    )
    check.add_argument("--strict", action="store_true", help="与预期硬件或版本不符也返回非零值")
    check.add_argument("--config", required=True, help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        if args.command == "list-frameworks":
            for folder in framework_dirs(ROOT):
                print(folder.name)
            return 0
        if args.command == "setup":
            if args.his:
                if any(
                    value is not None
                    for value in (
                        args.amberhome,
                        args.conda_prefix,
                        args.conda_sh,
                        args.user_tools,
                        args.gpu_ids,
                        args.cpu_jobs,
                    )
                ):
                    init.error("--his 使用当前服务器配置。请先单独配置换机参数")
                return prepare_his(args.install)
            if args.install:
                init.error("--install 只用于 setup --his")
            setup(args)
            return 0
        return doctor(args)
    except (OSError, ValueError, ImportError, KeyError, subprocess.SubprocessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
