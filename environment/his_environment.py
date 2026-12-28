"""第 3 步的环境检查与按需补装。各框架共用一套工具，不载入或改写任何分子结构。

doctor --his 和 setup --his 共用检查。只有 setup --his --install 会下载缺项。
所有新文件先在个人目录暂存，验收后才发布。已经存在的文件和共享 Amber 环境不做修改。
"""

import fcntl
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from importlib import import_module
from pathlib import Path
from urllib.request import urlopen

# Gemmi 0.7.x 和 PROPKA 3.5.x 可复用。新装固定版本，避免换机时解析结果漂移。
WHEELS = {"Gemmi": "gemmi==0.7.5", "PROPKA": "propka==3.5.1"}
REDUCE_COMMIT = "6749e64de95fd37bc552014c03a0ababba8a8ef3"
DICTIONARY = "reduce_wwPDB_het_dict.txt"
DICT_SHA256 = "0da5ec87a909bb0eb8df480c42ce74bef92e710ff939764f960a62b0d9b38ab9"
FOLDERS = {
    "Gemmi": "gemmi",
    "PROPKA": "propka",
    "REDUCE": "reduce-4.17",
    "REDUCE_HET_DICT": "reduce-dict-4.17",
}
VERSIONS = {
    "PROPKA": ("--version", r"\bpropka3?\s+(\d+\.\d+(?:\.\d+)?)\b", "3.5.1"),
    "REDUCE": ("-version", r"\breduce[.:\s]+(?:version\s+)?(\d+\.\d+)\b", "4.17"),
}


def probe_env(extra=None):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    if extra:
        env["PYTHONPATH"] = os.pathsep.join(filter(None, (str(extra), env.get("PYTHONPATH"))))
    return env


def program_version(key, path, extra=None):
    """经典 Reduce 将版本写入 stderr，正常的 -version 返回码也可以是 2。"""
    flag, pattern, _ = VERSIONS[key]
    result = subprocess.run(
        [path, flag], capture_output=True, text=True, timeout=15, check=False, env=probe_env(extra)
    )
    match = re.search(pattern, result.stdout + "\n" + result.stderr, re.IGNORECASE)
    if not match or result.returncode not in ((0, 2) if key == "REDUCE" else (0,)):
        raise ValueError(f"版本信息无效，退出码 {result.returncode}")
    return match[1]


def his_tools(report, *, required=False, planning=False):
    """可用就复用。已安装但损坏、版本不兼容、手动路径无效均须复核，不能当成缺失覆盖。"""
    print("\n[第 3 步 HIS]")
    print("  --check-review 只验表。--run 复核二硫键需要 Gemmi。PROPKA 和 Reduce 仅供 --suggest。")
    missing = []
    explicit = os.environ.get("FEP_HIS_OVERRIDES", "").split()

    def absent(key, reason):
        if planning and key not in explicit:
            print(f"  [缺少] {reason}")
            missing.append(key)
        else:
            report.issue(reason, optional=not required and key != "Gemmi")

    try:
        gemmi = import_module("gemmi")
        print(f"  Gemmi = {gemmi.__version__}，{gemmi.__file__}")
        if not gemmi.__version__.startswith("0.7."):
            report.issue("项目需要 Gemmi 0.7.x，保留当前安装，请核对 PYTHONPATH")
    except (ImportError, OSError, AttributeError) as exc:
        if isinstance(exc, ModuleNotFoundError) and exc.name == "gemmi":
            absent("Gemmi", "无法加载 Gemmi 0.7.x")
        else:
            report.issue(f"Gemmi 已存在但无法加载，{exc}")

    versions = {}
    for key, (_, _, reference) in VERSIONS.items():
        program = os.environ[key]
        if not (path := shutil.which(program)):
            if os.path.lexists(program):
                report.issue(f"{key} 入口不可执行或链接失效 {program}", optional=not required)
            else:
                absent(key, f"未找到 {key}={program}")
            continue
        try:
            versions[key] = found = program_version(key, path)
            print(f"  {key} = {path}，版本 {found}")
            if found != reference:
                supported = key == "REDUCE" or found.startswith("3.5.")
                report.issue(
                    f"{key} 与原始证据版本 {reference} 不同，重算前请复核",
                    optional=not required or (supported and not report.strict),
                )
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            report.issue(f"无法核对 {key}={path}，{exc}", optional=not required)

    value = os.environ.get("REDUCE_HET_DICT")
    if value and Path(value).is_file() and os.access(value, os.R_OK) and Path(value).stat().st_size:
        print(f"  REDUCE_HET_DICT = {value}")
    elif value and (os.path.lexists(value) or "REDUCE_HET_DICT" in explicit):
        report.issue(f"REDUCE_HET_DICT 不可读或文件为空 {value}", optional=not required)
    elif planning and "REDUCE" in missing:
        print("  将同时提供 Reduce 4.17 的配套字典。")
    elif planning and "REDUCE_HET_DICT" not in explicit and versions.get("REDUCE") == "4.17":
        absent("REDUCE_HET_DICT", "缺少 Reduce 4.17 配套字典")
    elif value:
        report.issue(f"REDUCE_HET_DICT 不可读 {value}", optional=not required)
    else:
        report.issue("未指定字典，将由 Reduce 自行查找，体检无法确认实际字典。", optional=True)
    return missing


def tools_root(value, amber, prefix):
    """检查实际目标，防止符号链接把文件写进 Amber、Conda 或项目的计算目录。"""
    if not value or not Path(value).is_absolute() or any(c in str(value) for c in ":\r\n"):
        raise ValueError("请在 environment/server.local.env 中设置 FEP_USER_TOOLS 为独立的个人绝对路径")
    target = Path(value).resolve()
    for protected in (amber, prefix, Path(__file__).resolve().parents[1]):
        path = Path(protected).resolve()
        if target.is_relative_to(path) or path.is_relative_to(target):
            raise ValueError(f"FEP_USER_TOOLS {target} 与受保护目录 {path} 重叠，请指定独立目录")
    return target


def install_command(args, cwd):
    """下载、编译均限于临时目录。禁用共享 pip 配置、缓存和 Python 字节码写入。"""
    env = {k: v for k, v in os.environ.items() if not k.startswith(("PIP_", "GIT_"))}
    env.update(
        PIP_CONFIG_FILE=os.devnull,
        PYTHONDONTWRITEBYTECODE="1",
        GIT_TERMINAL_PROMPT="0",
        TMPDIR=str(cwd),
    )
    subprocess.run(args, cwd=cwd, env=env, check=True, timeout=900)


def stage_package(key, target):
    """仅下载缺失项。Reduce 用原始记录的提交构建，只保留程序和配套字典。"""
    work = target.parent
    if key in WHEELS:
        install_command(
            [
                sys.executable,
                "-I",
                "-B",
                "-m",
                "pip",
                "--isolated",
                "--disable-pip-version-check",
                "install",
                "--no-input",
                "--no-cache-dir",
                "--no-deps",
                "--no-compile",
                "--only-binary=:all:",
                "--target",
                str(target),
                WHEELS[key],
            ],
            work,
        )
        return
    target.mkdir()
    if key == "REDUCE_HET_DICT":
        url = f"https://raw.githubusercontent.com/rlabduke/reduce/{REDUCE_COMMIT}/{DICTIONARY}"
        with urlopen(url, timeout=60) as response, (target / DICTIONARY).open("xb") as stream:
            shutil.copyfileobj(response, stream)
        return
    source = work / "source"
    source.mkdir()
    install_command(["git", "init", "--quiet"], source)
    install_command(
        [
            "git",
            "fetch",
            "--quiet",
            "--depth=1",
            "https://github.com/rlabduke/reduce.git",
            REDUCE_COMMIT,
        ],
        source,
    )
    install_command(["git", "checkout", "--quiet", "--detach", REDUCE_COMMIT], source)
    install_command(
        ["make", "-j", str(min(4, max(1, int(os.environ.get("FEP_CPU_JOBS", "1")))))], source
    )
    (target / "reduce_src").mkdir()
    shutil.copy2(source / "reduce_src/reduce", target / "reduce_src/reduce")
    shutil.copy2(source / DICTIONARY, target / DICTIONARY)


def verify_package(key, target):
    """加载暂存包，避免路径错误时把旧环境中的同名模块当作新工具。"""
    if key in WHEELS:
        result = subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                "import importlib,sys; m=importlib.import_module(sys.argv[1]); print(m.__file__); print(m.__version__)",
                key.lower(),
            ],
            env=probe_env(target),
            cwd=target.parent,
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        if result.returncode:
            raise ValueError(f"{key} 暂存包无法导入，{result.stderr.strip()}")
        path, version = result.stdout.strip().splitlines()
        if not Path(path).resolve().is_relative_to(target) or version != WHEELS[key].split("==")[1]:
            raise ValueError(f"{key} 暂存包路径或版本异常 {path} {version}")
    if key in VERSIONS:
        entry = target / ("bin/propka3" if key == "PROPKA" else "reduce_src/reduce")
        if program_version(key, entry, target if key == "PROPKA" else None) != VERSIONS[key][2]:
            raise ValueError(f"{key} 暂存程序版本不符")
    if (
        key in ("REDUCE", "REDUCE_HET_DICT")
        and hashlib.sha256((target / DICTIONARY).read_bytes()).hexdigest() != DICT_SHA256
    ):
        raise ValueError("Reduce 字典与原始版本校验值不符")


def require_build_tools(missing):
    """只在确有缺项时检查对应的安装工具，不尝试往共享环境引导安装 pip。"""
    if set(missing).intersection(WHEELS):
        result = subprocess.run(
            [sys.executable, "-I", "-B", "-m", "pip", "--version"],
            capture_output=True,
            check=False,
            timeout=30,
        )
        if result.returncode:
            raise ValueError("当前 Python 无法使用 pip，未修改环境。可直接指定已备好的 FEP_USER_TOOLS")
    if "REDUCE" in missing:
        needed = [name for name in ("git", "make", "g++", "ar") if not shutil.which(name)]
        if needed:
            raise ValueError("构建 Reduce 缺少程序 " + ", ".join(needed))


def install_missing(root, missing):
    """锁住个人工具目录。全部新工具通过检查后逐项原子发布，不覆盖已有文件。"""
    if not missing:
        return
    require_build_tools(missing)
    root.mkdir(parents=True, mode=0o700, exist_ok=True)
    descriptor = os.open(root, os.O_DIRECTORY | os.O_RDONLY | os.O_NOFOLLOW)
    try:
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError("有其他进程正在准备此目录，完成后请重新检查") from exc
        for key in missing:
            if os.path.lexists(root / FOLDERS[key]):
                raise ValueError(f"{root / FOLDERS[key]} 已存在，未覆盖。请先检查现有文件")
        with tempfile.TemporaryDirectory(prefix=".his-", dir=root) as tmp:
            for key in missing:
                target = Path(tmp) / FOLDERS[key]
                print(f"  正在准备 {key}", flush=True)
                stage_package(key, target)
                verify_package(key, target)
            for key in missing:
                dest = root / FOLDERS[key]
                if os.path.lexists(dest):
                    raise ValueError(f"{dest} 刚刚被创建，未覆盖")
                (Path(tmp) / FOLDERS[key]).rename(dest)
                print(f"  已验证并补装 {dest}")
    finally:
        os.close(descriptor)
