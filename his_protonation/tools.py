"""在每份输入各自的目录内调用 PROPKA 和 Reduce，按内容缓存并保留原始证据。

外部程序只在生成建议时使用。所有命令通过参数列表运行，禁止从标准输出猜测 pKa。
"""

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from . import chemistry


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode(data):
    return (json.dumps(data, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode()


def stamp(path):
    st = path.stat()
    return st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_ino, st.st_dev


def fingerprint(path):
    return _fingerprint(path, stamp(path))


@lru_cache(maxsize=4096)
def _fingerprint(path, metadata):
    """同一轮反复核对证据时，每个未变文件只扫描一次。"""
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    if stamp(path) != metadata:
        raise ValueError(f"核验时文件发生变动：{path}")
    return result.hexdigest()


@dataclass(frozen=True)
class Tools:
    propka: str = "propka3"
    reduce: str = "reduce"
    dictionary: str = ""
    tag: str = ""
    timeout: int = 600

    def resolve(self):
        paths = {}
        for name in ("propka", "reduce"):
            path = shutil.which(getattr(self, name))
            if not path:
                raise ValueError(f"没有找到 {name} 可执行文件：{getattr(self, name)}")
            paths[name] = Path(path).absolute()
        wrapped = paths["reduce"].parent / "wrapped_progs" / "reduce"
        if wrapped.is_file():
            paths["reduce_wrapped"] = wrapped
        if self.dictionary:
            paths["dictionary"] = Path(self.dictionary).absolute()
        if self.timeout <= 0:
            raise ValueError("外部程序超时必须为正数")
        return dict(
            files={k: dict(path=str(p), sha256=fingerprint(p)) for k, p in paths.items()},
            tag=self.tag,
            timeout=self.timeout,
        )


def invoke(argv, work, output, log, timeout):
    try:
        with (work / output).open("xb") as stdout, (work / log).open("xb") as stderr:
            process = subprocess.run(
                argv,
                cwd=work,
                stdout=stdout,
                stderr=stderr,
                stdin=subprocess.DEVNULL,
                timeout=timeout,
                check=False,
            )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"{argv[0]} 超时，见 {work / log}") from exc
    if process.returncode:
        raise RuntimeError(f"{argv[0]} 退出码 {process.returncode}，见 {work / log} 和 {work / output}")


def evaluate(cache, identity, data, ph, tools, paired_chains):
    """对一个 PDB 做独立评估。已核验的同一输入可复用，不依赖其他体系的结果。"""
    original = chemistry.parse_pdb(data.decode("ascii"))
    absent = set(paired_chains) - {ch for ch, _ in original}
    if absent:
        raise ValueError(f"{identity} 共用链与 PDB 不对应：{sorted(absent)}")
    if not chemistry.histidines(original):
        return "", []
    config = tools()
    # 缓存键包括调用和分析代码、程序、字典、输入及 pH。升级外部库后可另设 tag。
    meta = dict(
        input_sha256=digest(data),
        identity=identity,
        ph=ph,
        tools=config,
        parser=fingerprint(Path(chemistry.__file__)),
        runner=fingerprint(Path(__file__)),
    )
    key = digest(encode(meta))
    dest = cache / key
    if dest.exists():
        record = json.loads((dest / "complete.json").read_text())
        if record.get("metadata") != meta or not record.get("outputs"):
            raise ValueError(f"缓存记录不完整：{dest}")
        for name in ("input.pdb", "input.pka", "reduce.pdb", "analysis.json"):
            if fingerprint(dest / name) != record["outputs"].get(name):
                raise ValueError(f"缓存证据已变动：{dest / name}")
        return key, json.loads((dest / "analysis.json").read_text())
    cache.mkdir(exist_ok=True, parents=True)
    work = Path(tempfile.mkdtemp(dir=cache, prefix=".pending-"))
    try:
        (work / "input.pdb").write_bytes(data)
        paths = {k: item["path"] for k, item in config["files"].items()}
        propka = [paths["propka"], "--pH", str(ph), "input.pdb"]
        reduce = [paths["reduce"], "-BUILD"]
        if "dictionary" in paths:
            reduce.extend(["-DB", paths["dictionary"]])
        reduce.append("input.pdb")
        invoke(propka, work, "propka.log", "propka.err", config["timeout"])
        invoke(reduce, work, "reduce.pdb", "reduce.err", config["timeout"])
        rows = chemistry.analyze(
            original, (work / "input.pka").read_text(), (work / "reduce.pdb").read_text(), ph
        )
        (work / "analysis.json").write_bytes(encode(rows))
        hashes = {p.name: fingerprint(p) for p in work.iterdir() if p.is_file()}
        if hashes["input.pdb"] != meta["input_sha256"]:
            raise ValueError("外部程序改写了输入")
        (work / "complete.json").write_bytes(
            encode(dict(metadata=meta, commands=[propka, reduce], outputs=hashes))
        )
        os.rename(work, dest)
        return key, rows
    except (OSError, ValueError, RuntimeError) as exc:
        raise RuntimeError(f"{identity} 分析未完成，保留 {work}。{exc}") from exc
