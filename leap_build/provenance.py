"""提取三次 tleap 日志的警告、程序版本线索和实际加载文件，不执行额外的版本查询。

参考路径从 LEaP 的 Source / Loading 行读取。未能核对来源时明确提示，
不会根据服务器目录名推断 Amber 版本，也不假设 addIonsRand 有可固定的种子。
"""

import json
import os
import re
import sys
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

from .quality import warning

LOAD = re.compile(r"^\s*(?:-+\s*Source|Loading library|Loading parameters):\s*(.+?)\s*$", re.I)
WARN = re.compile(r"(?:^|:\s*)\s*(?:\*+)?warning(?:\*+)?\s*[!:]\s*(.*)$", re.I)
TOTAL = re.compile(r"\bWarnings\s*=\s*(\d+)", re.I)
FATAL = re.compile(
    r"(?im)^\s*(?:[^\n]+?:\s*)?(?:fatal(?:\s+error)?\s*[:!]|"
    r"could not open (?:file|data)|could not find .*parameter|unknown residue:|"
    r"could not find (?:bond|angle|torsion) parameter|atom .+ does not have a type)"
)


def _category(message):
    lowered = message.lower()
    if "oxt" in lowered and "missing" in lowered:
        return "C_TERMINAL_OXT", "INFO"
    if any(x in lowered for x in ("close contact", "too close", "close nonbonded", "short bond")):
        return "CLOSE_CONTACT", "REVIEW"
    if "charge" in lowered:
        return "CHARGE", "REVIEW"
    if "parameter" in lowered or "atom type" in lowered:
        return "PARAMETER", "REVIEW"
    if "atom" in lowered or "residue" in lowered:
        return "ATOM_OR_RESIDUE", "REVIEW"
    return "LEAP_WARNING", "REVIEW"


def parse_log(text, source):
    """保留原始行号。遇到未解析的警告或缺少正常退出摘要时提示复核原日志。"""
    if FATAL.search(text) or any(int(x) for x in re.findall(r"\bErrors\s*=\s*(\d+)", text, re.I)):
        raise RuntimeError(f"LEaP 报告错误，详见 {source}")
    lines = text.splitlines()
    notices = []
    recorded = 0
    consumed = set()
    for i, line in enumerate(lines):
        if i in consumed:
            continue
        marker = WARN.search(line)
        if marker:
            recorded += 1
            message = marker[1].strip()
            k = i + 1
            if not message:
                for j in range(i + 1, min(i + 5, len(lines))):
                    if WARN.search(lines[j]) or TOTAL.search(lines[j]):
                        break
                    if lines[j].strip():
                        message = lines[j].strip()
                        consumed.add(j)
                        k = j + 1
                        break
            message = message or line.strip()
            # 接触警告下一行包含内部残基号和原子名，保留定位信息供二次检查。
            if k < len(lines) and re.match(r"\s*-{2,}\s*\.R<", lines[k]):
                message += " " + lines[k].lstrip(" -")
                consumed.add(k)
        elif re.search(
            r"added missing heavy atom|created a new atom|close nonbonded|close contact", line, re.I
        ):
            message = line.strip()
        else:
            continue
        code, severity = _category(message)
        notices.append(warning(code, message, source, i + 1, severity))
    counts = TOTAL.findall(text)
    if not counts:
        notices.append(warning("NO_LEAP_TOTAL", "日志缺少 LEaP 警告统计", source))
    elif int(counts[-1]) > recorded:
        notices.append(
            warning("UNPARSED_WARNING", f"日志报告 {counts[-1]} 条，已定位 {recorded} 条", source)
        )
    return notices, int(counts[-1]) if counts else recorded


def identity(executable, digest):
    """区分命令入口和 Amber 实际计算二进制，记录可获得的包版本。"""
    entry = Path(executable).resolve()
    prefix = entry.parent.parent
    files = {str(entry): digest(entry)}
    binary = entry.with_name("teLeap")
    if binary.is_file():
        files[str(binary)] = digest(binary)
    packages = sorted(p.stem for p in (prefix / "conda-meta").glob("ambertools-*.json"))
    return dict(
        files=files,
        amberhome=os.environ.get("AMBERHOME", ""),
        declared_version=os.environ.get("FEP_AMBER_TAG", ""),
        conda_packages=packages,
    )


class Trace:
    """每个端点保留独立的日志与来源，各端点共享调用方的文件摘要缓存。"""

    def __init__(self, executable, cfg, digest):
        self.cfg = cfg
        self.digest = digest
        self.executable = executable
        self.engine = identity(executable, digest)
        self.notices = []
        self.loaded = {}
        self.source_order = None
        self.counts = {}
        self.banners = set()

    def collect(self, text, source, directory):
        issues, count = parse_log(text, source)
        self.notices.extend(issues)
        self.counts[source] = count
        seen, order = {}, []
        for line in text.splitlines():
            if re.search(r"Welcome to LEaP|(?:LEaP|AmberTools)\s+version\b", line, re.I):
                self.banners.add(line.strip())
            match = LOAD.match(line)
            if not match:
                continue
            path = Path(match[1].strip("\"'"))
            path = path if path.is_absolute() else directory / path
            if not path.is_file():
                self.notices.append(warning("UNRESOLVED_SOURCE", match[1], source))
                continue
            file = path.resolve()
            seen[str(file)] = self.digest(file)
            order.append(str(file))
        names = {Path(p).name for p in seen}
        water = self.cfg.water_model.lower()
        expected = {*self.cfg.sources, "frcmod." + self.cfg.protein_force_field, "frcmod." + water}
        missing = expected - names
        if not any(n.startswith("frcmod.ions") and n.endswith("_" + water) for n in names):
            missing.add("frcmod.ions*_" + water)
        if missing:
            self.notices.append(
                warning(
                    "INCOMPLETE_SOURCE_TRACE",
                    f"未完整识别力场参数，缺少 {', '.join(sorted(missing))}",
                    source,
                )
            )
        if self.loaded and (seen != next(iter(self.loaded.values())) or order != self.source_order):
            raise ValueError("三次调用加载的力场文件、内容或顺序不一致")
        self.source_order = order
        self.loaded[source] = seen

    def save(self, work, ph):
        if identity(self.executable, self.digest) != self.engine:
            raise ValueError("建模期间 tleap 或环境版本发生变化")
        for name, sha in next(iter(self.loaded.values())).items():
            if self.digest(Path(name)) != sha:
                raise ValueError(f"建模期间力场文件发生变化：{name}")
        # 路径随服务器变化。按实际二进制与按顺序加载的参数内容识别批次差异。
        hashes = next(iter(self.loaded.values()))
        manifest = ([*self.engine["files"].values()], [hashes[p] for p in self.source_order])
        signature = sha256(json.dumps(manifest).encode("ascii")).hexdigest()
        record = dict(
            amber_inputs_sha256=signature,
            parameters=asdict(self.cfg),
            his_ph=ph,
            python=sys.version.split()[0],
            tleap=self.engine,
            banners=sorted(self.banners),
            loaded_files_sha256=self.loaded,
            load_order=self.source_order,
            warning_counts=self.counts,
            ion_placement=dict(
                method=self.cfg.placement,
                seed=None,
                reproducibility="Reuse system.prmtop and system.inpcrd. No external seed assumed.",
                coordinates="initial_ions.csv",
            ),
        )
        (work / "build_provenance.json").write_text(
            json.dumps(record, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        return signature
