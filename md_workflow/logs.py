"""核实 Amber 每轮的日志、最大梯度原子和停止原因。数值错误阻止发布。
首末能量只在同一轮内比较。达到步数上限与达到 RMS 梯度目标分开记录。
"""

import math
import re
from bisect import bisect_right

from amber_io import amber_float
from fep_common import require

BAD_LOG = re.compile(
    r"(?i)\b(?:NaN|Infinity|Inf|FATAL|vlimit\s+exceeded|SHAKE cannot|CUDA error|GPU run failed)\b"
    r"|=\s*\*{3,}|^\s*Error:",
    re.M,
)
HEADER = re.compile(r"(?m)^\s*NSTEP\s+ENERGY\s+RMS\s+GMAX[^\n]*\n\s*([^\n]+)")


def _extract(text, log, maxcyc):
    require(not BAD_LOG.search(text), f"数值异常或引擎错误 {log}")
    pieces = re.split(r"(?m)^\s*FINAL\s+RESULTS\s*$", text)
    require(len(pieces) == 2, f"Missing or repeated FINAL RESULTS: {log}")
    initial, final = (HEADER.findall(piece) for piece in pieces)
    require(initial and len(final) == 1, f"Missing or repeated minimization gradient row: {log}")
    records = []
    last_step = 0
    for line in initial + final:
        fields = line.split()
        require(
            len(fields) >= 6
            and fields[0].isdigit()
            and 0 < int(fields[0]) <= maxcyc
            and int(fields[0]) >= last_step
            and fields[5].isdigit()
            and int(fields[5]) > 0
            and all(math.isfinite(amber_float(x)) for x in fields[1:4])
            and min(amber_float(x) for x in fields[2:4]) >= 0,
            f"无效的最小化步数、能量、梯度或原子编号 {log}: {line}",
        )
        last_step = int(fields[0])
        records.append(fields[:6])
    return [records[0], records[-1]]


def minimum_records(log, maxcyc=None):
    if maxcyc is None:
        from .config import rounds

        maxcyc = rounds()[log.stem if log.stem == "min1" else "min"]["maxcyc"]
    return _extract(log.read_text(errors="replace"), log, maxcyc)


def metrics(log, params, top, rows):
    """原子号从 1 开始，同时保留原始链、残基号和溶剂的 Amber 编号。"""

    def point(fields):
        step, energy, rms, gmax, name, number = fields
        atom = int(number) - 1
        require(
            atom < len(top.atom_names) and top.atom_names[atom] == name,
            f"GMAX 原子 {number} {name} 与拓扑不符 {log}",
        )
        residue = bisect_right(top.residue_starts, atom) - 1
        site = f"{top.residue_names[residue]}:{residue + 1}"
        if residue < len(rows):
            site = f"{rows[residue]['pdb_chain']}{rows[residue]['pdb_resseq']}"
        return dict(
            step=int(step),
            energy_kcal_mol=amber_float(energy),
            rms_gradient=amber_float(rms),
            gmax=amber_float(gmax),
            gmax_atom=name,
            gmax_atom_index=int(number),
            gmax_site=f"{site}.{name}",
        )

    text = log.read_text(errors="replace")
    first, final = [point(row) for row in _extract(text, log, params["maxcyc"])]
    converged = final["rms_gradient"] <= params["drms"]
    reached_limit = final["step"] == params["maxcyc"]
    issues = []
    if not converged:
        if not reached_limit:
            issues.append("EARLY_STOP")
        elif params["round"] == "min2":
            issues.append("RMS_ABOVE_TARGET")
    if re.search(r"\bLINMIN\s+FAILURE\b", text, re.I):
        issues.append("LINMIN_FAILURE")
    if final["energy_kcal_mol"] > first["energy_kcal_mol"]:
        issues.append("ENERGY_INCREASE")
    return dict(
        round=params["round"],
        first=first,
        final=final,
        reached_limit=reached_limit,
        converged=converged,
        drms=params["drms"],
        maxcyc=params["maxcyc"],
        restraint_wt=params["restraint_wt"],
        issues=issues,
    )


def last_step(log, expected):
    """只读取平均值段之前的真实积分步，避免统计段掩盖提前中止。"""
    text = log.read_text(errors="replace")
    require(not BAD_LOG.search(text), f"Numerical error or overflow in {log}")
    before = text.split("A V E R A G E S")[0]
    steps = re.findall(r"(?m)^\s*NSTEP\s*=\s*(\d+)\b", before)
    require(steps and int(steps[-1]) == expected, f"Expected final NSTEP={expected} in {log}")
    return int(steps[-1])
