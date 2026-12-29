"""核实 Amber 每轮的日志、最大梯度原子和停止原因。数值错误阻止发布。
首末能量只在同一轮内比较。达到步数上限与达到 RMS 梯度目标分开记录。
"""

import json
import math
import re
from bisect import bisect_right

from amber_io import amber_float
from fep_common import digest, require

BAD_LOG = re.compile(
    r"(?i)\b(?:NaN|Infinity|Inf|FATAL|vlimit\s+exceeded|SHAKE cannot|CUDA error|GPU run failed)\b"
    r"|=\s*\*{3,}|^\s*Error:",
    re.M,
)
HEADER = re.compile(r"(?m)^\s*NSTEP\s+ENERGY\s+RMS\s+GMAX[^\n]*\n\s*([^\n]+)")
LINMIN = re.compile(r"\bLINMIN\s+FAILURE\b", re.IGNORECASE)
RESTARTED = re.compile(r"\bRESTARTED\s+DUE\s+TO\s+LINMIN\s+FAILURE\b", re.IGNORECASE)
REPEATED = re.compile(r"\bREPEATED\s+LINMIN\s+FAILURE\b", re.IGNORECASE)


def _extract(text, log, maxcyc, drms=None):
    """保留逐个打印步。末步常在 FINAL RESULTS 再打印一次，以最后记录为准。"""
    require(not BAD_LOG.search(text), f"数值异常或引擎错误 {log}")
    pieces = re.split(r"(?m)^\s*FINAL\s+RESULTS\s*$", text)
    require(len(pieces) == 2, f"Missing or repeated FINAL RESULTS: {log}")
    initial, final = (HEADER.findall(piece) for piece in pieces)
    require(len(final) == 1, f"Missing or repeated minimization gradient row: {log}")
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
        if int(fields[0]) == last_step:
            records.pop()
        last_step = int(fields[0])
        records.append(fields[:6])
    # 如果起点已收敛，首次梯度评估可能仅在 FINAL RESULTS 出现。
    require(
        initial or (last_step == 1 and drms is not None and amber_float(records[0][2]) <= drms),
        f"Missing initial minimization gradient row: {log}",
    )
    return records


def minimum_records(log, maxcyc=None):
    """单独查阅历史追加轮次时只使用已核实的原始步数上限。"""
    from .config import rounds

    record = log.with_suffix(".complete.json")
    if log.stem in {"min3", "min3_sd", "min4"} and record.is_file():
        saved = json.loads(record.read_text())
        require(
            saved["stage"] == 5
            and saved["label"] == log.stem
            and saved["outputs"].get(log.name) == digest(log),
            f"历史最小化日志与完成记录不一致 {log}",
        )
        params = saved["project_inputs"]["parameters"]
    else:
        settings = rounds()
        params = settings.get(log.stem, settings["min2"])
    if maxcyc is None:
        maxcyc = params["maxcyc"]
    records = _extract(log.read_text(errors="replace"), log, maxcyc, params["drms"])
    return [records[0], records[-1]]


def gradient_trace(log, params, top, rows):
    """逐点核对从 1 开始的原子号、原子名和拓扑，蛋白位点沿用 PDB 的链及残基号。"""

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
    points = [point(row) for row in _extract(text, log, params["maxcyc"], params["drms"])]
    engine = log.with_suffix(".engine.log")
    extra = engine.read_text(errors="replace") if engine.is_file() else ""
    require(not BAD_LOG.search(extra), f"引擎标准输出含异常 {engine}")
    streams = (text, extra)
    # 标准输出有时会复述主日志中的警告。按来源分别计数，避免重复累计。
    warnings = {
        "linmin_failure": any(LINMIN.search(s) for s in streams),
        "linmin_restarts": max(len(RESTARTED.findall(s)) for s in streams),
        "repeated_linmin_failure": any(REPEATED.search(s) for s in streams),
    }
    return points, warnings


def metrics(log, params, top, rows):
    points, warnings = gradient_trace(log, params, top, rows)
    return trace_metrics(points, warnings, params)


def trace_metrics(points, warnings, params):
    """生成逐轮指标，供第 5 步发布和第 6 步从日志交叉核验。"""
    first, final = points[0], points[-1]
    converged = final["rms_gradient"] <= params["drms"]
    reached_limit = final["step"] == params["maxcyc"]
    issues = []
    if not converged:
        if not reached_limit:
            issues.append("EARLY_STOP")
        elif params["round"] != "min1":
            issues.append("RMS_ABOVE_TARGET")
    if warnings["repeated_linmin_failure"]:
        issues.append("REPEATED_LINMIN_FAILURE")
    elif warnings["linmin_failure"]:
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


def read_metrics(case, label):
    """仅从已验证的当前轮次读取指标，避免汇总时再次扫描原始日志。"""
    return json.loads((case.directory(5) / f"{label}.metrics.json").read_text())


def abnormal_stop(data):
    """未收敛便中止或 Amber 报告重复线搜索失败时，不接受人工覆盖。"""
    return bool({"EARLY_STOP", "REPEATED_LINMIN_FAILURE"}.intersection(data["issues"]))


def review_issues(history, cfg):
    """仅按末轮梯度验收。drms 判断优化器收敛，各轮异常停止等独立触发复核。"""
    issues = [
        f"{data['round']}_{code}"
        for data in history
        for code in data["issues"]
        if code != "RMS_ABOVE_TARGET"
    ]
    final = history[-1]
    if final["final"]["rms_gradient"] > cfg["rms_review"]:
        issues.append(f"{final['round']}_RMS_ABOVE_LIMIT")
    if final["final"]["gmax"] > cfg["gmax_review"]:
        issues.append("GMAX")
    return issues


def last_step(log, expected):
    """只读取平均值段之前的真实积分步，避免统计段掩盖提前中止。"""
    text = log.read_text(errors="replace")
    require(not BAD_LOG.search(text), f"Numerical error or overflow in {log}")
    before = text.split("A V E R A G E S")[0]
    steps = re.findall(r"(?m)^\s*NSTEP\s*=\s*(\d+)\b", before)
    require(steps and int(steps[-1]) == expected, f"Expected final NSTEP={expected} in {log}")
    return int(steps[-1])
