"""按 Amber 的能量块逐行检查 FEP 输出，避免把重复的区域、平均值或导数当作独立样本。
不积分 dV/dλ。只有完整的多状态能量才可作为生产段供后续 MBAR 和 BAR 分析。"""

import math
import re

from amber_io import Cell, read_restart

from md_workflow.trajectory import NETCDF_LOCK, check_trajectory, reader

from .config import check
from .restraints import monitor

STEP = re.compile(r"^\s*NSTEP\s*=\s*(\d+)", re.IGNORECASE)
ENERGY = re.compile(r"\bEPtot\s*=\s*(\S+)", re.IGNORECASE)
STATE = re.compile(r"^\s*Energy at\s+(\S+)\s*=\s*(\S+)", re.IGNORECASE)
INTERVAL = re.compile(r"\bbar_intervall?\s*=\s*(\d+)", re.IGNORECASE)
CLAMBDA = re.compile(r"\bclambda\s*=\s*([^,\s]+)", re.IGNORECASE)
STATE_COUNT = re.compile(r"\bmbar_states\s*=\s*(\d+)", re.IGNORECASE)
ERROR = re.compile(
    r"=\s*(?:\*{3,}|[-+]?(?:NaN|Inf(?:inity)?)\b)|vlimit exceeded|SHAKE cannot be accomplished|ERROR:|abnormal termination",
    re.IGNORECASE,
)


def number(token):
    value = float(token.upper().replace("D", "E"))
    check(math.isfinite(value), f"Amber 日志有非有限数值 {token}")
    return value


class Matrix:
    def __init__(self, grid, label):
        self.grid = grid
        self.label = label
        self.block = None
        self.last_block = None
        self.count = 0
        self.interval = 0
        self.has_contrast = False
        self.stats = {s: [0.0, 0.0] for i, s in enumerate(grid) if abs(i - grid.index(label)) == 1}

    def finish(self):
        if self.block is None:
            return
        check(list(self.block) == self.grid, "MBAR 能量块有缺失、额外或乱序的 λ")
        self.count += 1
        # 允许个别构象或个别相邻状态相同。整段所有状态都相同才判为无效。
        if not self.has_contrast:
            self.has_contrast = any(value != self.block[self.label] for value in self.block.values())
        for key, values in self.stats.items():
            diff = self.block[key] - self.block[self.label]
            delta = diff - values[0]
            values[0] += delta / self.count
            values[1] += delta * (diff - values[0])
        self.last_block, self.block = self.block, None

    def at_step(self, step, previous, ntpr):
        """PMEMD 先打印跨状态势能，再打印同一步的一个或多个区域。
        每个 NSTEP 核对截至当前应有的累计块数，避免重复和漏记在段末相互抵消。
        """
        self.finish()
        stride = self.interval or ntpr
        next_print = (max(previous, 0) // ntpr + 1) * ntpr
        check(
            step <= next_print,
            f"MBAR 缺少 NSTEP {next_print} 记录，上一步 {previous}，当前步 {step}",
        )
        check(
            self.count == step // stride,
            f"NSTEP {step} 应累计 {step // stride} 个 MBAR 能量块，实际 {self.count} 个",
        )

    def line(self, line):
        if not self.count:
            if match := CLAMBDA.search(line):
                check(number(match[1]) == float(self.label), "Amber 回显的采样 λ 不符")
            if match := STATE_COUNT.search(line):
                check(int(match[1]) == len(self.grid), "Amber 回显的能量状态数不符")
        match = INTERVAL.search(line)
        if match and int(match[1]):
            check(self.interval in (0, int(match[1])), "MBAR 输出间隔发生变化")
            self.interval = int(match[1])
        if line.lstrip().lower().startswith("mbar energy analysis"):
            self.finish()
            self.block = {}
        elif match := STATE.match(line):
            x = number(match[1])
            key = f"{x:.4f}"
            check(
                self.block is not None and float(key) == x and key not in self.block,
                f"MBAR 状态无效或重复 {x}",
            )
            self.block[key] = number(match[2])
        elif line.lstrip().lower().startswith("energy at"):
            raise ValueError(f"无法解析跨状态能量 {line.strip()}")
        elif self.block is not None and line.strip().startswith("---"):
            self.finish()

    def result(self, steps, ntpr):
        self.finish()
        stride = self.interval or ntpr
        check(
            self.count > 0 and self.count == steps // stride,
            f"MBAR 块数 {self.count} 与 {steps} 步、间隔 {stride} 不符",
        )
        check(self.has_contrast, "整段所有采样构象的 λ 状态势能均相同，无法验收 MBAR 数据")
        return {
            "mbar_blocks": self.count,
            "energy_stride": stride,
            "stride_source": "mdout" if self.interval else "ntpr_fallback",
            "neighbor_delta_kcal_mol": {
                s: {"mean": v[0], "sd": math.sqrt(max(v[1], 0) / self.count)}
                for s, v in self.stats.items()
            },
        }


def log_values(path, steps, ntpr, grid=(), label=None, *, single_frame=False):
    matrix = Matrix(grid, label)
    current = last = -1
    values = []
    finished = averages = False
    with path.open(encoding="ascii", errors="replace") as stream:
        for line in stream:
            if re.match(r"^\s*(?:\d+\.\s+)?TIMINGS\b", line, re.IGNORECASE):
                finished = True
                break
            marker = "".join(line.upper().split())
            if "AVERAGESOVER" in marker or "RMSFLUCTUATIONS" in marker:
                averages = True
            if averages:
                # ntave 还会在生产中途插入均值和 RMS 表。只跳过当前统计记录。
                if line.lstrip().lower().startswith("mbar energy analysis"):
                    averages = False
                else:
                    if line.lstrip().startswith("---"):
                        averages = False
                    continue
            check(not ERROR.search(line), f"Amber 异常 {path.name} {line.strip()[:120]}")
            if match := STEP.match(line):
                current = int(match[1])
                check(last <= current <= steps, "NSTEP 回退或超出计划")
                if grid:
                    matrix.at_step(current, last, ntpr)
                if current != last:
                    values = []
                last = current
            if current >= 0 and (match := ENERGY.search(line)):
                values.append(number(match[1]))
            if grid:
                matrix.line(line)
    check(finished and last == steps and values, f"{path} 未正常结束或缺少末步势能")
    metrics = matrix.result(steps, ntpr) if grid else {"mbar_blocks": 0}
    if single_frame:
        check(matrix.count == 1, "FEP 端点验证应恰好输出一组跨状态势能")
        metrics["matrix_energies"] = [matrix.last_block[s] for s in grid]
    return {"epot": values, "steps": last, **metrics}


def probe_values(folder, natom, forces, grid=(), label=None):
    import numpy as np

    data = log_values(folder / "mdout", 1, 1, grid, label, single_frame=bool(grid))
    with reader()(forces) as nc:
        check("forces" in nc.variables, "未发现 Amber forces 变量，请检查本机 ntwf/-frc 支持")
        raw = np.ma.asarray(nc.variables["forces"][:], dtype=float).copy()
        check(
            raw.shape == (1, natom, 3) and not np.ma.is_masked(raw) and np.isfinite(raw).all(),
            "探针力输出的形状、数值或帧数不符",
        )
    return np.array(data["epot"]), np.asarray(raw[0]), data.get("matrix_energies")


def matrix_error(job, probes):
    """以 λ=0 为共同零点核对同一构象的两份 U_k，允许输出采用不同能量零点。"""
    vectors = []
    for label in (job.grid[0], job.grid[-1]):
        record = probes[f"matrix_{label}"]
        values = record["mbar_kcal_mol"]
        check(
            record["lambda"] == label
            and record["wall"] == bool(job.ions)
            and not record["physical"]
            and len(values) == len(job.grid)
            and all(map(math.isfinite, values))
            and max(values) > min(values),
            f"λ={label} FEP 探针缺列、约束不符或各状态势能完全相同",
        )
        vectors.append([v - values[0] for v in values])
    error = max(abs(x - y) for x, y in zip(*vectors, strict=True))
    check(
        error <= job.cfg["validation"]["energy_tolerance_kcal_mol"],
        f"同一构象在两个采样端点给出的跨状态能量差不一致，最大误差 {error:g} kcal/mol",
    )
    return error


def check_phase(job, folder, label, phase):
    d = job.cfg["dynamics"]
    summary = log_values(
        folder / "mdout", phase.steps, d["ntpr"], job.grid if phase.production else (), label
    )
    with NETCDF_LOCK:
        restart = read_restart(folder / "restart.rst7")
    check(
        restart.velocities
        and restart.natom == job.natom
        and restart.time is not None
        and abs(restart.time - phase.end_ps) < 0.01,
        f"{phase.name} 的原子数、速度或累计时间不符",
    )
    check(Cell(restart.box).fast_radius > d["cutoff_angstrom"], "重启晶胞过小")
    nc = folder / "trajectory.nc"
    params = {
        "nstlim": phase.steps,
        "dt_ps": d["dt_ps"],
        "ntwx": d["ntwx"],
        "end_ps": phase.end_ps,
        "frames": phase.steps // d["ntwx"],
    }
    summary["frames"] = check_trajectory(nc, params, job.natom)
    summary["ions"] = monitor(job, nc)
    summary["review"] = "ION_CONTACT" if any(r["contacts"] for r in summary["ions"]) else ""
    return summary
