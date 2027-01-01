"""将同一份 FEP 哈密顿量用于诊断、平衡和生产。生产只依赖跨状态能量矩阵。
每个重复、窗口、分段使用独立可复现的随机种子。绝不引用第 10 步的旧探针。"""

from dataclasses import dataclass
from hashlib import sha256

from hybrid_topology.plan import compact

from .config import check, labels

MASKS = ("timask1", "timask2", "scmask1", "scmask2")


@dataclass(frozen=True)
class Phase:
    name: str
    steps: int
    end_ps: float
    production: bool


def phases(cfg):
    d = cfg["dynamics"]
    clock = d["eq_steps"]
    yield Phase("eq", clock, clock * d["dt_ps"], False)
    for i, start in enumerate(range(0, d["production_steps"], d["segment_steps"]), 1):
        count = min(d["segment_steps"], d["production_steps"] - start)
        clock += count
        yield Phase(f"prod_{i:03}", count, clock * d["dt_ps"], True)


def seed(base, task, rep, label, phase):
    key = f"{base}|{task}|{rep}|{label}|{phase}".encode()
    return 1 + int.from_bytes(sha256(key).digest()[:8], "big") % 2147483646


def hamiltonian(job, label, wall):
    """icfe/timask 是 Amber 的炼金开关和区域。自由能估计使用 ifmbar 的能量。"""
    method = job.cfg["charged" if job.plan.delta else "neutral"]
    lines = [f"icfe=1, ifsc=1, clambda={label}, gti_lam_sch=0, gti_cut=1, gti_chg_keep=1,"]
    lines.extend(f"{k}={v!r}," for k, v in method.items())
    lines.extend(f"{k}='{job.masks[k]}'," for k in MASKS)
    lines.append(f"nmropt={int(wall)},")
    return lines


def render(title, lines, wall):
    text = [title, "&cntrl", *("  " + line for line in lines), "/"]
    if wall:
        text.extend(["&wt TYPE='END' /", "DISANG=ions.RST"])
    return "\n".join(text) + "\n"


def mbar_lines(job):
    """让端点验收和生产真正使用同一套跨状态能量输出设置。"""
    grid = labels(job.cfg, job.plan.delta)
    lines = [f"ifmbar=1, mbar_states={len(grid)},"]
    for i in range(0, len(grid), 8):
        lines.append(("mbar_lambda=" if i == 0 else "    ") + ", ".join(grid[i : i + 8]) + ",")
    return lines


def sample(job, rep, label, phase):
    d = job.cfg["dynamics"]
    wall = bool(job.plan.delta)
    ig = seed(job.cfg["windows"]["seed"], job.key, rep, label, phase.name)
    start = (
        "irest=1, ntx=5," if phase.production else f"irest=0, ntx=1, tempi={d['temperature_K']},"
    )
    lines = [
        "imin=0, " + start,
        f"dt={d['dt_ps']}, nstlim={phase.steps},",
        f"temp0={d['temperature_K']}, ntt=3, gamma_ln={d['gamma_ln']}, ig={ig},",
        f"ntb=2, ntp=1, barostat=2, pres0={d['pressure_bar']}, igb=0, cut={d['cutoff_angstrom']},",
        "ntc=2, ntf=1, tishake=1, iwrap=0, ioutfm=1, ntxo=1,",
        f"ntpr={d['ntpr']}, ntwx={d['ntwx']}, ntwr={d['ntwr']},",
        *hamiltonian(job, label, wall),
    ]
    lines.extend(mbar_lines(job) if phase.production else ["ifmbar=0,"])
    return render(f"RBFE {phase.name} rep {rep} lambda {label}", lines, wall)


def local_mask(job):
    """掩码只施加位置约束。水和局部蛋白侧链释放，其他原子受约束。"""
    residues = job.source["local_residues"]
    check(
        residues and residues == sorted(set(residues)) and min(residues) > 0, "弛豫局部残基列表无效"
    )
    region = compact(residues)[1:]
    mask = f"!(:WAT|(:{region}&!@N,H,H1,H2,H3,CA,HA,HA2,HA3,C,O,OXT))"
    check(len(mask) <= 256, "局部位置约束掩码过长，停止以防 Amber 截断")
    return mask


def _minimum(job, label, section, mask, title):
    r = job.cfg[section]
    wall = bool(job.ions)
    steps = r["maxcyc"]
    lines = [
        "imin=1, irest=0, ntx=1, ntmin=2, ntb=1, ntp=0, igb=0,",
        f"maxcyc={steps}, ncyc={steps}, drms={r['drms']}, dx0={r['dx0']},",
        f"cut={job.cfg['dynamics']['cutoff_angstrom']}, ntc=1, ntf=1,",
        f"ntr=1, restraint_wt={r['restraint_wt']},",
        f"restraintmask='{mask}',",
        f"ntpr={min(50, steps)}, ntwx=0, ntxo=1, iwrap=0, ifmbar=0,",
        *hamiltonian(job, label, wall),
    ]
    return render(title, lines, wall)


def relax(job):
    return _minimum(
        job,
        0.5,
        "relaxation",
        local_mask(job),
        "RBFE joint protein and water relaxation before validation",
    )


def minimize(job, label):
    """每个窗口单独从通过端点核验的坐标起步，不读相邻窗口。"""
    check(label in job.grid, "最小化 λ 不在已核验网格内")
    return _minimum(
        job,
        label,
        "window_minimization",
        "!:WAT&@N,CA,C,O,OXT",
        f"RBFE independent minimization lambda {label}",
    )


def probe(job, label, *, wall=False, physical=False, matrix=False):
    """一步极小时间步的无热浴、无 SHAKE 探针。tempi=0 让 Amber 从力初始化速度。"""
    lines = [
        "imin=0, irest=0, ntx=1, nstlim=1, dt=0.000001,",
        "ntb=1, ntp=0, ntt=0, tempi=0, nscm=0, ntc=1, ntf=1,",
        f"igb=0, cut={job.cfg['dynamics']['cutoff_angstrom']},",
        "ntpr=1, ntwf=1, ntwx=0, ioutfm=1, ntxo=1, iwrap=0,",
    ]
    if not physical:
        lines += hamiltonian(job, label, wall)
        lines.extend(mbar_lines(job) if matrix else ["gti_output=1, gti_cpu_output=0, ifmbar=0,"])
    return render(f"RBFE endpoint probe {label}", lines, wall)


def required_probes(job):
    names = {"base_0", "base_0.5", "base_1", "matrix_0.0000", "matrix_1.0000"}
    for k in (0, 1):
        names.update(
            f"lambda{k}_{part}" for part in ("projection", "reference", "water", "water_ref")
        )
    if job.ions:
        names.update(("flat_0", "flat_0.5", "flat_1"))
    for ion in job.ions:
        prefix = f"ion{ion['hybrid_atom']}"
        names.update(
            f"{prefix}_move{i}" for i, _ in enumerate(job.cfg["validation"]["move_distances_A"])
        )
        for k, image in ((0, 0), (0.5, 0), (1, 0), (1, 1)):
            names.update(f"{prefix}_wall{k}_image{image}_{state}" for state in ("off", "on"))
    return names
