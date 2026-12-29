"""第 5、7、8 步的 Amber 输入与执行。只在显式执行时读取拓扑和申请 GPU。
每一段有自己的输入、坐标、日志和完成记录。首次失败就停止该端点，保留排错现场。
"""

import json
import math
import os
import re
import subprocess

from amber_io import check_restart, load_build, masks
from fep_common import LABELS, ROOT, STAGES, input_template, publish, require, verify

from .config import MIN_RESTART, ROUNDS, dynamics, rounds
from .logs import BAD_LOG, abnormal_stop, last_step, metrics, read_metrics
from .trajectory import check_trajectory


def render(path, case, rows=None, *, atoms, markers):
    values = dict(SYSTEM=case.system, **masks(case, rows), **markers)
    values["BACKBONE"] = values["BACKBONE"].split("@")[0] + "@" + ",".join(atoms)
    template = input_template(path)
    tokens = re.findall(r"@([A-Z0-9_]+)@", template)
    require(set(tokens) <= values.keys(), f"模板含未知字段 {path}")
    return re.sub(r"@([A-Z0-9_]+)@", lambda match: str(values[match[1]]), template)


def md_input(path, case, rows, label, params):
    """参数与检查共用同一份配置，模板内不得静默写死另一套值。"""
    p = params
    values = dict(CUTOFF=p["cutoff_angstrom"], WEIGHT=p["restraint_wt"], NTPR=p["ntpr"], NTWR=p["ntwr"])
    required = dict(
        ntxo=1, ntpr=p["ntpr"], ntwr=p["ntwr"], cut=p["cutoff_angstrom"], ntr=int(p["restraint_wt"] > 0)
    )
    if p["restraint_wt"]:
        required["restraint_wt"] = p["restraint_wt"]
    if label in ROUNDS:
        values.update(
            ROUND=p["round"],
            NTMIN=p["ntmin"],
            MAXCYC=p["maxcyc"],
            NCYC=p["ncyc"],
            DRMS=p["drms"],
        )
        required.update(
            imin=1,
            irest=0,
            ntx=1,
            ntb=1,
            ntp=0,
            ntc=1,
            ntf=1,
            ntwx=0,
            ntmin=p["ntmin"],
            maxcyc=p["maxcyc"],
            ncyc=p["ncyc"],
            drms=p["drms"],
        )
    else:
        values.update(
            STEPS=p["nstlim"],
            DT=p["dt_ps"],
            NTWX=p["ntwx"],
            TARGET=p["temperature_K"],
            GAMMA=p["gamma_ln"],
        )
        required.update(
            imin=0,
            nstlim=p["nstlim"],
            dt=p["dt_ps"],
            ntwx=p["ntwx"],
            ntc=2,
            ntf=2,
            temp0=p["temperature_K"],
            gamma_ln=p["gamma_ln"],
            ioutfm=1,
        )
        if label == "heat":
            values.update(
                INITIAL=p["initial_temperature_K"], RAMP=p["ramp_steps"], HOLD=p["ramp_steps"] + 1
            )
            required.update(irest=0, ntx=1, ntb=1, ntp=0, tempi=p["initial_temperature_K"], nmropt=1)
        else:
            values.update(PRESSURE=p["pressure_bar"])
            required.update(irest=1, ntx=5, ntb=2, ntp=1, pres0=p["pressure_bar"])
    text = render(path, case, rows, atoms=p["restraint_atoms"], markers=values)
    if label in ROUNDS:
        require(
            not re.search(r"\bdx0\s*=", text, re.I),
            f"{label} 沿用 Amber 默认初始步长 {path}",
        )
    for key, value in required.items():
        fields = re.findall(r"\b" + key + r"\s*=\s*([^,\s]+)", text, flags=re.I)
        require(len(fields) == 1 and float(fields[0]) == value, f"模板 {path} 与配置中的 {key} 不一致")
    selected = re.findall(r"\brestraintmask\s*=\s*'([^']+)'", text, re.I)
    expected = masks(case)["BACKBONE"].split("@")[0] + "@" + ",".join(p["restraint_atoms"])
    require(selected == ([expected] if p["restraint_wt"] else []), f"Wrong restraint mask in {path}")
    return text


def completed(directory, name, top, params):
    """验收动态模拟的日志和重启。轨迹在首次发布时核验，复用时由收据保护。"""
    step = last_step(directory / f"{name}.out", params["nstlim"])
    return (*check_restart(directory / f"{name}.rst7", top, params["end_ps"]), step)


def template(stage, name):
    source = "minimize" if stage == 5 else name
    return ROOT / STAGES[stage] / f"{source}.in"


def execute(case, stage, name, args, top, rows, build, coords, reference, previous, *, initial_box=None):
    params = args.settings[name]
    source = template(stage, name)
    topology = build.parent / "system.prmtop"
    inputs = list(dict.fromkeys(p for p in [source, topology, build, coords, reference, previous] if p))
    outputs = [f"{name}.{ext}" for ext in ("in", "out", "rst7")]
    if stage == 5:
        # mdinfo 是定时快照。很快收敛时可能尚未刷新，已有快照仍由 publish 记录并核验。
        outputs.append(f"{name}.metrics.json")
    else:
        outputs.extend([f"{name}.mdinfo", f"{name}.nc"])
    with publish(case, stage, name, inputs, outputs, settings=params) as work:
        if work is None:
            return
        mdin = md_input(source, case, rows, name, params)
        (work / f"{name}.in").write_text(mdin, encoding="ascii")
        links = {p.name: p for p in (topology, coords, reference) if p}
        for basename, path in links.items():
            (work / basename).symlink_to(path)
        cmd = [
            args.executable,
            "-O",
            "-i",
            f"{name}.in",
            "-p",
            topology.name,
            "-c",
            coords.name,
            "-o",
            f"{name}.out",
            "-r",
            f"{name}.rst7",
            "-inf",
            f"{name}.mdinfo",
        ]
        if reference:
            cmd.extend(["-ref", reference.name])
        if stage != 5:
            cmd.extend(["-x", f"{name}.nc"])
        engine_log = work / f"{name}.engine.log"
        with engine_log.open("w") as stream:
            print(f"  RUN {case.name} {case.system} {name} {args.device} {args.executable}", flush=True)
            env = dict(os.environ, CUDA_VISIBLE_DEVICES=args.device)
            result = subprocess.run(cmd, cwd=work, env=env, stdout=stream, stderr=subprocess.STDOUT)
        require(
            result.returncode == 0 and not BAD_LOG.search(engine_log.read_text(errors="replace")),
            f"Amber 执行失败，请检查 {work}",
        )
        if stage == 5:
            data = metrics(work / f"{name}.out", params, top, rows)
            if not data["converged"]:
                require((work / f"{name}.mdinfo").stat().st_size > 0, f"缺少运行快照 {work}")
            state, _ = check_restart(work / f"{name}.rst7", top)
            require(
                all(
                    math.isclose(x, y, abs_tol=1e-4) for x, y in zip(state.box, initial_box, strict=True)
                ),
                f"最小化后周期盒意外变化 {work}",
            )
            data["start"] = coords.name
            data["reference"] = reference.name
            data["engine"] = args.executable
            (work / f"{name}.metrics.json").write_text(
                json.dumps(data, indent=2, allow_nan=False) + "\n"
            )
        else:
            completed(work, name, top, params)
            check_trajectory(work / f"{name}.nc", params, len(top.atom_names))
        for basename in links:
            (work / basename).unlink()


def prepare(stage, args):
    settings = rounds() if stage == 5 else dynamics()
    if stage == 5:
        require(tuple(settings) == LABELS[5], "第 5 步轮次不匹配，请同步更新框架入口和公共脚本")
    args.settings = {name: settings[name] for name in LABELS[stage]}


def run_stage(stage, case, args):
    """两轮约束均参考建模初态。升温和前两段 NPT 统一参考已复核的第二轮末态。"""
    if args.dry_run:
        coords = {5: "system.inpcrd", 7: MIN_RESTART, 8: "heat.rst7"}[stage]
        for name, params in args.settings.items():
            if stage == 5 and name in getattr(args, "verified_rounds", ()):
                coords = f"{name}.rst7"
                print(f"  SKIP verified {params['round']} ({coords})")
                continue
            ref = "system.inpcrd" if stage == 5 else MIN_RESTART if params["restraint_wt"] else ""
            detail = f" -ref {ref}" if ref else ""
            if stage != 5:
                detail += f" end={params['end_ps']:g} ps frames={params['frames']}"
            print(f"  {args.executable} / {name} -c {coords}{detail} -> {name}.rst7")
            print(md_input(template(stage, name), case, None, name, params).rstrip())
            coords = f"{name}.rst7"
        return
    top, rows, build = load_build(case)
    start = build.parent / "system.inpcrd"
    minimum = case.directory(5) / MIN_RESTART
    if stage == 5:
        state, cell = check_restart(start, top)
        require(args.settings["min1"]["cutoff_angstrom"] < cell.fast_radius, "截断半径超出周期盒范围")
        coords, previous = start, build
        for name in ROUNDS:
            execute(
                case, 5, name, args, top, rows, build, coords, start, previous, initial_box=state.box
            )
            previous = verify(case, 5, name)
            if name == "min1":
                require(
                    not abnormal_stop(read_metrics(case, name)),
                    "min1 异常中止，保留现场并停止第二轮",
                )
            coords = previous.parent / f"{name}.rst7"
        return {"status": "DONE"}
    if stage == 7:
        from .review import require_ready

        previous = verify(case, 6, "check")
        require_ready(case)
        coords = minimum
        _, cell = check_restart(coords, top)
    else:
        previous = verify(case, 7, "heat")
        coords = previous.parent / "heat.rst7"
        _, cell = check_restart(coords, top, dynamics()["heat"]["end_ps"])
    for name, params in args.settings.items():
        require(params["cutoff_angstrom"] < cell.fast_radius, "截断半径超出周期盒范围")
        ref = minimum if params["restraint_wt"] else None
        execute(case, stage, name, args, top, rows, build, coords, ref, previous)
        previous = verify(case, stage, name)
        coords = previous.parent / f"{name}.rst7"
        if stage == 8 and name != "npt3":
            _, cell = check_restart(coords, top, params["end_ps"])
    return {"status": "DONE"}
