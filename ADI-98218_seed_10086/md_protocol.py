"""统一处理最小化、升温和三段 NPT 的模板、前置条件和结果验收。
每个子进程只看见分给自己的 GPU，分段核对重启文件、时间、日志和轨迹。
修改模拟时长时需同步检查 DYNAMICS 与对应输入模板。"""

import math
import os
import re
import subprocess

from amber_io import amber_float, check_restart, load_build
from fep_common import ROOT, STAGES, input_template, publish, require, verify
from residues import masks

STEPS = {5: ("min",), 7: ("heat",), 8: ("npt1", "npt2", "npt3")}
# Values are the end of each leg, including time accumulated before the restart.
DYNAMICS = {
    "heat": (200000, 0.001, 200.0),
    "npt1": (250000, 0.002, 700.0),
    "npt2": (250000, 0.002, 1200.0),
    "npt3": (500000, 0.002, 2200.0),
}
BAD_LOG = re.compile(r"(?i)\b(?:NaN|Infinity|Inf|FATAL|vlimit\s+exceeded|SHAKE cannot)\b|=\s*\*{3,}")


def render(path, case, rows=None):
    values = dict(SYSTEM=case.system, **masks(case, rows))
    template = input_template(path)
    return re.sub(r"@([A-Z0-9_]+)@", lambda match: values[match.group(1)], template)


def md_input(path, case, rows=None):
    text = render(path, case, rows)
    name = path.stem

    def setting(key):
        matches = re.findall(r"\b" + key + r"\s*=\s*([^,\s]+)", text)
        require(len(matches) == 1, f"Expected one {key} in {path}")
        return matches[0]

    require(setting("ntxo") == "1", f"Expected text restart in {path}")
    require(setting("ntr") == ("0" if name == "npt3" else "1"), f"Incorrect ntr in {path}")
    if name != "npt3":
        expected = masks(case, rows)["BACKBONE"]
        require(f"restraintmask = '{expected}'" in text, f"Wrong restraint mask in {path}")
    if name != "min":
        steps, dt, _ = DYNAMICS[name]
        require(
            int(setting("nstlim")) == steps and float(setting("dt")) == dt,
            f"{path} changed. Review DYNAMICS and the restart time checks.",
        )
        continuation = name.startswith("npt")
        require(
            int(setting("irest")) == int(continuation)
            and int(setting("ntx")) == (5 if continuation else 1),
            f"Wrong restart mode in {path}",
        )
    return text


def minimum_records(log):
    """Read first and final gradients, including early convergence before maxcyc."""
    text = log.read_text(errors="replace")
    require(not BAD_LOG.search(text), f"Invalid minimization log: {log}")
    pieces = re.split(r"(?m)^\s*FINAL\s+RESULTS\s*$", text)
    require(len(pieces) == 2, f"Missing or repeated FINAL RESULTS: {log}")
    header = re.compile(r"(?m)^\s*NSTEP\s+ENERGY\s+RMS\s+GMAX[^\n]*\n\s*([^\n]+)")
    result = []
    for section, index in zip(pieces, (0, -1)):
        rows = header.findall(section)
        require(rows, f"Missing minimization gradient row: {log}")
        fields = rows[index].split()
        require(
            len(fields) >= 6
            and fields[0].isdigit()
            and fields[5].isdigit()
            and all(math.isfinite(amber_float(x)) for x in fields[1:4]),
            f"Malformed minimization record: {log}",
        )
        result.append(fields[:6])
    require(0 < int(result[-1][0]) <= 10000, f"Invalid final minimization step: {log}")
    return result


def last_step(log, expected):
    text = log.read_text(errors="replace")
    require(not BAD_LOG.search(text), f"Numerical error or overflow in {log}")
    before_averages = text.split("A V E R A G E S")[0]
    steps = re.findall(r"(?m)^\s*NSTEP\s*=\s*(\d+)\b", before_averages)
    require(steps and int(steps[-1]) == expected, f"Expected final NSTEP={expected} in {log}")
    return int(steps[-1])


def completed(directory, name, top):
    log = directory / f"{name}.out"
    if name == "min":
        minimum_records(log)
        expected_time = None
        logged_step = None
    else:
        steps, _, expected_time = DYNAMICS[name]
        logged_step = last_step(log, steps)
        for ext in ("nc", "mdinfo"):
            require((directory / f"{name}.{ext}").stat().st_size, f"Empty {name}.{ext}")
    return (*check_restart(directory / f"{name}.rst7", top, expected_time), logged_step)


def execute(case, stage, name, exe, top, rows, build, coords, reference, previous, device):
    template = ROOT / STAGES[stage] / f"{name}.in"
    mdin = md_input(template, case, rows)
    topology = build.parent / "system.prmtop"
    inputs = [template, topology, build, coords, *previous]
    if reference:
        inputs.append(reference)
    outputs = [f"{name}.{ext}" for ext in ("in", "out", "rst7", "mdinfo")]
    if name != "min":
        outputs.append(f"{name}.nc")
    with publish(case, stage, name, inputs, outputs) as work:
        if work is None:
            return
        (work / f"{name}.in").write_text(mdin, encoding="ascii")
        # Short relative paths work with legacy Amber filename limits and spaces.
        links = {topology.name: topology, coords.name: coords}
        if reference:
            links[reference.name] = reference
        for basename, source in links.items():
            (work / basename).symlink_to(source)
        cmd = [
            exe,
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
        if name != "min":
            cmd.extend(["-x", f"{name}.nc"])
        with (work / f"{name}.engine.log").open("w") as stream:
            print(f"  RUN {case.name} {case.system} {name} {device} {exe}", flush=True)
            env = dict(os.environ, CUDA_VISIBLE_DEVICES=device)
            result = subprocess.run(cmd, cwd=work, env=env, stdout=stream, stderr=subprocess.STDOUT)
        require(result.returncode == 0, f"{exe} failed, inspect {work}")
        completed(work, name, top)
        for basename in links:
            (work / basename).unlink()


def run_stage(stage, case, args):
    exe = args.executable
    if args.dry_run:
        for name in STEPS[stage]:
            source = ROOT / STAGES[stage] / f"{name}.in"
            print(f"  {exe} / {name}\n{md_input(source, case).rstrip()}")
        return
    top, rows, build = load_build(case)
    start = build.parent / "system.inpcrd"
    minimum = case.directory(5) / "min.rst7"
    if stage == 5:
        check_restart(start, top)
        execute(case, 5, "min", exe, top, rows, build, start, start, [], args.device)
        return
    min_record = verify(case, 5, "min")
    completed(minimum.parent, "min", top)
    checked = verify(case, 6, "check")
    if stage == 7:
        execute(
            case, 7, "heat", exe, top, rows, build, minimum, minimum, [min_record, checked], args.device
        )
        return
    previous = verify(case, 7, "heat")
    completed(previous.parent, "heat", top)
    coords = previous.parent / "heat.rst7"
    for name in STEPS[8]:
        ref = minimum if name != "npt3" else None
        execute(case, 8, name, exe, top, rows, build, coords, ref, [previous], args.device)
        previous = verify(case, 8, name)
        coords = previous.parent / f"{name}.rst7"
