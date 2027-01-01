"""共同弛豫和逐窗最小化共用的 Amber 日志与重启验收。达到步数上限不等同于收敛。"""

from amber_io import Cell, amber_float, read_restart

from md_workflow.logs import BAD_LOG, LINMIN, _extract

from .config import check


def check_log(folder, params, natom):
    log = folder / "mdout"
    text = log.read_text(errors="replace")
    engine_log = (folder / "engine.log").read_text(errors="replace")
    check(
        not BAD_LOG.search(engine_log)
        and not LINMIN.search(engine_log)
        and not LINMIN.search(text),
        "弛豫出现数值或线搜索错误",
    )
    records = _extract(text, log, params["maxcyc"], params["drms"])
    step, energy, rms, gmax, name, atom = records[-1]
    step, rms = int(step), amber_float(rms)
    check(step == params["maxcyc"] or rms <= params["drms"], "弛豫提前终止且未达梯度目标")
    check(
        int(atom) <= natom and amber_float(energy) <= amber_float(records[0][1]) + 1e-5,
        "弛豫 GMAX 编号越界或能量升高",
    )
    return dict(
        steps=step,
        energy=amber_float(energy),
        rms=rms,
        converged=rms <= params["drms"],
        gmax=amber_float(gmax),
        gmax_atom=int(atom),
        gmax_name=name,
    )


def check_result(job, folder, params, box):
    metrics = check_log(folder, params, job.natom)
    state = read_restart(folder / "restart.rst7")
    check(
        state.natom == job.natom
        and not state.velocities
        and len(state.box) == len(box) == 6
        and all(abs(x - y) <= 1e-5 for x, y in zip(state.box, box, strict=True)),
        "最小化改变了盒子或原子数，或重启带速度",
    )
    cell = Cell(state.box)
    check(
        all(
            cell.distance(state.coordinates, x - 1, y - 1) <= 1e-4
            for x, y in job.masks["matched_pairs_1_based"]
        ),
        "最小化后两端共用配对原子不重合",
    )
    return state, metrics
