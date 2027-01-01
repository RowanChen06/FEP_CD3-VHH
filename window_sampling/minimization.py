"""第 11 步联合弛豫和逐窗最小化共用的 Amber 日志与重启验收。
核对双拓扑两区重复打印的全局梯度。达到步数上限与达到收敛目标分开记录。
"""

import re

from amber_io import Cell, amber_float, read_restart

from md_workflow.logs import BAD_LOG, HEADER, LINMIN, _extract

from .config import check

# 只识别 PMEMD 独占一行的区域标题，避开开头的原子数、电荷等区域说明。
_REGION = re.compile(r"(?im)^[ \t]*\|[ \t]*TI[ \t]+region[ \t]+(\d+)[ \t]*$")


def _paired_gradients(text, log):
    """仅在两区的六列全局梯度一致时合并。保留原始日志和各区独立的软核分项。"""
    prefix, *blocks = _REGION.split(text)
    if not blocks:
        return text
    check(
        not HEADER.search(prefix) and len(blocks) % 4 == 0,
        f"最小化梯度缺少配对区域或混入无标记记录 {log}",
    )
    result = [prefix]
    for i in range(0, len(blocks), 4):
        first, left, second, right = blocks[i : i + 4]
        check(
            (first, second) == ("1", "2") and not re.search(r"FINAL\s+RESULTS", left),
            f"最小化区域次序异常或跨越 FINAL RESULTS {log}",
        )
        a, b = HEADER.findall(left), HEADER.findall(right)
        check(len(a) == len(b) == 1, f"每个最小化区域必须恰有一条梯度记录 {log}")
        fields = a[0].split()
        check(
            len(fields) == 6 and fields == b[0].split(),
            f"两区最小化梯度不一致 {log}: {a[0].strip()} / {b[0].strip()}",
        )
        # 仅在内存中去掉第二份表头和梯度，仍交给通用解析器检查步序、数值及终止段。
        result.extend((left, HEADER.sub("\n", right)))
    return "\n".join(result)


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
    records = _extract(_paired_gradients(text, log), log, params["maxcyc"], params["drms"])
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
