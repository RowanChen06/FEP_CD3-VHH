"""第 5–8 步共用的交接检查。启动、续跑和复核使用同一份文件清单。

只缓存已解析的完成记录，逐次核对实际输入、输出和人工决定。新的核对规则
不改变原有记录格式、Amber 模板或模拟参数。
"""

import json
import os
from functools import lru_cache

import fep_common as common
from fep_common import require


@lru_cache(maxsize=256)
def _record(path, stamp):
    """文件替换或原地修改后自动失效。返回值仅供内部只读校验。"""
    info = json.loads(path.read_text(encoding="utf-8"))
    require(stamp == common.stamp(path), f"读取期间完成记录发生变化 {path}")
    require(
        isinstance(info, dict)
        and all(isinstance(info.get(k), dict) for k in ("inputs", "outputs")),
        f"完成记录缺少输入或输出清单 {path}",
    )
    return info


def read_record(path):
    return _record(path, common.stamp(path))


def products(case, stage, label):
    if stage == 6:
        from .diagnostics import check_outputs

        return set(check_outputs(case))
    if stage == 5:
        suffixes = ("in", "out", "rst7", "engine.log", "metrics.json")
    else:
        from .segments import OUTPUTS

        suffixes = OUTPUTS
    return {f"{label}.{suffix}" for suffix in suffixes}


def check_destination(case, stage, label, extra=()):
    """调度前及取得目录锁后均检查，不能等计算结束才发现孤立日志。"""
    directory = case.directory(stage)
    files = products(case, stage, label).union(extra)
    files.add(f"{label}.complete.json")
    if stage == 5:
        # 最小化提前收敛时可能没有 mdinfo，已有的快照仍不能被覆盖。
        files.add(f"{label}.mdinfo")
    for name in sorted(files):
        path = directory / name
        require(not os.path.lexists(path), f"Untracked output exists: {path}")


def check_products(case, stage, label, files):
    missing = products(case, stage, label).difference(files)
    kind = "复核产物" if stage == 6 else "必要产物"
    require(
        not missing,
        f"第 {stage} 步完成记录缺少{kind} {case.directory(stage)} {sorted(missing)}",
    )


def check_sources(case, stage, label, inputs, parameters):
    """完成记录和实际坐标必须同时来自本端点规定的前一段。"""

    def need(path, name):
        require(path.relative_to(common.ROOT).as_posix() in inputs, f"缺少{name} {path}")

    previous = common.PREVIOUS[stage, label]
    need(common.receipt(case, *previous), "前序记录")
    need(common.receipt(case, 4, "build"), "建模记录")
    need(case.directory(4) / "system.prmtop", "建模拓扑")
    # 升温要先通过第 6 步，但初始坐标来自第 5 步末轮。
    source_stage, source_label = (5, common.ROUNDS[-1]) if stage == 7 else previous
    source = "system.inpcrd" if source_stage == 4 else f"{source_label}.rst7"
    need(case.directory(source_stage) / source, "前序坐标")
    if stage in (5, 6):
        need(case.directory(4) / "system.inpcrd", "建模初态")
    if stage == 6:
        need(case.directory(5) / f"{common.ROUNDS[0]}.rst7", "第一轮坐标")
    if stage == 8 and parameters["restraint_wt"]:
        need(case.directory(5) / f"{common.ROUNDS[-1]}.rst7", "约束参考")
