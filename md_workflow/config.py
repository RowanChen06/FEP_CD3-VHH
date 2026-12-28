"""按阶段提取 config/simulation_config.toml 中的科学参数。各轮只记录本轮生效的参数。
第 5 步沿用前三轮的文件名和参数，第四轮单独设置搜索步长和输出频率。
"""

import math
from functools import lru_cache
from pathlib import Path

from leap_build.config import CONFIG, load_config, tomllib

from . import ROUNDS

FINAL_MIN = next(reversed(ROUNDS))
MIN_RESTART = f"{FINAL_MIN}.rst7"
BACKBONE = {"N", "CA", "C", "O", "OXT"}
REVIEW_RANGES = {"peptide_range_angstrom", "disulfide_range_angstrom", "cb_sg_sg_range_deg"}
REVIEW_NUMBERS = {
    "chi3_deviation_deg",
    "leap_contact_min_angstrom",
    "heavy_contact_min_angstrom",
    "interface_cutoff_angstrom",
    "rms_review",
    "gmax_review",
}


@lru_cache(maxsize=4)
def _read(raw):
    return tomllib.loads(raw.decode("utf-8-sig"))


def _table(data, name, fields):
    table = data.get(name)
    if not isinstance(table, dict) or table.keys() != fields:
        raise ValueError(f"请检查 [{name}]，必须包含且仅包含 {', '.join(sorted(fields))}")
    return table


def _positive(key, value, integer=False):
    allowed = (int,) if integer else (int, float)
    if type(value) not in allowed or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{key} 应为正整数" if integer else f"{key} 应为有限正数")
    return value if integer else float(value)


def rounds(path=CONFIG):
    """仅第三轮全程最速下降。第四轮同时需要 ncyc 和 dx0，输出间隔只覆盖本轮。"""
    data = _read(Path(path).read_bytes())
    common = _table(
        data,
        "minimization",
        {"restraint_atoms", "ntpr", "ntwr", "cutoff_angstrom", *ROUNDS.values()},
    )
    atoms = common["restraint_atoms"]
    if not (
        isinstance(atoms, list)
        and atoms
        and all(isinstance(x, str) and x in BACKBONE for x in atoms)
        and len(set(atoms)) == len(atoms)
    ):
        raise ValueError("restraint_atoms 只能选择不重复的 N、CA、C、O、OXT")
    controls = {key: _positive(key, common[key], integer=True) for key in ("ntpr", "ntwr")}
    controls["cutoff_angstrom"] = _positive("cutoff_angstrom", common["cutoff_angstrom"])
    result = {}
    for label, name in ROUNDS.items():
        sd_only = label == "min3_sd"
        fields = {"ntmin", "maxcyc", "restraint_wt", "drms"}
        if not sd_only:
            fields.add("ncyc")
        if label in ("min3_sd", "min4"):
            fields.add("dx0")
        if label == "min4":
            fields.update(("ntpr", "ntwr"))
        values = _table(common, name, fields)
        params = {
            k: _positive(f"{name}.{k}", v, k in {"ntmin", "maxcyc", "ncyc", "ntpr", "ntwr"})
            for k, v in values.items()
        }
        expected = 2 if sd_only else 1
        if params["ntmin"] != expected:
            raise ValueError(f"{name} 要求 ntmin = {expected}，请检查最小化算法")
        if not sd_only and params["ncyc"] >= params["maxcyc"]:
            raise ValueError(f"{name} 需要 ncyc < maxcyc")
        if label == "min4" and params["ntpr"] > params["maxcyc"]:
            raise ValueError("min4 的梯度打印间隔不应超过本轮最大步数")
        result[label] = dict(controls, **params, restraint_atoms=list(atoms), round=name)
    if result["min1"]["restraint_wt"] <= result["min"]["restraint_wt"]:
        raise ValueError("第二轮 restraint_wt 应低于第一轮")
    for label in ("min3_sd", "min4"):
        if result[label]["restraint_wt"] != result["min"]["restraint_wt"]:
            raise ValueError(f"{label} 应保持第二轮的主链约束强度")
    return result


def review(path=CONFIG):
    """第 6 步使用同一份参数文件，继承第 4 步的 HIS 和离子距离定义。"""
    data = _read(Path(path).read_bytes())
    check = _table(data, "min_check", REVIEW_RANGES | REVIEW_NUMBERS | {"tail_points"})
    params = {key: _positive(key, check[key]) for key in REVIEW_NUMBERS}
    params["tail_points"] = _positive("tail_points", check["tail_points"], integer=True)
    for key in REVIEW_RANGES:
        limits = check[key]
        if not isinstance(limits, list) or len(limits) != 2:
            raise ValueError(f"{key} 应为下限、上限组成的数组")
        low, high = [_positive(key, v) for v in limits]
        if low >= high or (key.endswith("_deg") and high > 180):
            raise ValueError(f"{key} 范围不正确")
        params[key] = [low, high]
    if params["chi3_deviation_deg"] > 90:
        raise ValueError("chi3_deviation_deg 不应超过 90°")
    build = load_config(path)
    for key in ("his_contact_min_angstrom", "interface_radius_angstrom", "ion_solute_min_angstrom"):
        params[key] = getattr(build, key)
    return params


def dynamics(path=CONFIG):
    """由步数和时间步长推算每段结束时间，自动校验续跑时间与轨迹帧数。"""
    data = _read(Path(path).read_bytes())
    shared = {"temperature_K", "cutoff_angstrom", "gamma_ln"}
    controls = _table(data, "dynamics", shared | {"heat", "npt"})
    common = {key: _positive(key, controls[key]) for key in shared}
    common["restraint_atoms"] = rounds(path)[FINAL_MIN]["restraint_atoms"]
    fields = {"nstlim", "dt_ps", "restraint_wt", "ntpr", "ntwx", "ntwr"}
    heat = _table(controls, "heat", fields | {"initial_temperature_K", "ramp_steps"})
    npt = _table(controls, "npt", fields | {"pressure_bar"})
    for key in ("nstlim", "restraint_wt"):
        if not isinstance(npt[key], list) or len(npt[key]) != 3:
            raise ValueError(f"npt.{key} 应有三项")
    times = {}
    end = 0.0
    for index, label in enumerate(("heat", "npt1", "npt2", "npt3")):
        section = heat if label == "heat" else npt
        params = common.copy()
        for key, value in section.items():
            if label != "heat" and key in {"nstlim", "restraint_wt"}:
                value = value[index - 1]
            if label == "npt3" and key == "restraint_wt":
                if type(value) not in (int, float) or value != 0:
                    raise ValueError("最后一段 NPT 应解除主链约束")
                params[key] = 0.0
                continue
            params[key] = _positive(
                f"{label}.{key}", value, key in {"nstlim", "ntpr", "ntwx", "ntwr", "ramp_steps"}
            )
        steps = params["nstlim"]
        if params["ntwx"] > steps or steps % params["ntpr"]:
            raise ValueError(f"{label} 需要 ntwx ≤ nstlim 且 ntpr 能整除 nstlim")
        if params["dt_ps"] > 0.002:
            raise ValueError("当前 SHAKE 方案的时间步长不应超过 0.002 ps")
        if label == "heat" and (
            params["ramp_steps"] >= steps
            or params["initial_temperature_K"] >= params["temperature_K"]
        ):
            raise ValueError("升温应包含升温段和恒温段，且起始温度低于目标温度")
        end = math.fsum((end, steps * params["dt_ps"]))
        times[label] = dict(params, end_ps=end, frames=steps // params["ntwx"])
    if times["npt1"]["restraint_wt"] < times["npt2"]["restraint_wt"]:
        raise ValueError("第二段 NPT 的约束不应强于第一段")
    return times


def endpoint(path=CONFIG):
    fields = {"interface_cutoff_angstrom", "short_contact_angstrom", "bond_deviation_angstrom"}
    values = _table(_read(Path(path).read_bytes()), "endpoint_check", fields)
    params = {key: _positive(key, values[key]) for key in fields}
    if params["short_contact_angstrom"] > params["interface_cutoff_angstrom"]:
        raise ValueError("短接触阈值不能大于界面搜索半径")
    return params


def parameters(stage, label, path=CONFIG):
    if stage == 5:
        return rounds(path)[label]
    if stage == 6:
        return review(path)
    if stage in (7, 8):
        return dynamics(path)[label]
    if stage == 9:
        return endpoint(path)
    raise ValueError(f"没有第 {stage} 步的 MD 参数")
