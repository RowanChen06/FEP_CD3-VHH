"""集中检查第 10 步的配置。拒绝未知字段，避免单位、阈值或电荷策略错误被忽略。"""

import math
from functools import lru_cache
from importlib import import_module
from pathlib import Path

from leap_build.config import tomllib

CONFIG = Path(__file__).resolve().parents[1] / "hybrid_config.toml"
FIELDS = {
    "hybrid": {
        "pair_beta_carbon",
        "clash_review_angstrom",
        "bond_review_angstrom",
        "multi_site_review_from",
    },
    "charge": {"mode", "min_solute_angstrom", "min_site_angstrom", "min_ion_separation_angstrom"},
    "ion_pair": {"tail_ps", "min_frames", "contact_angstrom", "stable_fraction", "stable_span_ps"},
    "validation": {
        "single_point",
        "cutoff_angstrom",
        "energy_tolerance_kcal_mol",
        "force_tolerance_kcal_mol_A",
        "charge_tolerance_e",
    },
}


def load(path=CONFIG):
    data = tomllib.loads(Path(path).read_text(encoding="utf-8-sig"))
    if data.keys() != FIELDS.keys():
        raise ValueError("hybrid_config.toml 需要 hybrid、charge、ion_pair、validation 四节")
    cfg = {}
    for section, keys in FIELDS.items():
        table = data[section]
        if not isinstance(table, dict) or table.keys() != keys:
            raise ValueError(f"[{section}] 需要字段 {sorted(keys)}")
        cfg.update(table)
    for key, value in cfg.items():
        if key == "mode":
            valid = value in ("coion", "reject")
        elif key == "single_point":
            valid = value in ("off", "openmm", "sander")
        elif key == "pair_beta_carbon":
            valid = type(value) is bool
        elif key in ("multi_site_review_from", "min_frames"):
            valid = type(value) is int and value >= 2
        else:
            valid = type(value) in (float, int) and math.isfinite(value) and value > 0
        if not valid:
            raise ValueError(f"第 10 步配置无效 {key}={value!r}")
    if cfg["charge_tolerance_e"] >= 0.5:
        raise ValueError("电荷容差应小于 0.5 e")
    if cfg["stable_fraction"] > 1 or cfg["stable_span_ps"] >= cfg["tail_ps"]:
        raise ValueError("离子对接触占比应在 (0,1] 内，连续跨度必须短于分析时窗")
    return cfg


@lru_cache(maxsize=3)
def runtime(engine):
    """只在 doctor 或实际需要构建时导入依赖，普通清单预览不依赖 ParmEd。"""
    versions = {}
    packages = ["numpy", "parmed"]
    if engine != "off":
        packages.append(engine)
    for name in packages:
        try:
            module = import_module(name)
            if name == "openmm":
                module.Platform.getPlatformByName("CPU")
            if name == "sander" and not all(
                hasattr(module, key) for key in ("setup", "pme_input", "energy_forces")
            ):
                raise ImportError("未找到 AmberTools 的 Python-sander 接口")
        except (ImportError, OSError, AttributeError, RuntimeError) as exc:
            tip = (
                "请核对所选 Amber 环境和 Python 接口"
                if name == engine
                else "请核对当前 Python 与 requirements.txt 中的版本"
            )
            raise RuntimeError(f"第 10 步无法载入 {name}，{tip}。{exc}") from exc
        versions[name] = str(getattr(module, "__version__", "available"))
    return versions
