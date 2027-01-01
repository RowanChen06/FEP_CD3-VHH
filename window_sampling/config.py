"""读取第 11 步共用的物理参数，检查单位、分段、λ 标签和软核处理是否一致。"""

import math

from leap_build.config import CONFIG_DIR, tomllib

CONFIG = CONFIG_DIR / "window_config.toml"
FIELDS = {
    "windows": "lambdas charged_lambdas replicas seed estimator",
    "dynamics": "temperature_K pressure_bar cutoff_angstrom gamma_ln dt_ps eq_steps production_steps segment_steps ntpr ntwx ntwr",
    "relaxation": "maxcyc drms dx0 restraint_wt shell_A oxygen_floor_A max_shift_A protein_max_shift_A",
    "window_minimization": "maxcyc drms dx0 restraint_wt",
    "neutral": "gti_add_sc gti_bat_sc",
    "charged": "aces26 gti_sc_cc_energy_terms gti_sc_sc_energy_terms gti_nmropt",
    "restraint": "protein_min_A site_min_A rk2 contact_review_A",
    "validation": "energy_tolerance_kcal_mol force_tolerance_kcal_mol_A ion_force_tolerance_kcal_mol_A move_distances_A probe_clearance_A wall_penetration_A",
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def positive(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def labels(cfg, delta=0):
    w = cfg["windows"]
    grid = w["charged_lambdas"] if delta and w["charged_lambdas"] else w["lambdas"]
    return [f"{x:.4f}" for x in grid]


def load(path=CONFIG):
    cfg = tomllib.loads(path.read_text(encoding="utf-8-sig"))
    check(cfg.keys() == FIELDS.keys(), f"window_config.toml 应有 {list(FIELDS)}")
    for group, fields in FIELDS.items():
        check(
            isinstance(cfg[group], dict) and set(cfg[group]) == set(fields.split()),
            f"[{group}] 应有 {fields}",
        )
    w, d, r, v = [cfg[x] for x in ("windows", "dynamics", "restraint", "validation")]
    for grid in [w["lambdas"]] + ([] if w["charged_lambdas"] == [] else [w["charged_lambdas"]]):
        check(
            isinstance(grid, list)
            and len(grid) >= 2
            and all(type(x) in (int, float) and 0 <= x <= 1 and round(x, 4) == x for x in grid)
            and grid[0] == 0
            and grid[-1] == 1
            and sorted(set(grid)) == grid,
            "λ 必须从 0 到 1 严格递增，最多四位小数",
        )
    check(w["estimator"] == "MBAR", "FEP 必须保存完整 MBAR 能量矩阵")
    for section in (w, d, r, v, cfg["relaxation"], cfg["window_minimization"]):
        for key, x in section.items():
            if key in ("lambdas", "charged_lambdas", "move_distances_A", "estimator"):
                continue
            integer = key.endswith("_steps") or key in (
                "seed",
                "replicas",
                "ntpr",
                "ntwx",
                "ntwr",
                "maxcyc",
            )
            check(positive(x) and (not integer or type(x) is int), f"非法参数 {key}={x!r}")
    relax = cfg["relaxation"]
    check(
        max(relax["max_shift_A"], relax["protein_max_shift_A"], relax["oxygen_floor_A"])
        < relax["shell_A"],
        "局部弛豫位移和氧间距下限须小于水壳半径",
    )
    check(d["dt_ps"] <= 0.001, "tishake=1 时 dt 不能超过 1 fs")
    check(d["segment_steps"] <= d["production_steps"], "分段长度超过生产长度")
    for key in ("eq_steps", "production_steps", "segment_steps"):
        check(
            all(d[key] % d[n] == 0 for n in ("ntpr", "ntwx", "ntwr")),
            f"{key} 须为 ntpr、ntwx 和 ntwr 的整数倍",
        )
    check(
        0 < r["contact_review_A"] < r["protein_min_A"] <= r["site_min_A"] < 999,
        "约束距离或复核距离不合理",
    )
    moves = v["move_distances_A"]
    check(
        isinstance(moves, list)
        and len(moves) >= 2
        and all(map(positive, moves))
        and sorted(set(moves)) == moves,
        "请按递增顺序提供至少两个独立的移动距离",
    )
    check(
        v["wall_penetration_A"] < r["protein_min_A"]
        and r["rk2"] * v["wall_penetration_A"] ** 2 > 2 * v["energy_tolerance_kcal_mol"]
        and 2 * r["rk2"] * v["wall_penetration_A"] > 2 * v["force_tolerance_kcal_mol_A"],
        "入墙测试必须产生明显高于数值容差的能量和力",
    )
    for section, constants in (
        ("neutral", {"gti_add_sc": 1, "gti_bat_sc": 1}),
        ("charged", {"aces26": 1, "gti_nmropt": 0}),
    ):
        for key, val in constants.items():
            check(
                type(cfg[section][key]) is int and cfg[section][key] == val,
                f"此协议要求 [{section}] {key}={val}",
            )
    for name, terms in (("cc", ["ele", "vdw", "ele14", "vdw14"]), ("sc", ["ele", "vdw"])):
        key = f"gti_sc_{name}_energy_terms"
        value = cfg["charged"][key]
        check(
            isinstance(value, str) and sorted(value.split(",")) == sorted(terms),
            f"{key} 必须包含且仅包含 {terms}",
        )
    return cfg
