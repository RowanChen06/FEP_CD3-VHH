"""读取仓库根目录的建模参数。检查拼写、类型和单位，生成两套 LEaP 模板共用的命令。"""

import math
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

try:
    import tomllib
except ImportError:  # Python 3.10
    import tomli as tomllib

CONFIG = Path(__file__).resolve().parents[1] / "simulation_config.toml"
AVOGADRO = 6.02214076e23
WATER = {"TIP3P": ("leaprc.water.tip3p", "TIP3PBOX", 3), "OPC": ("leaprc.water.opc", "OPCBOX", 4)}
BOXES = {"truncated_octahedron": "solvateOct", "rectangular": "solvateBox"}


@dataclass(frozen=True)
class Settings:
    protein_force_field: str
    water_model: str
    box_shape: str
    buffer_angstrom: float
    salt: str
    salt_molarity: float
    neutralize: bool
    placement: str
    ion_solute_min_angstrom: float
    ion_ion_min_angstrom: float
    interface_radius_angstrom: float
    his_contact_min_angstrom: float
    sha256: str

    @property
    def sources(self):
        return "leaprc.protein." + self.protein_force_field, WATER[self.water_model][0]

    @property
    def solvation(self):
        return f"{BOXES[self.box_shape]} mol {WATER[self.water_model][1]} {self.buffer_angstrom}"

    @property
    def markers(self):
        protein, water = self.sources
        return dict(PROTEIN_RC=protein, WATER_RC=water, SOLVATION=self.solvation)


def load_config(path=CONFIG):
    raw = Path(path).read_bytes()
    data = tomllib.loads(raw.decode("utf-8-sig"))

    def keys(table, wanted, name):
        if not isinstance(table, dict) or set(table) != set(wanted):
            raise ValueError(f"simulation_config.toml 中 {name} 必须恰好包含 {', '.join(wanted)}")

    keys(data, ("model", "ions", "checks"), "根目录")
    keys(
        data["model"],
        ("protein_force_field", "water_model", "box_shape", "buffer_angstrom"),
        "model",
    )
    keys(data["ions"], ("salt", "salt_molarity", "neutralize", "placement"), "ions")
    distances = (
        "ion_solute_min_angstrom",
        "ion_ion_min_angstrom",
        "interface_radius_angstrom",
        "his_contact_min_angstrom",
    )
    keys(data["checks"], distances, "checks")
    values = {**data["model"], **data["ions"], **data["checks"]}
    for key, options in (
        ("protein_force_field", ("ff14SB", "ff19SB")),
        ("water_model", tuple(WATER)),
        ("box_shape", tuple(BOXES)),
        ("salt", ("NaCl",)),
        ("placement", ("addIonsRand",)),
    ):
        if values[key] not in options:
            raise ValueError(f"{key} 应为 {' 或 '.join(options)}")
    if values["neutralize"] is not True:
        raise ValueError("本项目要求中性拓扑，neutralize 必须为 true")
    for key in ("buffer_angstrom", "salt_molarity", *distances):
        x = values[key]
        if (
            type(x) not in (float, int)
            or not math.isfinite(x)
            or x < 0
            or (not x and key != "salt_molarity")
        ):
            raise ValueError(f"{key} 必须为有限正数，仅 salt_molarity 可为 0")
        values[key] = float(x)
    return Settings(**values, sha256=sha256(raw).hexdigest())


def salt_pairs(volume, settings=None):
    """以 LEaP 试盒体积 Å³ 换算 L，就近取整；目标浓度不含中和离子。"""
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("无效的水盒体积")
    concentration = (settings or load_config()).salt_molarity
    return int(concentration * AVOGADRO * volume * 1e-27 + 0.5)


def final_commands(charge, pairs, settings=None):
    """带电时先补足反离子。盐对数为 0 时不发出双离子命令。"""
    cfg = settings or load_config()
    commands = []
    if charge:
        counterion = "Na+" if charge < 0 else "Cl-"
        commands.append(f"{cfg.placement} mol {counterion} 0")
    if pairs:
        commands.append(f"{cfg.placement} mol Na+ {pairs} Cl- {pairs}")
    commands.extend(
        (
            "charge mol",
            "check mol",
            "saveAmberParm mol system.prmtop system.inpcrd",
            "savePdb mol solvated.pdb",
        )
    )
    return "\n".join(commands)
