"""读取一份未加氢的 CIF，核验 Cys 位点及指定配对，测量二硫键重原子几何。

调用方提供预期连接关系。本模块不猜测链名、残基编号或框架，也不修改坐标。
键角依次为 CB1–SG1–SG2、SG1–SG2–CB2，χ3 为 CB1–SG1–SG2–CB2 有符号二面角。
"""

import math
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

Site = tuple[str, int]
Pair = tuple[Site, Site]


def label(site: Site) -> str:
    return f"{site[0]}{site[1]}"


def pair_label(pair: Pair) -> str:
    return "-".join(label(site) for site in pair)


@dataclass(frozen=True)
class Structure:
    sha256: str
    names: dict[Site, str]
    # 每个 Cys 的 CB、SG 坐标。只保留后续需要的原子，不常驻整个结构。
    cysteines: dict[Site, tuple]


def read_cif(path, expected_sha256=None) -> Structure:
    """校验摘要并按作者链和残基号取坐标，拒绝多模型、插入码与歧义构象。"""
    import gemmi

    data = Path(path).read_bytes()
    source = sha256(data).hexdigest()
    if expected_sha256 is not None and source != expected_sha256:
        raise ValueError(f"读取时 CIF 已改变：{path}")
    model = gemmi.make_structure_from_block(gemmi.cif.read_string(data).sole_block())
    if len(model) != 1:
        raise ValueError(f"需要单模型 CIF：{path}")
    names, atoms = {}, {}
    for chain in model[0]:
        for residue in chain:
            site = (chain.name, residue.seqid.num)
            if not chain.name or site in names or residue.seqid.icode.strip():
                raise ValueError(f"链或残基编号不明确：{path} {site}")
            names[site] = residue.name
            if residue.name != "CYS":
                continue
            coords = []
            for name in ("CB", "SG"):
                matches = [a for a in residue if a.name == name]
                if len(matches) != 1 or matches[0].has_altloc():
                    raise ValueError(f"{path} {label(site)} 缺少或重复 {name}，或含备选构象")
                atom = matches[0]
                if (
                    atom.element.name != name[0]
                    or not 0 < atom.occ <= 1
                    or not all(math.isfinite(x) for x in atom.pos.tolist())
                ):
                    raise ValueError(f"{path} {label(site)} {name} 类型、占有率或坐标无效")
                coords.append(atom.pos)
            atoms[site] = tuple(coords)
    if not names:
        raise ValueError(f"CIF 中没有残基：{path}")
    return Structure(source, names, atoms)


def validate_pairs(structure: Structure, pairs) -> tuple[Pair, ...]:
    """每个声明的硫原子只参与一对。当前模式要求覆盖全部 Cys，不自动处理游离巯基。"""
    normalized = []
    seen = set()
    for a, b in pairs:
        if a == b or a in seen or b in seen:
            raise ValueError(f"二硫键自配对或重复使用 Cys：{a} {b}")
        seen.update((a, b))
        normalized.append(tuple(sorted((a, b))))
    mismatch = seen ^ structure.cysteines.keys()
    if mismatch:
        raise ValueError(f"声明配对与结构的 Cys 集合不一致：{sorted(mismatch)}")
    return tuple(sorted(normalized))


@dataclass(frozen=True)
class Geometry:
    distance: float
    angle_1: float
    angle_2: float
    chi3: float


def measure(structure: Structure, pair: Pair) -> Geometry:
    """在原始 CIF 精度下计算，距离单位为 Å，角度为度。"""
    import gemmi

    cb1, sg1 = structure.cysteines[pair[0]]
    cb2, sg2 = structure.cysteines[pair[1]]
    angles = (
        math.degrees(gemmi.calculate_angle(cb1, sg1, sg2)),
        math.degrees(gemmi.calculate_angle(sg1, sg2, cb2)),
    )
    chi3 = math.degrees(gemmi.calculate_dihedral(cb1, sg1, sg2, cb2))
    if not all(0 < angle < 180 for angle in angles) or not math.isfinite(chi3):
        raise ValueError(f"{pair_label(pair)} 无法定义键角或二面角")
    return Geometry(sg1.dist(sg2), *angles, chi3)
