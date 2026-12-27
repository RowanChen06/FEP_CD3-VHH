"""对齐相同位点并投影 B 端侧链，坐标统一位于 A 的盒子内。
仅做局部刚体变换，不拟合整条链。公用骨架原子精确复用 A 的坐标，含周期边界处理。
"""

from dataclasses import dataclass
from itertools import product

import numpy as np
from amber_io import Cell
from fep_common import require


class Box:
    """Amber 晶胞及其倒格矢。对超出半盒高的位移比较可能更近的平移像。"""

    def __init__(self, box):
        self.values = np.asarray(box, dtype=float)
        self.cell = Cell(box)
        c = self.cell
        self.matrix = np.array([[c.ax, 0, 0], [c.bx, c.by, 0], [c.cx, c.cy, c.cz]])
        self.inverse = np.linalg.inv(self.matrix)

    def delta(self, vectors):
        original = np.asarray(vectors, dtype=float)
        require(np.isfinite(original).all(), "坐标中有非有限值")
        frac = original.reshape(-1, 3) @ self.inverse
        frac -= np.rint(frac)
        best = frac @ self.matrix
        lengths = np.einsum("ij,ij->i", best, best)
        far = np.flatnonzero(lengths > self.cell.fast_radius**2)
        if far.size:
            radius = np.sqrt(lengths[far].max())
            limits = [int(np.floor(0.5 + n * radius + 1e-10)) for n in self.cell.reciprocal_norms]
            require(max(limits) <= 4, "周期盒倾斜过大，请复核")
            base = best[far].copy()
            for shift in product(*(range(-n, n + 1) for n in limits)):
                if not any(shift):
                    continue
                trial = base - np.asarray(shift) @ self.matrix
                d = np.einsum("ij,ij->i", trial, trial)
                closer = d < lengths[far]
                best[far[closer]] = trial[closer]
                lengths[far[closer]] = d[closer]
        return best.reshape(original.shape)

    def minimum(self, origin, points):
        # 若最近点在半盒高之内，其他晶胞不可能更近，不必展开所有平移像。
        frac = (points - origin) @ self.inverse
        xyz = (frac - np.rint(frac)) @ self.matrix
        distance = float(np.sqrt(np.einsum("ij,ij->i", xyz, xyz).min()))
        if distance > self.cell.fast_radius:
            distance = float(np.linalg.norm(self.delta(xyz), axis=1).min())
        return distance


@dataclass
class Physical:
    parm: object
    xyz: np.ndarray
    box: Box
    residues: int
    solute: int


@dataclass
class Placement:
    xyz: np.ndarray
    # 0-based B → A，包含共用原子和扰动区内成对的原子
    matched: dict
    changed_a: set
    changed_b: set


def frame(endpoint, names, beta):
    origin, axis, side = ("CB", "CA", "N") if beta else ("CA", "N", "C")
    center = endpoint.xyz[names[origin]]
    u, v = endpoint.box.delta(endpoint.xyz[[names[axis], names[side]]] - center)
    require(np.linalg.norm(u) > 0.5, "局部坐标系第一轴退化")
    u /= np.linalg.norm(u)
    v -= np.dot(u, v) * u
    require(np.linalg.norm(v) > 0.25, "局部坐标系的三个锚点共线")
    v /= np.linalg.norm(v)
    return center, np.column_stack((u, v, np.cross(u, v)))


def names(res):
    lookup = {atom.name: atom.idx for atom in res.atoms}
    require(len(lookup) == len(res.atoms), f"残基 {res.idx + 1} 原子名有重复")
    return lookup


def graft(a, b, changes, cfg):
    require(a.residues == b.residues, "溶质残基数量不符")
    sites = {change.amber - 1 for change in changes}
    require(
        len(sites) == len(changes) and sites and min(sites) >= 0 and max(sites) < a.residues,
        "突变位置重复或越界",
    )
    placed = np.full((b.solute, 3), np.nan)
    matched = {}
    modified_a, modified_b = set(), set()
    for i in range(a.residues):
        ra, rb = a.parm.residues[i], b.parm.residues[i]
        aa, bb = names(ra), names(rb)
        if i not in sites:
            require(
                ra.name == rb.name and aa.keys() == bb.keys(), f"未突变残基 {i + 1} 的模板或原子集合不同"
            )
            paired = set(aa)
        else:
            modified_a.update(aa.values())
            modified_b.update(bb.values())
            shared = aa.keys() & bb.keys()
            require({"N", "CA", "C", "O"} <= shared, "突变位置缺主链原子")
            paired = shared & {"N", "H", "CA", "HA", "C", "O", "OXT", "H1", "H2", "H3"}
            beta = cfg["pair_beta_carbon"] and "CB" in shared and "PRO" not in (ra.name, rb.name)
            if beta:
                paired.add("CB")
            anchor_a, axes_a = frame(a, aa, beta)
            anchor_b, axes_b = frame(b, bb, beta)
            rotation = axes_a @ axes_b.T
            require(np.linalg.det(rotation) > 0.999999, "侧链投影不能镜像翻转")
            moved = [idx for key, idx in bb.items() if key not in paired]
            if moved:
                placed[moved] = anchor_a + b.box.delta(b.xyz[moved] - anchor_b) @ rotation.T
        for key in paired:
            require(
                a.parm.atoms[aa[key]].atomic_number == b.parm.atoms[bb[key]].atomic_number,
                f"残基 {i + 1} 的 {key} 元素不同",
            )
            matched[bb[key]] = aa[key]
            placed[bb[key]] = a.xyz[aa[key]]
    require(np.isfinite(placed).all(), "B 溶质投影不完整")
    require(len(set(matched.values())) == len(matched), "共用原子映射重复")
    return Placement(placed, matched, modified_a, modified_b)


def choose_coions(a, b, placement, delta, cfg):
    """在 A 浴中选择与 Q_B−Q_A 同号的单价离子，作为仅 λ=0 存在的软核原子。"""
    if delta == 0:
        return []
    require(cfg["mode"] == "coion", "当前策略禁止净电荷变化")
    sign = 1 if delta > 0 else -1
    species, element = ("Na+", 11) if sign == 1 else ("Cl-", 17)
    heavy = []
    sites = []
    for endpoint, xyz, changed in (
        (a, a.xyz, placement.changed_a),
        (b, placement.xyz, placement.changed_b),
    ):
        indices = [atom.idx for atom in endpoint.parm.atoms[: endpoint.solute] if atom.atomic_number > 1]
        heavy.extend(xyz[indices])
        sites.extend(xyz[[i for i in indices if i in changed]])
    heavy, sites = np.asarray(heavy), np.asarray(sites)
    pool = []
    for atom in a.parm.atoms[a.solute :]:
        if atom.atomic_number != element or atom.residue.name.upper() != species.upper():
            continue
        require(
            len(atom.residue.atoms) == 1
            and not atom.bonds
            and abs(atom.charge - sign) < cfg["charge_tolerance_e"],
            f"A 端原子 {atom.idx + 1} 不是独立的单价离子",
        )
        pos = a.xyz[atom.idx]
        solute = a.box.minimum(pos, heavy)
        if solute < cfg["min_solute_angstrom"]:
            continue
        site = a.box.minimum(pos, sites)
        if site >= cfg["min_site_angstrom"]:
            pool.append(
                dict(atom=atom.idx + 1, species=species, charge_e=sign, solute_A=solute, site_A=site)
            )
    pool.sort(key=lambda r: (-r["solute_A"], -r["site_A"], r["atom"]))

    def pick(start, chosen):
        if len(chosen) == abs(delta):
            return chosen
        for idx in range(start, len(pool) - (abs(delta) - len(chosen)) + 1):
            candidate = pool[idx]
            if (
                chosen
                and a.box.minimum(
                    a.xyz[candidate["atom"] - 1], a.xyz[[row["atom"] - 1 for row in chosen]]
                )
                < cfg["min_ion_separation_angstrom"]
            ):
                continue
            answer = pick(idx + 1, [*chosen, candidate])
            if answer:
                return answer
        return None

    result = pick(0, [])
    require(result, f"A 端缺少 {abs(delta)} 个满足体相距离阈值的 {species}，不能构建电中性路径")
    return result
