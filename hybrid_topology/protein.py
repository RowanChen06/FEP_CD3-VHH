"""按物理端点检查突变及共同调整的侧链。读 Amber 排除表和实际 12–6 参数，
不比较互斥的 A/B 原子，不把单对排斥势当作结合能。原子、残基报告均从 1 编号。
"""

import math
from dataclasses import dataclass

import numpy as np
from fep_common import require

from .geometry import names
from .ion_pairs import _squared_distances
from .validation import excluded_pairs, lj_coefficients

BACKBONE = frozenset("N H H1 H2 H3 CA HA HA2 HA3 C O OXT".split())


def side_atoms(endpoint, indices):
    return {i for i in indices if endpoint.parm.atoms[i].name not in BACKBONE}


def _label(atom):
    return f"{atom.residue.name}{atom.residue.idx + 1}.{atom.name}#{atom.idx + 1}"


def volume(xyz, box, ids):
    a, b, c, d = ids
    u, v, w = box.delta(xyz[[b, c, d]] - xyz[a])
    return float(np.dot(u, np.cross(v, w)))


def stereocenters(residue):
    """模板次序定义局部有向体积，与该物理端点原始坐标比较，不硬编码 L/D 符号。"""
    lookup = names(residue)
    if {"CA", "N", "C", "CB"} <= lookup.keys():
        yield [lookup[x] for x in ("CA", "N", "C", "CB")]
    if residue.name in {"THR", "ILE"}:
        group = "OG1" if residue.name == "THR" else "CG1"
        yield [lookup[x] for x in ("CB", "CA", group, "CG2")]


@dataclass
class Report:
    hits: list

    @property
    def status(self):
        if any(h["severity"] == "BLOCK" for h in self.hits):
            return "BLOCK"
        return "REVIEW" if self.hits else "PASS"

    @property
    def residues(self):
        return {n for h in self.hits for n in h["residues"]}

    @property
    def max_lj(self):
        return max((h.get("lj_kcal", 0) for h in self.hits), default=0)


class Endpoint:
    """同一物理拓扑的参数和排除对在所有构象间复用。"""

    def __init__(self, native, cfg):
        self.native = native
        self.cfg = cfg
        self.types = native.parm.parm_data["ATOM_TYPE_INDEX"]
        self.excluded = excluded_pairs(native.parm, {i: i for i in range(native.solute)})
        self.coeffs = {}
        values = np.asarray(native.parm.parm_data["LENNARD_JONES_ACOEF"], dtype=float)
        # 用排斥项上界筛邻域，不能漏掉带 LJ 的脂肪族氢。
        require(np.isfinite(values).all() and np.min(values) >= 0, "蛋白 LJ 参数异常")
        self.cut = max(
            cfg["clash_review_angstrom"],
            (float(np.max(values)) / cfg["protein_lj_review_kcal"]) ** (1 / 12),
        )

    def inspect(self, end, xyz, box, changed, unpaired=()):
        cfg, native = self.cfg, self.native
        atoms = native.parm.atoms
        # GLY/PRO 转换时 HA2/HA3 或 N 上的氢也可能属于独有区域。
        mobile = side_atoms(native, changed) | set(unpaired)
        require(np.isfinite(xyz[: native.solute]).all(), "蛋白坐标非有限")
        hits = []

        def issue(reason, one, other, distance, severity="BLOCK", **values):
            hits.append(
                dict(
                    endpoint=end,
                    severity=severity,
                    cause=reason,
                    pair=f"{_label(one)}–{_label(other)}",
                    residues=[one.residue.idx + 1, other.residue.idx + 1],
                    distance_A=round(float(distance), 6),
                    **values,
                )
            )

        for i in sorted(mobile):
            atom = atoms[i]
            for bond in atom.bonds:
                other = bond.atom1 if bond.atom2 is atom else bond.atom2
                j = other.idx
                if j in mobile and j < i:
                    continue
                require(j < native.solute, "侧链与溶剂间有共价键")
                length = float(np.linalg.norm(box.delta(xyz[i] - xyz[j])))
                if abs(length - bond.type.req) > cfg["bond_review_angstrom"]:
                    issue("BOND", atom, other, length, expected_A=round(bond.type.req, 5))
            d2 = _squared_distances(box, xyz[: native.solute] - xyz[i], self.cut)
            for index in np.flatnonzero(d2 <= self.cut**2 + 1e-10):
                j = int(index)
                if (j in mobile and j <= i) or (min(i, j), max(i, j)) in self.excluded:
                    continue
                other = atoms[j]
                distance = math.sqrt(d2[j])
                hydrogen = min(atom.atomic_number, other.atomic_number) == 1
                hard = cfg["hard_hydrogen_A" if hydrogen else "clash_review_angstrom"]
                key = self.types[i] - 1, self.types[j] - 1
                if key not in self.coeffs:
                    self.coeffs[key] = lj_coefficients(native.parm, key)
                a, b = self.coeffs[key]
                require(math.isfinite(a + b) and a >= 0 and b >= 0, "不支持非标准蛋白 LJ 系数")
                r6 = max(distance, 1e-6) ** -6
                energy = r6 * (a * r6 - b)
                if distance < hard or energy >= cfg["protein_lj_review_kcal"]:
                    severe = distance < hard or energy >= cfg["protein_lj_block_kcal"]
                    issue(
                        "DISTANCE" if distance < hard else "LJ",
                        atom,
                        other,
                        distance,
                        "BLOCK" if severe else "REVIEW",
                        lj_kcal=round(energy, 5),
                    )
        for res in sorted({atoms[i].residue.idx for i in mobile}):
            for ids in stereocenters(native.parm.residues[res]):
                original = volume(native.xyz, native.box, ids)
                trial = volume(xyz, box, ids)
                if abs(trial) < 0.1 or original * trial <= 0:
                    issue(
                        "CHIRALITY",
                        atoms[ids[0]],
                        atoms[ids[-1]],
                        np.linalg.norm(box.delta(xyz[ids[0]] - xyz[ids[-1]])),
                    )
        return hits


class Screen:
    def __init__(self, a, b, cfg):
        self.a, self.b = Endpoint(a, cfg), Endpoint(b, cfg)

    def parent_hits(self, a, placed):
        return self.a.inspect(
            "A",
            a.xyz,
            a.box,
            placed.changed_a | placed.neighbor_a,
            placed.changed_a.difference(placed.matched.values()),
        )

    def check(self, a, placed, *, parent=None):
        # 只有未调整邻居时可在同一组 B 候选之间复用 A 的检查结果。
        require(
            parent is None or (a is self.a.native and not placed.neighbor_a),
            "A 端坐标已改变，必须重新检查蛋白冲突",
        )
        hits = self.parent_hits(a, placed) if parent is None else list(parent)
        hits += self.b.inspect(
            "B",
            placed.xyz,
            a.box,
            placed.changed_b | placed.neighbor_b,
            placed.changed_b.difference(placed.matched),
        )
        return Report(hits)
