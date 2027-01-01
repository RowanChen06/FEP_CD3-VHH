"""在 A 盒的体相空隙中安放完整水分子。固定随机种子，按批筛选，绝不删水、换水或挪离子。

使用分数坐标分箱兼容截角八面体。初筛保留所有原有水，连待移动的水也不当成可用空位。
候选位置仅是几何起点，需要人工确认和第 11 步弛豫。
"""

from itertools import product

import numpy as np
from fep_common import require

from .ion_pairs import _squared_distances, ions


class Cavities:
    """同一个 A 端复用氧原子的分箱和已筛出的空隙；每个 B 端重新核查溶质距离。"""

    def __init__(self, a, ids, cfg):
        self.a, self.ids, self.cfg = a, ids, cfg
        self.ions = np.concatenate(ions(a, cfg))
        self.solute = heavy(a, a.xyz)
        self.oxy = a.xyz[ids[:, 0]]
        self.cut = cfg["bulk_oxygen_A"]
        self.bins = np.floor(1 / (np.asarray(a.box.cell.reciprocal_norms) * self.cut)).astype(int)
        require(np.min(self.bins) >= 3, "周期盒过小，无法筛选体相水位")
        labels = self._labels(self._cells(self.oxy @ a.box.inverse))
        self.order = np.argsort(labels, kind="stable")
        self.offsets = np.searchsorted(labels[self.order], np.arange(np.prod(self.bins) + 1))
        self.cache = []
        self.stream = self._generate()

    def _cells(self, frac):
        return np.floor((frac % 1) * self.bins).astype(int) % self.bins

    def _labels(self, bins):
        return np.ravel_multi_index((bins % self.bins).T, self.bins)

    def free(self, frac):
        """到邻近 27 个分箱内每个氧的周期距离都必须足够。逐轮剔除以限制临时数组。"""
        candidates = frac @ self.a.box.matrix
        cells = self._cells(frac)
        for offset in sorted(product((-1, 0, 1), repeat=3), key=lambda s: sum(map(abs, s))):
            if not len(candidates):
                break
            keys = self._labels(cells + offset)
            begin = self.offsets[keys]
            size = self.offsets[keys + 1] - begin
            owners = np.repeat(np.arange(len(candidates)), size)
            indices = np.repeat(begin + size - size.cumsum(), size) + np.arange(len(owners))
            d = candidates[owners] - self.oxy[self.order[indices]]
            close = _squared_distances(self.a.box, d, self.cut) < self.cut**2
            ok = np.ones(len(candidates), dtype=bool)
            ok[owners[close]] = False
            candidates, cells = candidates[ok], cells[ok]
        return candidates

    def _generate(self):
        rng = np.random.default_rng(self.cfg["water_seed"])
        remaining = self.cfg["search_points"]
        while remaining:
            n = min(remaining, 8192)
            remaining -= n
            for point in self.free(rng.random((n, 3))):
                if not far(self.a.box, point, self.solute, self.cfg["bulk_solute_A"]):
                    continue
                if not far(self.a.box, point, self.a.xyz[self.ions], self.cfg["bulk_ion_A"]):
                    continue
                yield point

    def available(self):
        yield from self.cache
        for point in self.stream:
            self.cache.append(point)
            yield point

    def choices(self, b, placed, conflicts):
        # 先为每颗必须移动的水分配一个位置，再轮流提供备选。位置彼此兼容。
        groups = sorted(conflicts, key=lambda o: (conflicts[o][0]["severity"] != "BLOCK", o))
        sites = {o: [] for o in groups}
        if not groups:
            return sites
        order = iter(groups * self.cfg["choices"])
        o = next(order)
        occupied = []
        solute_b = heavy(b, placed.xyz)
        lookup = {int(ids[0] + 1): ids for ids in self.ids}
        for point in self.available():
            if not far(self.a.box, point, solute_b, self.cfg["bulk_solute_A"]):
                continue
            if occupied and not far(
                self.a.box, point, np.asarray(occupied), self.cfg["bulk_spacing_A"]
            ):
                continue
            water = oriented(self.a, self.ids, lookup[o], point, self.cfg)
            if water is None:
                continue
            sites[o].append(water.round(8).tolist())
            occupied.append(point)
            o = next(order, None)
            if o is None:
                break
        return sites


def heavy(system, xyz):
    return xyz[[x.idx for x in system.parm.atoms[: system.solute] if x.atomic_number > 1]]


def far(box, point, positions, cutoff):
    return not np.any(_squared_distances(box, positions - point, cutoff) < cutoff**2)


def _rigid_rotations(seed, n):
    q = np.random.default_rng(seed).normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    w, x, y, z = q.T
    return np.stack(
        [
            1 - 2 * (y * y + z * z),
            2 * (x * y - z * w),
            2 * (x * z + y * w),
            2 * (x * y + z * w),
            1 - 2 * (x * x + z * z),
            2 * (y * z - x * w),
            2 * (x * z - y * w),
            2 * (y * z + x * w),
            1 - 2 * (x * x + y * y),
        ],
        axis=1,
    ).reshape(-1, 3, 3)


def neighbors(a, ids, point, cfg):
    # O–H 最大长度 1.2 Å。把邻水完整还原到目标位置附近，避免跨盒时拆散分子。
    cutoff = max(6.0, cfg["bulk_hydrogen_A"] + 2.4, cfg["bulk_oxygen_A"])
    require(cutoff < a.box.cell.fast_radius, "移水邻域超过半盒高")
    oxy = a.xyz[ids[:, 0]]
    group = ids[_squared_distances(a.box, oxy - point, cutoff) <= cutoff**2]
    near = a.xyz[group]
    return point + a.box.delta(near[:, :1] - point) + a.box.delta(near - near[:, :1])


def oriented(a, ids, original, point, cfg):
    """保留原始 O–H 长度和 H–O–H 角，在无短接触的取向中优先较低的局部水间静电。"""
    vectors = a.box.delta(a.xyz[original] - a.xyz[original[0]])
    rotations = _rigid_rotations([cfg["water_seed"], int(original[0])], cfg["orientations"])
    trials = point + vectors @ rotations
    near = neighbors(a, ids, point, cfg)
    if not len(near):
        return trials[0]
    distances = np.linalg.norm(trials[:, :, None, None, :] - near[None, None, :, :, :], axis=-1)
    eligible = distances.min(axis=(1, 2, 3)) >= cfg["bulk_hydrogen_A"]
    if not eligible.any():
        return None
    q = np.asarray([a.parm.atoms[i].charge for i in original])
    scores = np.einsum("i,kilj,j->k", q, 1 / np.maximum(distances[eligible], 1e-8), q)
    return trials[eligible][scores.argmin()]


def verify_site(a, ids, original, xyz, solutes, ion_xyz, others, cfg):
    """构建前独立核验所选位置与刚体几何，不信任用户手填的坐标或单纯的距离摘要。"""
    require(xyz.shape == (3, 3) and np.isfinite(xyz).all(), "移水坐标无效")
    original_vectors = a.box.delta(a.xyz[original] - a.xyz[original[0]])
    vectors = xyz - xyz[0]
    require(
        np.allclose(vectors @ vectors.T, original_vectors @ original_vectors.T, atol=2e-6, rtol=0),
        "移水改变了 O–H 键长或水角",
    )
    require(far(a.box, xyz[0], solutes, cfg["bulk_solute_A"]), "目标水位靠近 A/B 蛋白")
    require(far(a.box, xyz[0], ion_xyz, cfg["bulk_ion_A"]), "目标水位靠近离子")
    require(far(a.box, xyz[0], a.xyz[ids[:, 0]], cfg["bulk_oxygen_A"]), "目标位置已被水占据")
    if others:
        require(
            far(a.box, xyz[0], np.asarray(others)[:, 0], cfg["bulk_spacing_A"]),
            "移入的水分子之间过近",
        )
        require(
            far(a.box, xyz[:, None], np.concatenate(others), cfg["bulk_hydrogen_A"]),
            "移入水之间存在氢短接触",
        )
    near = neighbors(a, ids, xyz[0], cfg)
    require(
        np.all(np.linalg.norm(xyz[:, None, None] - near[None], axis=-1) >= cfg["bulk_hydrogen_A"]),
        "移水与邻水存在氢短接触",
    )
