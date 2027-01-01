"""普通溶剂离子检查。A 的 Na⁺/Cl⁻ 分别对照 A 蛋白和已确认的 B 投影，包含氢和联动邻居。
稳定性只从真实 A 轨迹统计，区分同一离子、同种离子换位和稳定异号离子对。
"""

import math
from dataclasses import replace

import numpy as np
from fep_common import require

from .geometry import frame, names
from .ion_pairs import _squared_distances, ions
from .validation import lj_coefficients


def _cross(parm, atom, other, source):
    """优先用物理拓扑交叉项。无该种盐时用标准 Amber 合并规则，上游已排除 NBFIX。"""
    if other is None:
        eps = math.sqrt(atom.epsilon * source.epsilon)
        r6 = (atom.rmin + source.rmin) ** 6
        coeff = eps * r6**2, 2 * eps * r6
    else:
        types = parm.parm_data["ATOM_TYPE_INDEX"]
        coeff = lj_coefficients(parm, (types[atom.idx] - 1, types[other.idx] - 1))
    require(all(math.isfinite(x) and x >= 0 for x in coeff), "普通离子接触的 LJ 系数异常")
    return coeff


def contacts(a, b, placed, cfg):
    """返回按 A 拓扑编号（从 1 起）分组的全部短接触和单对 LJ 提示。"""
    groups = {}
    for sp, left, right in zip(("na", "cl"), ions(a, cfg), ions(b, cfg), strict=True):
        if not len(left):
            continue
        original = a.parm.atoms[left[0]]
        other = b.parm.atoms[right[0]] if len(right) else None
        for model, indices in ((a, left), (b, right)):
            types = model.parm.parm_data["ATOM_TYPE_INDEX"]
            require(len({types[i] for i in indices}) <= 1, "同种普通离子具有不同类型")
        if other is not None:
            require(
                np.allclose(
                    [original.epsilon, original.rmin],
                    [other.epsilon, other.rmin],
                    atol=1e-8,
                    rtol=1e-7,
                ),
                "A/B 的普通离子 LJ 参数不一致",
            )
        for end, model, xyz, changed, ion in (
            ("A", a, a.xyz, placed.changed_a | placed.neighbor_a, original),
            ("B", b, placed.xyz, placed.changed_b | placed.neighbor_b, other),
        ):
            for i in sorted(changed):
                atom = model.parm.atoms[i]
                hydrogen = atom.atomic_number == 1
                hard = cfg["salt_hard_h_A" if hydrogen else f"salt_{sp}_heavy_A"]
                review = cfg["salt_review_h_A"] if hydrogen else hard
                c12, c6 = _cross(model.parm, atom, ion, original)
                # 排斥项上界作初筛，不截掉任何达到 LJ 复核值的原子对。
                cutoff = max(review, (c12 / cfg["salt_lj_review_kcal"]) ** (1 / 12))
                squared = _squared_distances(a.box, a.xyz[left] - xyz[i], cutoff)
                for j in np.flatnonzero(squared <= cutoff**2):
                    d = math.sqrt(squared[j])
                    inv = max(d, 1e-6) ** -6
                    lj = inv * (c12 * inv - c6)
                    if d >= review and lj < cfg["salt_lj_review_kcal"]:
                        continue
                    block = d < hard or lj >= cfg["salt_lj_block_kcal"]
                    number = int(left[j]) + 1
                    groups.setdefault(number, []).append(
                        dict(
                            ion=number,
                            species="Na+" if sp == "na" else "Cl-",
                            endpoint=end,
                            residue=atom.residue.idx + 1,
                            resname=atom.residue.name,
                            atom=i + 1,
                            atom_name=atom.name,
                            distance_A=round(d, 6),
                            lj_kcal=round(float(lj), 6),
                            severity="BLOCK" if block else "REVIEW",
                            cause=("HYDROGEN" if hydrogen else "DISTANCE") if d < review else "LJ",
                        )
                    )
    return {
        n: sorted(rows, key=lambda r: (r["severity"], r["distance_A"], r["endpoint"], r["atom"]))
        for n, rows in sorted(groups.items())
    }


class History:
    """同一 A 端所有比较的离子一次扫描。记录接触同一重原子的频率和最长连续跨度。"""

    def __init__(self, a, requested, cfg):
        self.a, self.cfg = a, cfg
        self.frames = 0
        self.anchors, self.ligands, self.species = {}, {}, {}
        protein = a.parm.atoms[: a.solute]
        self.heavy = np.array([x.idx for x in protein if x.atomic_number > 1], dtype=int)
        ca = np.array(
            [x.idx for x in protein if x.atomic_number == 6 and x.name == "CA"], dtype=int
        )
        require(ca.size > 0, "普通离子位点配准缺少 Cα")
        na, cl = ions(a, cfg)
        for n in sorted(requested):
            idx = n - 1
            sodium = idx in na
            require(sodium or idx in cl, "复核对象不是 A 端单原子盐离子")
            self.species[n] = na if sodium else cl
            point = a.xyz[idx]
            nearest = ca[np.linalg.norm(a.box.delta(a.xyz[ca] - point), axis=1).argmin()]
            anchor = names(protein[nearest].residue)
            center, axes = frame(a, anchor, False)
            self.anchors[n] = anchor, a.box.delta(point - center) @ axes
            cutoff = cfg["salt_na_ligand_A" if sodium else "salt_cl_ligand_A"]
            nearby = _squared_distances(a.box, a.xyz[self.heavy] - point, cutoff) <= cutoff**2
            self.ligands[n] = [
                int(i + 1)
                for i in self.heavy[nearby]
                if (
                    protein[i].atomic_number in (8, 16)
                    if sodium
                    else protein[i].atomic_number in (7, 8, 16)
                    and any(x.atomic_number == 1 for x in protein[i].bond_partners)
                )
            ]
        self.ids = np.array(sorted(requested), dtype=int)
        # 末三列分别为同一离子驻留、任意同种离子占位、同一离子接触任一蛋白原子。
        shape = (len(self.ids), len(self.heavy) + 3)
        self.count = np.zeros(shape, dtype=np.int64)
        self.run = np.zeros_like(self.count)
        self.longest = np.zeros_like(self.count)

    def observe(self, xyz, box):
        self.frames += 1
        model = replace(self.a, xyz=xyz, box=box)
        cutoff, radius = self.cfg["salt_protein_A"], self.cfg["salt_site_radius_A"]
        hits = np.zeros_like(self.count, dtype=bool)
        for j, n in enumerate(self.ids):
            point = xyz[n - 1]
            hits[j, :-3] = _squared_distances(box, xyz[self.heavy] - point, cutoff) <= cutoff**2
            anchor, local = self.anchors[n]
            center, axes = frame(model, anchor, False)
            site = center + local @ axes.T
            distances = _squared_distances(box, xyz[self.species[n]] - site, radius)
            hits[j, -3] = _squared_distances(box, point - site, radius) <= radius**2
            hits[j, -2] = np.any(distances <= radius**2)
            hits[j, -1] = hits[j, :-3].any()
        self.count += hits
        self.run = np.where(hits, self.run + 1, 0)
        np.maximum(self.longest, self.run, out=self.longest)

    def result(self, n, pair):
        size = self.frames
        require(size == pair["frames"] and size >= self.cfg["min_frames"], "普通离子轨迹证据不完整")
        dt = (pair["last_ps"] - pair["first_ps"]) / (size - 1)
        require(dt > 0, "普通离子轨迹时间无效")
        index = np.searchsorted(self.ids, n)
        require(index < len(self.ids) and self.ids[index] == n, "缺少普通离子轨迹统计")
        fractions = self.count[index] / size
        spans = np.maximum(self.longest[index] - 1, 0) * dt
        protect = []
        for reason, sl in (("PROTEIN", slice(None, -3)), ("RESIDENT", -3), ("OCCUPIED_SITE", -2)):
            if (
                fractions[sl].max() >= self.cfg["stable_fraction"]
                or spans[sl].max() + 1e-8 >= self.cfg["stable_span_ps"]
            ):
                protect.append(reason)
        if pair["stable_partners"]:
            protect.append("STABLE_PAIR")
        if len(self.ligands[n]) >= self.cfg["salt_ligands"]:
            protect.append("MULTIDENTATE")
        freq = fractions[:-3].argmax()
        longest = spans[:-3].argmax()
        return dict(
            frames=size,
            first_ps=pair["first_ps"],
            last_ps=pair["last_ps"],
            resident=round(float(fractions[-3]), 8),
            resident_ps=round(float(spans[-3]), 6),
            occupied=round(float(fractions[-2]), 8),
            occupied_ps=round(float(spans[-2]), 6),
            protein_fraction=round(float(fractions[-1]), 8),
            partner_fraction=round(float(fractions[freq]), 8),
            partner_atom=int(self.heavy[freq] + 1) if fractions[freq] else "",
            partner_span_ps=round(float(spans[longest]), 6),
            span_atom=int(self.heavy[longest] + 1) if spans[longest] else "",
            stable_partners=pair["stable_partners"],
            pair_fraction=pair["max_fraction"],
            pair_span_ps=pair["max_span_ps"],
            ligands=" ".join(map(str, self.ligands[n])),
            protected="|".join(protect),
        )
