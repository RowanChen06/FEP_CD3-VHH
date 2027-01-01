"""为普通 Na⁺/Cl⁻ 在周期体相中寻找空隙。只接受周围已有合理水合几何的位置。
不交换水，不删除原子。目标水合壳仅作初始几何筛查。实际弛豫由第 11 步负责。
"""

from dataclasses import replace

import numpy as np
from fep_common import require

from .ion_pairs import _squared_distances, ions
from .ion_review import fingerprint
from .solvent_ions import contacts
from .validation import lj_coefficients
from .water_apply import with_coordinates
from .water_contacts import inventory
from .water_sites import Cavities, far, heavy


def hydration(a, ids, index, point, cfg):
    """独立核查最近 O、H、第一层水数、取向与离子–水氧排斥。候选位置四舍五入后再测。"""
    sp = "na" if a.parm.atoms[index].atomic_number == 11 else "cl"
    radius = cfg[f"salt_{sp}_shell_A"]
    # 包含有可能使最近水氢越界的全部水分子，支持跨盒的完整三点水。
    cut = max(radius, cfg[f"salt_{sp}_min_h_A"] + 1.2)
    ds = _squared_distances(a.box, a.xyz[ids[:, 0]] - point, cut)
    shell = ds <= radius**2
    count = int(shell.sum())
    if not cfg["salt_min_waters"] <= count <= cfg["salt_max_waters"]:
        return None
    distance = float(np.sqrt(ds.min()))
    if not cfg[f"salt_{sp}_min_o_A"] <= distance <= cfg[f"salt_{sp}_nearest_o_A"]:
        return None
    near = ds <= cut**2
    hs = _squared_distances(a.box, a.xyz[ids[near, 1:]] - point, cut + 1.2)
    if hs.min() < cfg[f"salt_{sp}_min_h_A"] ** 2:
        return None
    facing = hs[shell[near]].min(axis=1)
    oriented = int(np.sum(facing > ds[shell] if sp == "na" else facing < ds[shell]))
    if oriented < cfg["salt_oriented_waters"]:
        return None
    types = a.parm.parm_data["ATOM_TYPE_INDEX"]
    c12, c6 = lj_coefficients(a.parm, (types[index] - 1, types[ids[0, 0]] - 1))
    repulsion = c12 / distance**12 - c6 / distance**6
    if not np.isfinite(repulsion) or repulsion >= cfg["salt_lj_review_kcal"]:
        return None
    return dict(
        xyz_A=point.tolist(),
        nearest_o_A=round(distance, 6),
        shell_min_h_A=round(float(np.sqrt(hs.min())), 6),
        waters=count,
        oriented=oriented,
    )


def solutes(a, b, placed):
    return np.concatenate((heavy(a, a.xyz), heavy(b, placed.xyz)))


class Bulk:
    """同一 A 按离子种类各生成一条确定性候选序列。每个子代从头筛选，预算不共享。"""

    def __init__(self, a, cfg):
        self.a, self.cfg = a, cfg
        self.waters = inventory(a)
        self.streams, self.cache = {}, {}

    def _points(self, index, sp):
        cfg = self.cfg
        limits = dict(
            cfg,
            bulk_oxygen_A=cfg[f"salt_{sp}_min_o_A"],
            bulk_solute_A=cfg["salt_solute_A"],
            bulk_ion_A=cfg["salt_ion_A"],
            search_points=cfg["salt_search_points"],
            water_seed=cfg["salt_seed"],
        )
        # 只复用周期分箱和空隙初筛。这里不检查突变–水重叠、不生成移水建议。
        for point in Cavities(self.a, self.waters, limits).available():
            location = point.round(8)
            candidate = hydration(self.a, self.waters, index, location, cfg)
            if candidate:
                yield candidate

    def _available(self, index, sp):
        if sp not in self.streams:
            self.streams[sp] = self._points(index, sp)
            self.cache[sp] = []
        yield from self.cache[sp]
        for site in self.streams[sp]:
            self.cache[sp].append(site)
            yield site

    def choices(self, groups, solute, stats):
        """每颗先分配一个安全位置，再提供备选。所有备选互斥留距，不依赖并发顺序。"""
        a, cfg = self.a, self.cfg
        points = []
        sites = {n: [] for n in groups}
        eligible = sorted(
            (n for n in groups if not stats[n]["protected"]),
            key=lambda n: (groups[n][0]["severity"] != "BLOCK", n),
        )
        sources = {}
        ion_xyz = a.xyz[np.concatenate(ions(a, cfg))]
        for n in eligible * cfg["salt_choices"]:
            sp = "na" if groups[n][0]["species"] == "Na+" else "cl"
            if sp not in sources:
                sources[sp] = self._available(n - 1, sp)
            for site in sources[sp]:
                point = np.array(site["xyz_A"])
                if not far(a.box, point, solute, cfg["salt_solute_A"]):
                    continue
                if not far(a.box, point, ion_xyz, cfg["salt_ion_A"]):
                    continue
                if points and not far(a.box, point, np.asarray(points), cfg["salt_spacing_A"]):
                    continue
                sites[n].append(
                    dict(
                        site,
                        solute_A=round(a.box.minimum(point, solute), 6),
                        ion_A=round(a.box.minimum(point, ion_xyz), 6),
                    )
                )
                points.append(point)
                break
        return sites


def apply(a, b, placed, cfg, approval, *, materialize=False):
    """只在本转换副本中回放已确认的离子。建议、构建和第 11 步共用同一几何核验。"""
    require(approval and approval.get("source_id"), "缺少普通离子人工确认")
    groups = contacts(a, b, placed, cfg)
    decisions = approval["decisions"]
    require(
        [d["atom"] for d in decisions] == list(groups)
        and bool(approval["clearance"]) == (not groups),
        "普通离子冲突清单与实际结构不一致",
    )
    audit = dict(review_id=fingerprint(approval), moves=[], kept=[])
    if not groups:
        return a, audit
    xyz = a.xyz.copy()
    ids = inventory(a)
    solute = solutes(a, b, placed)
    ion_xyz = a.xyz[np.concatenate(ions(a, cfg))]
    points = []
    for decision in decisions:
        n = decision["atom"]
        hits = groups[n]
        require(
            decision["decision_id"]
            and decision["contact_id"] == fingerprint(hits)
            and decision["species"] == hits[0]["species"]
            and decision["severity"] == hits[0]["severity"],
            f"普通离子 {n} 类型或接触与确认明细不一致",
        )
        if decision["action"] == "KEEP":
            require(all(r["severity"] == "REVIEW" for r in hits), "不能保留 BLOCK 普通离子")
            audit["kept"].append(n)
            continue
        require(
            decision["action"] == "MOVE" and not decision["protected"] and decision["site"] > 0,
            f"普通离子 {n} 受保护或未指定合法位置",
        )
        site = decision["destination"]
        point = np.asarray(site["xyz_A"], dtype=float)
        require(point.shape == (3,) and np.isfinite(point).all(), "普通离子目标坐标无效")
        require(
            far(a.box, point, solute, cfg["salt_solute_A"])
            and far(a.box, point, ion_xyz, cfg["salt_ion_A"])
            and (not points or far(a.box, point, np.array(points), cfg["salt_spacing_A"])),
            "普通离子目标过于靠近蛋白、其他离子或已选位置",
        )
        info = hydration(a, ids, n - 1, point, cfg)
        require(
            info
            and dict(
                info,
                solute_A=round(a.box.minimum(point, solute), 6),
                ion_A=round(a.box.minimum(point, ion_xyz), 6),
            )
            == site,
            "普通离子目标的水合几何或距离与候选不符",
        )
        xyz[n - 1] = point
        points.append(point)
        audit["moves"].append(
            dict(
                atom=n,
                species=decision["species"],
                site=decision["site"],
                old=a.xyz[n - 1].tolist(),
                new=point.tolist(),
            )
        )
    if not points:
        return a, audit
    moved = with_coordinates(a, xyz) if materialize else replace(a, xyz=xyz)
    require(
        contacts(moved, b, placed, cfg) == {n: groups[n] for n in audit["kept"]},
        "移至体相后仍有未获批准的离子接触",
    )
    return moved, audit


def check_after_water(a, approval, cfg):
    """在移水结束后再验证新离子的水合壳，防止两个单独有效的决定叠加后失效。"""
    moved = [d for d in approval["decisions"] if d["action"] == "MOVE"]
    if not moved:
        return
    ids = inventory(a)
    for d in moved:
        pos = a.xyz[d["atom"] - 1]
        measurement = hydration(a, ids, d["atom"] - 1, pos, cfg)
        require(
            measurement and all(d["destination"][k] == v for k, v in measurement.items()),
            "移水后普通离子的位置或水合壳发生变化",
        )


def map_moves(rows, audit):
    """标注已移普通离子的共享原子编号。禁止误用为补偿离子。"""
    lookup = {m["atom"]: m for m in audit["moves"]}
    for row in rows:
        if row["source_a_atom"] not in lookup or row["role"] == "b_paired":
            continue
        move = lookup.pop(row["source_a_atom"])
        require(
            row["role"] == "shared"
            and row["lambda0_atom"] == move["atom"]
            and row["lambda1_atom"]
            and row["hybrid_resname"].upper() == move["species"].upper(),
            "普通离子必须为两端共享，不能去耦",
        )
        row["coordinate_source"] = "A_solvent_ion_relocated"
        move["hybrid_atom"] = row["hybrid_atom"]
    require(not lookup, "混合体系缺少已移动的普通离子")
