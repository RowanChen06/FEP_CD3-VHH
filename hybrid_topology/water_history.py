"""复用第 8 步已选 A 端全水末段，区分原水驻留、换水后仍被占据的位点及跨链水桥。

每颗候选水仅统计一次。逐帧在临近残基的 N–CA–C 坐标系重定位水位。氢键采用
几何筛查，包含蛋白 N/O/S 供氢以及水向蛋白 O/S 或无氢中性组氨酸环 N 供氢。
"""

from collections import Counter
from dataclasses import replace
from math import cos, radians

import numpy as np
from fep_common import require

from .geometry import frame, names
from .ion_pairs import _squared_distances, ions


def _angle(box, donor, hydrogen, acceptor, limit):
    u, v = box.delta([donor - hydrogen, acceptor - hydrogen])
    scale = np.linalg.norm(u) * np.linalg.norm(v)
    return scale > 1e-8 and np.dot(u, v) <= limit * scale


class History:
    def __init__(self, a, waters, requested, metadata, cfg):
        self.a, self.water, self.cfg = a, waters, cfg
        self.counts = {o: Counter() for o in requested}
        self.frames = 0
        self.cosine = cos(radians(cfg["hbond_angle_deg"]))
        self.ions = np.concatenate(ions(a, cfg))
        self.chains = [r["pdb_chain"] for r in metadata]
        require(len(self.chains) == a.residues, "残基映射与水桥分析不一致")
        self.polar = np.asarray(
            [x.idx for x in a.parm.atoms[: a.solute] if x.atomic_number in (7, 8, 16)], dtype=int
        )
        self.sites = {}
        self.last_flags = {}
        self.lookup = {int(row[0] + 1): row for row in waters}
        # 锚点只由 A 端决定，不受同批次还选择哪些转换影响。
        anchors = [x for x in a.parm.atoms[: a.solute] if x.name == "CA" and x.atomic_number == 6]
        require(anchors, "缺少水位配准所需 Cα")
        ca = np.asarray([x.idx for x in anchors])
        for o in requested:
            point = a.xyz[o - 1]
            nearest = np.linalg.norm(a.box.delta(a.xyz[ca] - point), axis=1).argmin()
            atoms = names(anchors[nearest].residue)
            center, basis = frame(a, atoms, False)
            self.sites[o] = (atoms, a.box.delta(point - center) @ basis)
            self.last_flags[o] = self.network(a.xyz, a.box, self.lookup[o])

    def network(self, xyz, box, ids):
        point = xyz[ids[0]]
        features = set()
        near = self.cfg["water_ion_A"]
        if np.any(_squared_distances(box, xyz[self.ions] - point, near) <= near**2):
            features.add("ION_SHELL")
        cutoff = self.cfg["hbond_A"]
        partners = set()
        chains = set()
        ds = _squared_distances(box, xyz[self.polar] - point, cutoff)
        for i in self.polar[ds <= cutoff**2]:
            atom = self.a.parm.atoms[i]
            hydrogens = [h.idx for h in atom.bond_partners if h.atomic_number == 1]
            donor = any(_angle(box, xyz[i], xyz[h], point, self.cosine) for h in hydrogens)
            accepts = atom.atomic_number in (8, 16) or (
                atom.residue.name in ("HID", "HIE")
                and atom.name in ("ND1", "NE2")
                and not hydrogens
            )
            if donor or (
                accepts and any(_angle(box, point, xyz[h], xyz[i], self.cosine) for h in ids[1:])
            ):
                partners.add(atom.residue.idx)
                chains.add(self.chains[atom.residue.idx])
        if partners:
            features.add("HBOND")
        if len(partners) >= 2:
            features.add("WATER_BRIDGE")
        if "H" in chains and len(chains) > 1:
            features.add("INTERFACE_BRIDGE")
        return features

    def observe(self, xyz, box):
        self.frames += 1
        system = replace(self.a, xyz=xyz, box=box)
        oxygens = xyz[self.water[:, 0]]
        radius = self.cfg["site_radius_A"]
        for o, (anchors, local) in self.sites.items():
            center, basis = frame(system, anchors, False)
            distances = _squared_distances(box, oxygens - (center + local @ basis.T), radius)
            count = self.counts[o]
            flags = self.network(xyz, box, self.lookup[o])
            count.update(flags)
            occupants = self.water[distances <= radius**2]
            if len(occupants):
                count["occupied"] += 1
                if o - 1 in occupants[:, 0]:
                    count["resident"] += 1
                for ids in occupants:
                    here = flags if ids[0] == o - 1 else self.network(xyz, box, ids)
                    if "INTERFACE_BRIDGE" in here:
                        count["site_bridge"] += 1
                        break

    def result(self, oxygen, last=None):
        require(self.frames >= self.cfg["min_frames"], "水位分析帧数不足")
        count = self.counts[oxygen]
        # 历史分数来自原始 NPT。末态标签按本支已确认的离子位置单独计算。
        if last is None:
            last = self.last_flags[oxygen]
        keys = (
            "resident",
            "occupied",
            "HBOND",
            "WATER_BRIDGE",
            "INTERFACE_BRIDGE",
            "ION_SHELL",
            "site_bridge",
        )
        fractions = {k.lower(): round(count[k] / self.frames, 6) for k in keys}
        flags = {
            k
            for k in keys
            if k != "occupied" and count[k] / self.frames >= self.cfg["persistent_fraction"]
        }
        if count["occupied"] / self.frames >= self.cfg["occupied_fraction"]:
            flags.add("OCCUPIED_SITE")
        flags.update(last - {"HBOND"})
        return dict(
            frames=self.frames,
            last="|".join(sorted(last)),
            protected="|".join(sorted(flags)),
            **fractions,
        )
