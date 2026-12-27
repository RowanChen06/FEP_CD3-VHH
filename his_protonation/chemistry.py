"""逐个残基核对 PDB、PROPKA 和 Reduce 的证据，生成供人工复核的组氨酸建议。

只用 PROPKA 估计带正电的倾向。中性互变异构体由 Reduce 的环氢位置判断。
邻近极性原子和候选氢键供人核查，既不重新打分，也不改动输入结构。
"""

import math
import re
from dataclasses import dataclass

STATES = frozenset({"HID", "HIE", "HIP"})
NEUTRAL = {"HID", "HIE"}
RING = {"CG", "ND1", "CD2", "CE1", "NE2"}


@dataclass(frozen=True)
class Atom:
    element: str
    xyz: tuple


def parse_pdb(text, *, reduced=False):
    """读取单模型、无备选构象且已明确编号的蛋白质。拒绝有歧义的位点。"""
    residues = {}
    models = 0
    for line in text.splitlines():
        kind = line[:6].strip()
        if kind == "MODEL":
            models += 1
        if kind not in {"ATOM", "HETATM"}:
            continue
        if len(line) < 54 or line[16].strip() or line[26].strip() or not line[21].isalnum():
            raise ValueError(f"须先统一链、插入码和备选构象：{line[:27]}")
        site = (line[21], int(line[22:26]))
        name, atom = line[17:20].strip(), line[12:16].strip()
        if name in STATES or name in {"HSD", "HSE", "HSP"}:
            raise ValueError(f"{site} 应提供未指定质子化的 HIS")
        xyz = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
        element = line[76:78].strip().upper() or atom.lstrip("0123456789")[:1].upper()
        if not reduced and element in {"H", "D"}:
            raise ValueError(f"输入应为未加氢 PDB，发现 {site} {atom}")
        original, atoms = residues.setdefault(site, (name, {}))
        if original != name or not atom or atom in atoms or not all(map(math.isfinite, xyz)):
            raise ValueError(f"残基或原子记录不唯一或坐标无效：{site} {atom}")
        atoms[atom] = Atom(element, xyz)
    if models > 1 or not residues:
        raise ValueError("仅支持非空单模型 PDB")
    for site, (name, atoms) in residues.items():
        if name == "HIS" and not RING.issubset(atoms):
            raise ValueError(f"{site} HIS 缺少咪唑环原子：{sorted(RING - atoms.keys())}")
    return residues


def histidines(residues):
    return {site: atoms for site, (name, atoms) in residues.items() if name == "HIS"}


def parse_propka(text, expected):
    """只取 PROPKA 3 的摘要区，避免把前文相互作用项误当成 pKa。"""
    marker = "SUMMARY OF THIS PREDICTION"
    if text.count(marker) != 1:
        raise ValueError("PROPKA 摘要缺失或不唯一")
    details, summary = text.split(marker, 1)
    # PROPKA 3 的非共价耦合星号通常只出现在前面的分项区，pKa 数值仍只读摘要。
    starred = {
        (chain, int(number))
        for number, chain in re.findall(
            r"^\s*HIS\s*(-?\d+)\s+([A-Za-z0-9])\s+[+-]?\d+(?:\.\d+)?\*", details, re.MULTILINE
        )
    }
    result = {}
    for line in summary.splitlines():
        if not line.lstrip().startswith("HIS"):
            continue
        match = re.match(r"^\s*HIS\s*(-?\d+)\s+([A-Za-z0-9])\s+([+-]?\d+(?:\.\d+)?)(\*?)(?=\s|$)", line)
        if not match:
            raise ValueError(f"无法解析 HIS pKa：{line}")
        number, chain, value, star = match.groups()
        site = (chain, int(number))
        pka = float(value)
        if site in result or not math.isfinite(pka) or abs(pka) >= 99.99:
            raise ValueError(f"PROPKA 位点重复或 pKa 无效：{site}")
        result[site] = (pka, bool(star or site in starred or "coupl" in line.lower()))
    if result.keys() != set(expected):
        raise ValueError(f"PROPKA 与输入 HIS 不匹配：{sorted(result.keys() ^ set(expected))}")
    return result


def ring_state(atoms):
    """只由环氢决定 Reduce 的输出状态，不用骨架 H 或碳上的 HD2/HE1。"""
    present = []
    for h, n in (("HD1", "ND1"), ("HE2", "NE2")):
        if h in atoms:
            d = math.dist(atoms[h].xyz, atoms[n].xyz)
            if atoms[h].element not in {"H", "D"} or not 0.6 <= d <= 1.3:
                raise ValueError(f"Reduce 的 {n}–{h} 距离或元素异常")
            present.append(h)
    return {("HD1",): "HID", ("HE2",): "HIE", ("HD1", "HE2"): "HIP"}.get(tuple(present), "")


def hbond_angle(donor, hydrogen, acceptor):
    """候选氢键的 D–H···A 角。"""
    a = math.dist(donor.xyz, hydrogen.xyz)
    b = math.dist(hydrogen.xyz, acceptor.xyz)
    c = math.dist(donor.xyz, acceptor.xyz)
    if a < 0.6 or a > 1.3 or b < 0.5 or b > 2.6:
        return 0
    cos = (a * a + b * b - c * c) / (2 * a * b)
    return math.degrees(math.acos(max(-1, min(1, cos))))


def contacts(residues, site, nitrogen):
    """列出 3.5 Å 内的 N/O/S，标注几何相容的供受方向，不把近邻等同于氢键。"""
    ring = residues[site][1]
    n = ring[nitrogen]
    h = ring.get({"ND1": "HD1", "NE2": "HE2"}[nitrogen])
    nearby = []
    for other, (name, atoms) in residues.items():
        if other == site:
            continue
        for atom, partner in atoms.items():
            if partner.element not in {"N", "O", "S"}:
                continue
            distance = math.dist(n.xyz, partner.xyz)
            if distance > 3.5:
                continue
            label = f"{other[0]}:{name}{other[1]}.{atom} {distance:.2f}A"
            if h is not None:
                angle = hbond_angle(n, h, partner)
                direction = "donor?"
            else:
                angle = max(
                    (hbond_angle(partner, x, n) for x in atoms.values() if x.element in {"H", "D"}),
                    default=0,
                )
                direction = "acceptor?"
            if angle >= 135:
                label += f" {direction} {angle:.0f}deg"
            nearby.append((distance, label, other, atom))
    return sorted(nearby)


def analyze(original, propka_text, reduce_text, ph):
    """按链和编号逐一匹配两种外部证据。返回列表只含屏幕与表格需要的标量。"""
    sites = histidines(original)
    pka_values = parse_propka(propka_text, sites)
    reduced = parse_pdb(reduce_text, reduced=True)
    if set(histidines(reduced)) != set(sites):
        raise ValueError("Reduce 与输入 HIS 列表不一致")
    for site, (name, atoms) in original.items():
        if (
            site not in reduced
            or name != reduced[site][0]
            or not atoms.keys() <= reduced[site][1].keys()
        ):
            raise ValueError(f"Reduce 缺少原始重原子或残基：{site}")
    rows = []
    for site, ring in sites.items():
        atoms = reduced[site][1]
        pka, coupled = pka_values[site]
        state = ring_state(atoms)
        flags = []
        if coupled:
            flags.append("PROPKA_COUPLED")
        if not state:
            flags.append("NO_RING_H")
        flipped = any(math.dist(ring[n].xyz, atoms[n].xyz) > 0.25 for n in RING)
        if flipped:
            flags.append("REDUCE_RING_MOVED")
        contact_fields = {}
        for nitrogen in ("ND1", "NE2"):
            near = contacts(reduced, site, nitrogen)
            contact_fields[f"{nitrogen}_contacts"] = " | ".join(item[1] for item in near)
            for _, _, other, atom in near:
                before = original.get(other, ("", {}))[1].get(atom)
                if before is None or math.dist(before.xyz, reduced[other][1][atom].xyz) > 0.25:
                    flags.append("REDUCE_NEIGHBOR_MOVED")
                    break
        delta = round(pka - ph, 8)
        if abs(delta) < 1:
            flags.append("NEAR_PH")
        # 中间区只给出偏好方向，不把 pKa 的有限精度解释成确定的电荷。
        if delta > 0:
            candidate = "HIP"
        elif delta < 0 and state in NEUTRAL:
            candidate = state
        else:
            candidate = ""
        if (state == "HIP" and delta < 0) or (state in NEUTRAL and delta > 0):
            flags.append("CHARGE_DISAGREEMENT")
        if delta >= 0 or state == "HIP":
            flags.append("CHECK_NET_CHARGE")
        if coupled or flipped or not state or "REDUCE_NEIGHBOR_MOVED" in flags:
            candidate = ""
        rows.append(
            dict(
                chain=site[0],
                pdb_resseq=str(site[1]),
                pka=f"{pka:.2f}",
                hip_fraction=f"{1 / (1 + 10**-delta):.5f}",
                reduce_state=state,
                suggested_state=candidate,
                flags="|".join(dict.fromkeys(flags)),
                **contact_fields,
            )
        )
    return rows
