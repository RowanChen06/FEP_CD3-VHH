"""第 10 步只读分析 A 端 NPT 末段。按原子编号跟踪每一对 Na⁺–Cl⁻，区分偶遇与持续接触。

一次扫描同时得到两种离子的统计，供同一 A 端的不同转换共用。逐帧使用实际晶胞，
只保留离子对计数和连续帧数。候选距离还要在 A 末态及移植后的 B 结构中分别满足要求。
"""

import math

import numpy as np
from fep_common import require

from md_workflow.config import dynamics
from md_workflow.trajectory import check_trajectory, reader

from .geometry import Box


def ions(a, cfg):
    """返回两组从 0 开始的原始拓扑索引。不能把损坏或未知的离子当成没有配对。"""
    groups = {11: [], 17: []}
    for atom in a.parm.atoms[a.solute :]:
        z = atom.atomic_number
        label = atom.residue.name.upper()
        if z not in groups and label not in {"NA+", "CL-"}:
            continue
        require(
            (z, label) in {(11, "NA+"), (17, "CL-")}
            and len(atom.residue.atoms) == 1
            and not atom.bonds
            and abs(atom.charge - (1 if z == 11 else -1)) < cfg["charge_tolerance_e"],
            f"A 端原子 {atom.idx + 1} 的离子模板、连接或电荷异常",
        )
        groups[z].append(atom.idx)
    return tuple(np.asarray(group, dtype=int) for group in groups.values())


def _values(dataset, key, selection):
    # SciPy 按需映射经典 NetCDF，离开文件前必须释放所有映射视图，异常路径同样如此。
    data = np.ma.asarray(dataset.variables[key][selection], dtype=float).copy()
    require(
        not np.ma.is_masked(data) and np.isfinite(data).all() and not np.any(np.abs(data) > 1e20),
        f"NPT 轨迹 {key} 含缺失或非有限值",
    )
    return np.asarray(data)


def _window(params, cfg):
    dt = params["dt_ps"] * params["ntwx"]
    duration = params["nstlim"] * params["dt_ps"]
    require(cfg["tail_ps"] <= duration + 1e-8, "所选 NPT 段时长不足，请核对 ion_pair.tail_ps")
    first = math.floor((duration - cfg["tail_ps"]) / dt + 1e-8)
    count = params["frames"] - first
    require(
        first >= 0
        and count >= cfg["min_frames"]
        and (count - 1) * dt + 1e-8 >= cfg["stable_span_ps"],
        "离子对分析帧数或可观测跨度不足，请核对 NPT 输出间隔和 ion_pair 参数",
    )
    return first, count, dt


def _summarize(indices, other, counts, longest, times, dt, cfg):
    """每个离子的占比最高伙伴和最长连续接触伙伴可能不同，分别记录。"""
    n = len(times)
    for idx, hits, runs in zip(indices, counts, longest, strict=True):
        spans = np.maximum(runs - 1, 0) * dt
        max_hits = int(hits.max(initial=0))
        max_run = int(runs.max(initial=0))
        stable = (hits / n >= cfg["stable_fraction"]) | (spans + 1e-8 >= cfg["stable_span_ps"])
        yield (
            int(idx + 1),
            dict(
                frames=n,
                first_ps=round(float(times[0]), 6),
                last_ps=round(float(times[-1]), 6),
                max_contact_frames=max_hits,
                max_fraction=round(max_hits / n, 8),
                fraction_partner=int(other[hits.argmax()] + 1) if max_hits else "",
                max_span_ps=round(max(0, max_run - 1) * dt, 6),
                span_partner=int(other[runs.argmax()] + 1) if max_run else "",
                stable_partners=" ".join(str(j + 1) for j in other[stable]),
            ),
        )


def _squared_distances(box, vectors, threshold):
    """只判断截断内距离。小于半盒高时，可能符合条件的像一定在最近整数平移中。"""
    if threshold < box.cell.fast_radius:
        frac = vectors @ box.inverse
        nearest = (frac - np.rint(frac)) @ box.matrix
    else:
        nearest = box.delta(vectors)
    return np.einsum("...i,...i->...", nearest, nearest)


def scan_pairs(a, path, cfg, *, params=None, observer=None, protein_and_ions=False):
    """在 (终点时间−tail_ps, 终点时间] 上逐帧统计，绝不按每帧最近的任意异号离子累加。"""
    if params is None:
        params = dynamics()["npt3"]
    first, count, dt = _window(params, cfg)
    check_trajectory(path, params, len(a.parm.atoms))
    na, cl = ions(a, cfg)
    indices = np.concatenate((na, cl))
    if observer is None:
        require(indices.size, "A 端没有 Na+ 或 Cl-")
        start, stop = int(indices.min()), int(indices.max()) + 1
    else:
        # 普通离子分析的原子编号保持不变，只读至最后一颗离子。水桥分析才需全水坐标。
        start = 0
        stop = max(a.solute, int(indices.max(initial=-1)) + 1) if protein_and_ions else len(a.xyz)
    counts = np.zeros((len(na), len(cl)), dtype=np.int64)
    current = np.zeros_like(counts)
    longest = np.zeros_like(counts)
    cutoff = cfg["contact_angstrom"]
    with reader()(path) as dataset:
        for key, unit in (
            ("coordinates", "angstrom"),
            ("cell_lengths", "angstrom"),
            ("cell_angles", "degree"),
            ("time", "picosecond"),
        ):
            units = getattr(dataset.variables[key], "units", "")
            if isinstance(units, bytes):
                units = units.decode("ascii")
            require(
                not units
                or units.strip().lower().rstrip("s") == unit
                or (key == "time" and units == "ps"),
                f"{path.name} 的 {key} 单位不符合 Amber 约定",
            )
        for key in ("cell_lengths", "cell_angles"):
            require(
                dataset.variables[key].shape == (params["frames"], 3), f"NPT 轨迹 {key} 维度无效"
            )
        times = _values(dataset, "time", slice(first, None))
        lengths = _values(dataset, "cell_lengths", slice(first, None))
        angles = _values(dataset, "cell_angles", slice(first, None))
        for k in range(count):
            frame = first + k
            box = Box([*lengths[k], *angles[k]])
            require(cutoff < box.cell.fast_radius, "离子对接触阈值超出晶胞安全距离")
            # Amber 的离子通常集中在相邻的溶剂残基中，按帧读取连续区间，避免逐原子随机 I/O。
            xyz = _values(
                dataset,
                "coordinates",
                (frame, slice(start, stop), slice(None)),
            )
            if observer is not None:
                observer(xyz, box)
            delta = xyz[na - start, None, :] - xyz[None, cl - start, :]
            contact = _squared_distances(box, delta, cutoff) <= cutoff**2 + 1e-10
            counts += contact
            current = np.where(contact, current + 1, 0)
            np.maximum(longest, current, out=longest)
        if params["nstlim"] % params["ntwx"] == 0:
            if observer is None:
                displacement = xyz[indices - start] - a.xyz[indices]
            else:
                displacement = xyz - a.xyz[:stop]
            require(
                np.allclose(box.values, a.box.values, rtol=1e-5, atol=1e-4)
                and _squared_distances(a.box, displacement, 0.01).max() <= 0.01**2,
                "同一时刻的 NPT 轨迹与重启文件的盒参数或轨迹原子坐标不一致",
            )
    stats = dict(_summarize(na, cl, counts, longest, times, dt, cfg))
    stats.update(_summarize(cl, na, counts.T, longest.T, times, dt, cfg))
    return stats


def _distances(a, b, placement, delta, cfg, selected=None):
    require(delta and cfg["mode"] == "coion", "当前转换不应选择补偿离子")
    na, cl = ions(a, cfg)
    pool, species = (na, "Na+") if delta > 0 else (cl, "Cl-")
    require(pool.size, f"A 端缺少 {species}，不能补偿电荷")
    heavy, sites = [], []
    for endpoint, xyz, changed in (
        (a, a.xyz, placement.changed_a),
        (b, placement.xyz, placement.changed_b),
    ):
        indices = [
            atom.idx for atom in endpoint.parm.atoms[: endpoint.solute] if atom.atomic_number > 1
        ]
        heavy.append(xyz[indices])
        sites.append(xyz[[i for i in indices if i in changed]])
    heavy, sites = np.concatenate(heavy), np.concatenate(sites)
    for index in pool:
        if selected is not None and index + 1 not in selected:
            continue
        pos = a.xyz[index]
        yield dict(
            atom=int(index + 1),
            species=species,
            charge_e=1 if delta > 0 else -1,
            solute_A=a.box.minimum(pos, heavy),
            site_A=a.box.minimum(pos, sites),
        )


def _conflicts(a, atoms, threshold):
    """同一转换中参与去耦的多个离子还需在末态保持间距。"""
    ids = list(atoms)
    xyz = a.xyz[np.asarray(ids, dtype=int) - 1]
    for i in range(len(ids) - 1):
        squared = _squared_distances(a.box, xyz[i + 1 :] - xyz[i], threshold)
        for offset in np.flatnonzero(squared < threshold**2):
            yield ids[i], ids[i + 1 + offset]


def candidates(a, b, placement, delta, cfg, stats):
    return rank(a, delta, cfg, stats, _distances(a, b, placement, delta, cfg))


def rank(a, delta, cfg, stats, distances, reserved=()):
    pool = []
    for ion in distances:
        ion.update(stats[ion["atom"]])
        flags = []
        if ion["atom"] in reserved:
            flags.append("SOLVENT_ION")
        if ion["solute_A"] < cfg["min_solute_angstrom"]:
            flags.append("NEAR_SOLUTE")
        if ion["site_A"] < cfg["min_site_angstrom"]:
            flags.append("NEAR_SITE")
        if ion["stable_partners"]:
            flags.append("STABLE_PAIR")
        ion.update(exclusion="|".join(flags), incompatible="")
        pool.append(ion)
    pool.sort(key=lambda r: (-r["solute_A"], -r["site_A"], r["atom"]))
    if abs(delta) > 1:
        conflicts = {row["atom"]: [] for row in pool if not row["exclusion"]}
        for i, j in _conflicts(a, conflicts, cfg["min_ion_separation_angstrom"]):
            conflicts[i].append(j)
            conflicts[j].append(i)
        for row in pool:
            row["incompatible"] = " ".join(map(str, sorted(conflicts.get(row["atom"], []))))
    return pool


def validated_ions(a, b, placement, delta, cfg, approved):
    """只接受已确认的原始 A 端原子编号。组装前再次核对实际类型、数量和空间距离。"""
    require(len(approved) == abs(delta), "离子确认数量不符，请先完成 --suggest 和 --check-review")
    if not delta:
        return []
    selected = {r["atom"]: r for r in approved}
    require(len(selected) == abs(delta), "去耦离子编号重复")
    actual = {r["atom"]: r for r in _distances(a, b, placement, delta, cfg, selected)}
    result = []
    for atom, row in selected.items():
        require(
            atom in actual and actual[atom]["species"] == row["species"],
            f"离子 {atom} 编号或类型不符",
        )
        ion = actual[atom]
        require(
            not row["stable_partners"]
            and row["decision_id"]
            and ion["solute_A"] >= cfg["min_solute_angstrom"]
            and ion["site_A"] >= cfg["min_site_angstrom"],
            f"离子 {atom} 未通过稳定离子对或体相距离核验",
        )
        result.append({**row, **ion})
    require(
        not any(_conflicts(a, selected, cfg["min_ion_separation_angstrom"])), "去耦离子之间距离过近"
    )
    return result
