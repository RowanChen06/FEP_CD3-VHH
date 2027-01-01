"""在 λ=0.5 联合弛豫局部侧链和全盒水，所有支路使用同一规则。
对齐原主链，保留每颗水的弛豫位置和取向，恢复刚性几何。按周期边界核验全盒，
再将同一份坐标交给两个物理端点、端点探针与各独立窗口。
"""

from itertools import product
from types import SimpleNamespace

import numpy as np
from amber_io import SOLVENT, read_restart
from fep_common import digest
from parmed.amber import AmberParm, Rst7
from parmed.amber.mask import AmberMask

from hybrid_topology.geometry import frame, names
from hybrid_topology.ion_pairs import _squared_distances
from hybrid_topology.protein import BACKBONE, Screen
from hybrid_topology.water_apply import with_coordinates
from hybrid_topology.water_contacts import contacts, inventory

from . import engine, inputs
from .config import check
from .minimization import check_result
from .storage import encoded, publish


def _basis(vectors):
    """从 O→H1、O→H2 建右手坐标架，拒绝退化的分子。"""
    first, second = vectors[:, 0].copy(), vectors[:, 1].copy()
    for vector in (first, second):
        size = np.linalg.norm(vector, axis=1)
        check(np.all((size > 0.4) & (size < 1.6)), "弛豫水几何退化")
        vector /= size[:, None]
        if vector is first:
            second -= np.einsum("ij,ij->i", first, second)[:, None] * first
    return np.stack([first, second, np.cross(first, second)], axis=1)


def restore_rigid(box, initial, trial):
    """以弛豫后氧为原点，按试算取向旋转原水的两条 O–H 向量，整颗水用同一周期像。"""
    before = box.delta(initial[:, 1:] - initial[:, :1])
    after = box.delta(trial[:, 1:] - trial[:, :1])
    rotation = _basis(before).transpose(0, 2, 1) @ _basis(after)
    shift = box.delta(trial[:, :1] - initial[:, :1])
    oxygen = trial[:, :1]
    xyz = np.concatenate([oxygen, oxygen + before @ rotation], axis=1)
    return xyz, float(np.linalg.norm(shift[:, 0], axis=1).max())


def shell(a, ids, audit, radius, protein_centers=()):
    """仅用于报告突变及移水位置附近的水，水坐标的保留与验收均覆盖全盒。"""
    check(radius < a.box.cell.fast_radius, "水壳半径超过半盒高")
    centers = [a.xyz[i - 1] for i in audit["kept"]]
    centers.extend(protein_centers)
    for move in audit["moves"]:
        centers.extend((move["old"][0], move["new"][0]))
    marked = np.zeros(len(ids), dtype=bool)
    for center in centers:
        marked |= _squared_distances(a.box, a.xyz[ids[:, 0]] - center, radius) <= radius**2
    return ids[marked]


def _water_neighbors(box, points, count, cutoff):
    """前 count 个点为水氧，后接非水原子。按分数坐标分箱，每个近邻对只检查一次。"""
    # 用晶胞面间距确定分箱数，截角八面体也只须搜索本箱和相邻箱。
    bins = np.maximum(1, np.floor(1 / (np.asarray(box.cell.reciprocal_norms) * cutoff)).astype(int))
    cells = np.floor(((points @ box.inverse) % 1) * bins).astype(int) % bins
    labels = np.ravel_multi_index(cells.T, bins)
    order = np.argsort(labels, kind="stable")
    sorted_labels = labels[order]
    # 维度只有一或两格时，正反方向可能指向同一周期像。
    offsets = [range(-1, 2) if n >= 3 else range(n) for n in bins]
    for step in product(*offsets):
        keys = np.ravel_multi_index(((cells[:count] + step) % bins).T, bins)
        start = np.searchsorted(sorted_labels, keys)
        size = np.searchsorted(sorted_labels, keys, side="right") - start
        i = np.repeat(np.arange(count), size)
        j = order[np.repeat(start + size - size.cumsum(), size) + np.arange(len(i))]
        unique = i < j
        i, j = i[unique], j[unique]
        d2 = _squared_distances(box, points[i] - points[j], cutoff)
        near = d2 <= cutoff**2
        if np.any(near):
            yield i[near], j[near], d2[near]


def check_solvent(a, ids, cfg, params):
    """用写盘回读的全盒坐标复查水间、水与溶质及离子间的距离。编号沿用 A 端。"""
    wet = np.zeros(len(a.xyz), dtype=bool)
    wet[ids] = True
    other = np.flatnonzero(~wet)
    heavy = np.asarray([a.parm.atoms[i].atomic_number > 1 for i in other])
    floor = params["oxygen_floor_A"]
    hcut = cfg["hard_hydrogen_A"]
    hard = cfg["clash_review_angstrom"]
    # inventory 已逐颗核验 O–H ≤ 1.2 Å，故不会漏掉两颗水的氢短接触。
    cutoff = max(floor, hcut + 2.4, hard)
    points = a.xyz[np.concatenate((ids[:, 0], other))]
    nearest = None
    pair = []
    for i, j, d2 in _water_neighbors(a.box, points, len(ids), cutoff):
        water = j < len(ids)
        if np.any(water):
            left, right = ids[i[water]], ids[j[water]]
            oo = d2[water]
            k = oo.argmin()
            if nearest is None or oo[k] < nearest:
                nearest = float(oo[k])
                pair = [int(left[k, 0] + 1), int(right[k, 0] + 1)]
                check(
                    nearest >= floor**2,
                    f"弛豫后水氧 {pair[0]} 与 {pair[1]} 间距 {nearest**0.5:.6f} Å < {floor} Å",
                )
            delta = a.xyz[left][:, :, None] - a.xyz[right][:, None, :]
            check(np.all(_squared_distances(a.box, delta, hcut) >= hcut**2), "弛豫后水间氢短接触")
        if np.any(~water):
            partner = j[~water] - len(ids)
            delta = a.xyz[ids[i[~water]]] - a.xyz[other[partner], None]
            check(
                np.all(_squared_distances(a.box, delta, hcut) >= hcut**2)
                and np.all(d2[~water][heavy[partner]] >= hard**2),
                "弛豫水与 A 端蛋白或离子碰撞",
            )
    return (None if nearest is None else nearest**0.5), pair


def _region(probes):
    """把准备时的残基掩码与实际 Amber 选择逐原子对照，防止误放开骨架或离子。"""
    job = probes.job
    parm = AmberParm(str(job.topology))
    selected = set(job.source["local_residues"])
    mask = AmberMask(parm, inputs.local_mask(job)).Selection()
    check(len(mask) == job.natom, "局部弛豫掩码原子数不一致")
    groups, centers = [], []
    for residue in parm.residues:
        local = residue.idx + 1 in selected
        moving = []
        for atom in residue.atoms:
            free = residue.name == "WAT" or (local and atom.name not in BACKBONE)
            check(bool(mask[atom.idx]) != free, f"弛豫掩码原子 {atom.idx + 1} 与预期不符")
            if local:
                check(residue.name.upper() not in SOLVENT, "离子或水被选为蛋白邻居")
                if atom.atomic_number > 1:
                    centers.append(atom.idx)
                if free:
                    moving.append(atom.idx)
        if local and moving:
            groups.append((names(residue), moving))
    check(groups and centers, "没有可弛豫的局部侧链")
    return groups, centers


def _restore_protein(probes, trial, groups, heavy):
    """去除受约束骨架的微小刚体运动，不把试算骨架与原侧链直接拼接。"""
    old = SimpleNamespace(xyz=probes.xyz, box=probes.box)
    new = SimpleNamespace(xyz=trial, box=probes.box)
    result = old.xyz.copy()
    mobile = []
    for lookup, ids in groups:
        origin, axes = frame(old, lookup, False)
        center, trial_axes = frame(new, lookup, False)
        result[ids] = origin + old.box.delta(trial[ids] - center) @ trial_axes @ axes.T
        mobile.extend(ids)
    heavy_mobile = sorted(set(heavy).intersection(mobile))
    shift = old.box.delta(result[heavy_mobile] - old.xyz[heavy_mobile])
    max_shift = float(np.linalg.norm(shift, axis=1).max(initial=0))
    check(
        max_shift <= probes.job.cfg["relaxation"]["protein_max_shift_A"],
        f"弛豫侧链重原子位移 {max_shift:.4f} Å 超限",
    )
    return result, set(mobile), max_shift


def run(probes, a, b, placed, maps, audit, cfg):
    job = probes.job
    params = job.cfg["relaxation"]
    ids = inventory(a)
    groups, centers = _region(probes)
    local = shell(a, ids, audit, params["shell_A"], probes.xyz[centers])
    a_to_hybrid = {v: k for k, v in maps[0].items()}
    # 按 A 端 O/H1/H2 映射全部水，兼容突变及补偿离子导致的编号偏移。
    mapped = np.asarray([[a_to_hybrid[i] for i in group] for group in ids], dtype=int)
    folder = probes.folder / "relax"
    folder.mkdir()
    mdin = inputs.relax(job)
    engine.execute(
        job,
        probes.binary,
        probes.gpu,
        folder,
        mdin,
        job.topology,
        job.initial,
        bool(job.ions),
        reference=job.initial,
    )
    trial, result = check_result(job, folder, params, probes.box.values)
    xyz = np.asarray(trial.coordinates).reshape(-1, 3)
    final, mobile, protein_shift = _restore_protein(probes, xyz, groups, centers)
    waters, shift = restore_rigid(probes.box, probes.xyz[mapped], xyz[mapped])
    check(shift <= params["max_shift_A"], f"弛豫水氧最大位移 {shift:.4f} Å 超过限制")
    final[mapped] = waters
    for x, y in job.masks["matched_pairs_1_based"]:
        check(
            np.linalg.norm(probes.box.delta(final[x - 1] - final[y - 1])) < 1e-4,
            "联合弛豫使共用原子错位",
        )
        final[y - 1] = final[x - 1]
    # 先写后读。验收以及后续所有 λ 使用磁盘上实际的精度和同一坐标。
    start = probes.folder / "relaxed.rst7"
    state = Rst7(natom=job.natom, title="RBFE verified joint relaxation", time=0.0)
    state.coordinates, state.box = final, probes.box.values
    state.write(str(start), netcdf=False)
    actual = read_restart(start)
    coords = np.asarray(actual.coordinates).reshape(-1, 3)
    check(
        actual.natom == job.natom
        and not actual.velocities
        and np.allclose(actual.box, probes.box.values, atol=1e-7, rtol=0)
        and np.allclose(coords, final, atol=1e-7, rtol=0),
        "弛豫起点回读不一致",
    )
    # 用同一份实际坐标分别更新两个物理参考，不把 A/B 互斥原子作为接触对。
    screen = Screen(a, b, cfg)
    updated = a.xyz.copy()
    updated[ids] = coords[mapped]
    for h in sorted(mobile):
        if h in maps[0]:
            i = maps[0][h]
            updated[i] = coords[h]
            if i not in placed.changed_a:
                placed.neighbor_a.add(i)
        if h in maps[1]:
            i = maps[1][h]
            placed.xyz[i] = coords[h]
            if i not in placed.changed_b:
                placed.neighbor_b.add(i)
    adjusted = with_coordinates(a, updated)
    check(np.array_equal(inventory(adjusted), ids), "弛豫改变水数或水原子顺序")
    nearest, pair = check_solvent(adjusted, ids, cfg, params)
    protein = screen.check(adjusted, placed)
    residual = contacts(adjusted, b, placed, cfg, ids)
    report = dict(
        status="FAIL" if residual or protein.hits else "PASS",
        water_count=len(ids),
        relaxed_water_count=len(mapped),
        local_oxygen_A_1based=(local[:, 0] + 1).tolist(),
        local_residues=job.source["local_residues"],
        mobile_protein_atoms=len(mobile),
        protein_max_shift_A=protein_shift,
        protein_contacts=protein.hits,
        max_shift_A=shift,
        nearby_min_oo_A=nearest,
        nearest_oxygen_A_1based=pair,
        residual_contacts=residual,
        start_sha256=digest(start),
        minimization=result,
    )
    publish(probes.folder / "relaxation.json", encoded(report))
    check(not protein.hits and not residual, "联合弛豫后仍有蛋白或水冲突，见 relaxation.json")
    probes.xyz = coords
    return adjusted, report
