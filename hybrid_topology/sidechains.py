"""从 B 的已选 NPT 末段提取同帧联合侧链候选。所有子代共用时长、帧数和搜索范围。

不按界面接触数或预测亲和力挑构象。先检查原投影和真实轨迹代表帧，仍有冲突才
试同一 χ1 区内的小调整和直接碰撞的共享邻居。不会改变 A 缓存或炼金原子集合。
"""

from dataclasses import replace
from math import atan2, cos, degrees, radians, sin

import numpy as np
from fep_common import require

from md_workflow import segments, selection
from md_workflow.config import dynamics
from md_workflow.trajectory import check_trajectory, reader

from .geometry import Box, frame, graft, names
from .ion_pairs import _squared_distances, _values
from .ion_review import fingerprint
from .protein import BACKBONE, Screen
from .water_apply import with_coordinates


def sample_indices(params, cfg):
    """等距采样 (结束−时长, 结束]，不足或无法整除保存间隔时禁止偷偷改变预算。"""
    dt = params["dt_ps"] * params["ntwx"]
    size = cfg["sidechain_frames"]
    interval = cfg["sidechain_tail_ps"] / size
    stride = round(interval / dt)
    total = params["frames"]
    require(
        stride >= 1
        and abs(stride * dt - interval) <= 1e-8
        and total * params["ntwx"] == params["nstlim"]
        and total >= stride * size,
        "B 端 NPT 时长或保存间隔不能满足统一的侧链抽帧规则",
    )
    return range(total - (size - 1) * stride, total + 1, stride)


def trajectory(case, b, cfg, only=None):
    """帧号从 1 起。仅载入蛋白，保留每帧实际盒子，回放时只读所选帧和末帧。"""
    target = selection.selected(case)
    params = (
        dynamics()["npt3"]
        if target.version == segments.BASE
        else segments.checked(case, target.version)[1]
    )
    indices = sample_indices(params, cfg)
    require(only is None or only in indices, "所选帧不在侧链取样区间内")
    path = target.file("nc")
    check_trajectory(path, params, len(b.parm.atoms))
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
                f"B 端 {key} 单位无效",
            )
        for i in indices if only is None else sorted({only, indices[-1]}):
            xyz = _values(dataset, "coordinates", (i - 1, slice(0, b.solute), slice(None)))
            box = Box(
                [*_values(dataset, "cell_lengths", i - 1), *_values(dataset, "cell_angles", i - 1)]
            )
            if i == indices[-1]:
                require(
                    np.allclose(box.values, b.box.values, rtol=1e-5, atol=1e-4)
                    and _squared_distances(box, xyz - b.xyz[: b.solute], 0.01).max() <= 0.01**2,
                    "B 端 NPT 末帧与重启不一致",
                )
            if only is None or i == only:
                yield i, replace(b, xyz=xyz, box=box)


def _descriptor(a, snapshot, changes, cfg):
    parts = []
    for change in changes:
        i = change.amber - 1
        ra, rb = a.parm.residues[i], snapshot.parm.residues[i]
        ids = names(rb)
        beta = (
            cfg["pair_beta_carbon"]
            and "CB" in names(ra)
            and "CB" in ids
            and "PRO" not in (ra.name, rb.name)
        )
        center, axes = frame(snapshot, ids, beta)
        atoms = [
            atom.idx
            for atom in rb.atoms
            if atom.name not in BACKBONE
            and atom.atomic_number > 1
            and not (beta and atom.name == "CB")
        ]
        if atoms:
            parts.append(snapshot.box.delta(snapshot.xyz[atoms] - center) @ axes)
    return parts or [np.zeros((1, 3))]


def representatives(a, samples, changes, cfg):
    """确定性半径聚类。各位点分别计算 RMSD，取最大值，防止小侧链被大侧链淹没。"""
    descriptors = [_descriptor(a, snapshot, changes, cfg) for snapshot in samples.values()]
    d2 = np.zeros((len(samples), len(samples)))
    for col in zip(*descriptors, strict=True):
        matrix = np.asarray(col).reshape(len(samples), -1)
        # 避免分配 帧×帧×原子×3 的临时数组。
        norm = np.einsum("ij,ij->i", matrix, matrix)
        part = (norm[:, None] + norm[None, :] - 2 * matrix @ matrix.T) / len(col[0])
        np.maximum(d2, part, out=d2)
    frames = list(samples)
    remaining = np.ones(len(frames), dtype=bool)
    for _ in range(cfg["max_clusters"]):
        ids = np.flatnonzero(remaining)
        if not len(ids):
            break
        sub = d2[np.ix_(ids, ids)] <= cfg["cluster_rmsd_A"] ** 2 + 1e-10
        # 最多邻居的真实帧作代表。平票选早帧，簇间不重复计数。
        leader = int(sub.sum(axis=1).argmax())
        members = ids[sub[leader]]
        remaining[members] = False
        yield frames[ids[leader]], len(members)


def adjustable(res):
    """排除闭环、二硫键、无 χ1 和共价修饰。"""
    if res.name in {"PRO", "CYX", "ALA", "GLY"} or not {"N", "CA", "CB"} <= names(res).keys():
        return False
    return not any(
        other.residue is not res
        for atom in res.atoms
        if atom.name not in BACKBONE
        for other in atom.bond_partners
    )


def _dihedral(xyz, box, i, j, k, l):
    """按 i–j–k–l 的约定，返回有符号二面角，单位度。"""
    axis = box.delta(xyz[k] - xyz[j])
    norm = np.linalg.norm(axis)
    require(norm > 0.5, "侧链二面角中心键退化")
    axis /= norm
    u = box.delta(xyz[i] - xyz[j])
    v = box.delta(xyz[l] - xyz[k])
    u -= np.dot(u, axis) * axis
    v -= np.dot(v, axis) * axis
    require(min(np.linalg.norm(u), np.linalg.norm(v)) > 0.01, "侧链二面角锚点共线")
    return degrees(atan2(np.dot(np.cross(axis, u), v), np.dot(u, v)))


def _gamma(ids):
    return next((ids[k] for k in ("CG", "CG1", "OG", "OG1", "SG") if k in ids), None)


def torsions(b, placed, box):
    """给人工复核展示 B 侧实际投影后的 χ1、χ2。未定义的角留空。"""
    result = {}
    residues = {b.parm.atoms[i].residue.idx for i in placed.changed_b | placed.neighbor_b}
    for index in sorted(residues):
        residue = b.parm.residues[index]
        ids = names(residue)
        gamma = _gamma(ids)
        if gamma is None:
            continue
        label = f"{residue.name}{index + 1}"
        chi1 = _dihedral(placed.xyz, box, ids["N"], ids["CA"], ids["CB"], gamma)
        result[label] = {"chi1": round(chi1, 2)}
        delta = next((ids[k] for k in ("OD1", "ND1", "CD1", "CD", "SD") if k in ids), None)
        if delta is not None:
            chi2 = _dihedral(placed.xyz, box, ids["CA"], ids["CB"], gamma, delta)
            result[label]["chi2"] = round(chi2, 2)
    return result


def _rotate(b, placed, box, site, angle):
    res = b.parm.residues[site - 1]
    ids = names(res)
    gamma = _gamma(ids)
    if not adjustable(res) or gamma is None:
        return False
    xyz = placed.xyz
    cb = xyz[ids["CB"]]
    axis = box.delta(cb - xyz[ids["CA"]])
    require(np.linalg.norm(axis) > 0.5, "CA–CB 旋转轴退化")
    axis /= np.linalg.norm(axis)

    def basin():
        chi = _dihedral(xyz, box, ids["N"], ids["CA"], ids["CB"], gamma)
        return int((chi % 360) // 120)

    before = basin()
    moving = [i for name, i in ids.items() if name not in BACKBONE and name != "CB"]
    v = box.delta(xyz[moving] - cb)
    t = radians(angle)
    xyz[moving] = (
        cb + v * cos(t) + np.cross(axis, v) * sin(t) + np.outer(v @ axis, axis) * (1 - cos(t))
    )
    return before == basin()


def _neighbors(a, snapshot, placed, sites):
    adjusted = a.xyz.copy()
    for n in sites:
        ra, rb = a.parm.residues[n - 1], snapshot.parm.residues[n - 1]
        require(ra.name == rb.name and adjustable(ra) and adjustable(rb), "不允许调整该邻居")
        aa, bb = names(ra), names(rb)
        keys = [k for k in aa if k not in BACKBONE and k != "CB"]
        left, right = [aa[k] for k in keys], [bb[k] for k in keys]
        require(
            not placed.changed_a.intersection(left)
            and all(placed.matched.get(bb[k]) == aa[k] for k in keys),
            "邻居必须属于两端共享的同一残基",
        )
        ca, axes_a = frame(a, aa, True)
        cb, axes_b = frame(snapshot, bb, True)
        adjusted[left] = ca + snapshot.box.delta(snapshot.xyz[right] - cb) @ axes_b @ axes_a.T
        placed.xyz[right] = adjusted[left]
        placed.neighbor_a.update(left)
        placed.neighbor_b.update(right)
    return replace(a, xyz=adjusted)


def _result(a, b, placed, report, number, support, offset, neighbors):
    bidx = sorted(placed.changed_b | placed.neighbor_b)
    aidx = sorted(placed.changed_a | placed.neighbor_a)
    geometry = fingerprint(
        [np.round(a.xyz[aidx], 6).tolist(), np.round(placed.xyz[bidx], 6).tolist()]
    )
    return dict(
        frame=number,
        support=support,
        offset=offset,
        neighbors=neighbors,
        torsions_deg=torsions(b, placed, a.box),
        geometry_sha256=geometry,
        status=report.status,
        hits=report.hits,
        max_lj_kcal=report.max_lj,
    )


def candidates(plan, a, b, cfg):
    """每个候选是一整组突变。优先无冲突的原末态及高占比实测构象，无合格者才救援。"""
    samples = dict(trajectory(plan.b, b, cfg))
    require(len(samples) == cfg["sidechain_frames"], "侧链样本不足")
    frames = [(0, 0), *representatives(a, samples, plan.changes, cfg)]
    screen = Screen(a, b, cfg)
    sites = {c.amber for c in plan.changes}
    results, bases = [], []
    parent = None

    for number, support in frames:
        snapshot = samples[number] if number else b
        placed = graft(a, snapshot, plan.changes, cfg)
        if parent is None:
            parent = screen.parent_hits(a, placed)
        report = screen.check(a, placed, parent=parent)
        results.append(_result(a, b, placed, report, number, support, [], []))
        bases.append((number, support, snapshot, placed, report))
    if any(x["status"] == "PASS" for x in results):
        return results

    for number, support, _snapshot, placed, report in bases:
        for site in sorted(sites & report.residues):
            for step in cfg["chi1_offsets_deg"]:
                for angle in (-step, step):
                    trial = replace(placed, xyz=placed.xyz.copy())
                    if _rotate(b, trial, a.box, site, angle):
                        check = screen.check(a, trial, parent=parent)
                        results.append(
                            _result(a, b, trial, check, number, support, [site, angle], [])
                        )
    if any(x["status"] == "PASS" for x in results):
        return results

    for number, support, snapshot, placed, report in bases:
        neighbors = sorted(n for n in report.residues - sites if adjustable(a.parm.residues[n - 1]))
        if not neighbors or len(neighbors) > cfg["max_neighbors"]:
            continue
        variant = replace(placed, xyz=placed.xyz.copy(), neighbor_a=set(), neighbor_b=set())
        adjusted = _neighbors(a, snapshot, variant, neighbors)
        check = screen.check(adjusted, variant)
        results.append(_result(adjusted, b, variant, check, number, support, [], neighbors))
    return results


def replay(plan, a, b, cfg, approval, *, materialize=False):
    """只从上游可信坐标重建已选候选，交接时重新核对冲突和几何摘要。"""
    require(approval and approval.get("decision_id"), "缺少已确认的侧链构象")
    item = approval["selection"]
    number, offset, neighbors = item["frame"], item["offset"], item["neighbors"]
    require(type(number) is int and number >= 0 and not (neighbors and offset), "侧链候选格式错误")
    snapshot = b
    if number:
        # 消费完整迭代器，确认所选片段的末帧确实与重启对应。
        ((_, snapshot),) = trajectory(plan.b, b, cfg, only=number)
    placed = graft(a, snapshot, plan.changes, cfg)
    screen = Screen(a, b, cfg)
    sites = {c.amber for c in plan.changes}
    if offset:
        site, angle = offset
        require(
            site in sites
            and abs(angle) in cfg["chi1_offsets_deg"]
            and site in screen.check(a, placed).residues
            and _rotate(b, placed, a.box, site, angle),
            "χ1 选择不属于可用范围",
        )
    if neighbors:
        original = screen.check(a, placed)
        require(
            len(neighbors) <= cfg["max_neighbors"]
            and neighbors == sorted(set(neighbors))
            and set(neighbors) <= original.residues - sites,
            "只能调整直接冲突的共享邻居",
        )
        a = _neighbors(a, snapshot, placed, neighbors)
    check = screen.check(a, placed)
    require(
        check.status != "BLOCK"
        and item == _result(a, b, placed, check, number, item["support"], offset, neighbors),
        "已选侧链与重建坐标或蛋白复核结果不一致",
    )
    if materialize and neighbors:
        a = with_coordinates(a, a.xyz)
    return a, placed
