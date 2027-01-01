"""第 11 步共用起点。只在 --validate 且本支有水冲突时做一次定容最速下降。

在 λ=0.5 对非水原子施加谐和位置约束。Amber 产生的是全盒试算坐标，仅回填
原位与新位附近整颗水的平移和转动。保留原水几何，恢复蛋白、离子和远处水，
再对最终实际用于探针与平衡的同一份坐标验收。任何失败不得退回旧起点。
"""

import numpy as np
from amber_io import amber_float, read_restart
from fep_common import digest
from parmed.amber import Rst7

from hybrid_topology.ion_pairs import _squared_distances
from hybrid_topology.water_apply import with_coordinates
from hybrid_topology.water_contacts import contacts, inventory
from md_workflow.logs import BAD_LOG, LINMIN, _extract

from . import engine, inputs
from .config import check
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
    before = box.delta(initial[:, 1:] - initial[:, :1])
    after = box.delta(trial[:, 1:] - trial[:, :1])
    rotation = _basis(before).transpose(0, 2, 1) @ _basis(after)
    shift = box.delta(trial[:, :1] - initial[:, :1])
    oxygen = initial[:, :1] + shift
    xyz = np.concatenate([oxygen, oxygen + before @ rotation], axis=1)
    return xyz, float(np.linalg.norm(shift[:, 0], axis=1).max())


def shell(a, ids, audit, radius):
    check(radius < a.box.cell.fast_radius, "水壳半径超过半盒高")
    centers = [a.xyz[i - 1] for i in audit["kept"]]
    for move in audit["moves"]:
        centers.extend((move["old"][0], move["new"][0]))
    marked = np.zeros(len(ids), dtype=bool)
    for center in centers:
        marked |= _squared_distances(a.box, a.xyz[ids[:, 0]] - center, radius) <= radius**2
    check(marked.any(), "局部弛豫没有选到水")
    return ids[marked]


def check_boundary(a, ids, local, cfg, params):
    """恢复外层后检查壳内外所有邻水和非水原子，避免边界新碰撞。"""
    oxy = a.xyz[ids[:, 0]]
    wet = np.zeros(len(a.xyz), dtype=bool)
    wet[ids] = True
    other = np.flatnonzero(~wet)
    heavy = np.asarray([a.parm.atoms[i].atomic_number > 1 for i in other])
    floor = params["oxygen_floor_A"]
    hcut = cfg["hard_hydrogen_A"]
    nearest = None
    for group in local:
        point = a.xyz[group[0]]
        threshold = max(floor, hcut + 2.4)
        d2 = _squared_distances(a.box, oxy - point, threshold)
        d2[ids[:, 0] == group[0]] = np.inf
        check(d2.min() >= floor**2, f"弛豫后水氧 {group[0] + 1} 与邻水过近")
        near = ids[d2 <= threshold**2]
        if len(near):
            d = float(np.sqrt(d2.min()))
            nearest = d if nearest is None else min(nearest, d)
            check(
                np.all(
                    _squared_distances(a.box, a.xyz[group, None] - a.xyz[near.ravel()], hcut)
                    >= hcut**2
                ),
                "弛豫后水间氢短接触",
            )
        distances = _squared_distances(
            a.box, a.xyz[group, None] - a.xyz[other], cfg["clash_review_angstrom"]
        )
        check(
            np.all(distances >= hcut**2)
            and np.all(distances[0, heavy] >= cfg["clash_review_angstrom"] ** 2),
            "弛豫水与 A 端蛋白或离子碰撞",
        )
    return nearest


def _check_log(folder, params, natom):
    log = folder / "mdout"
    text = log.read_text(errors="replace")
    check(
        not BAD_LOG.search((folder / "engine.log").read_text(errors="replace"))
        and not LINMIN.search(text),
        "弛豫出现数值或线搜索错误",
    )
    records = _extract(text, log, params["maxcyc"], params["drms"])
    step, energy, rms, gmax, name, atom = records[-1]
    step, rms = int(step), amber_float(rms)
    check(step == params["maxcyc"] or rms <= params["drms"], "弛豫提前终止且未达梯度目标")
    check(
        int(atom) <= natom and amber_float(energy) <= amber_float(records[0][1]) + 1e-5,
        "弛豫 GMAX 编号越界或能量升高",
    )
    return dict(
        steps=step,
        energy=amber_float(energy),
        rms=rms,
        converged=rms <= params["drms"],
        gmax=amber_float(gmax),
        gmax_atom=int(atom),
        gmax_name=name,
    )


def run(probes, a, b, placed, mapping, audit, cfg):
    job = probes.job
    params = job.cfg["relaxation"]
    ids = inventory(a)
    local = shell(a, ids, audit, params["shell_A"])
    a_to_hybrid = {v: k for k, v in mapping.items()}
    mapped = np.asarray([[a_to_hybrid[i] for i in group] for group in local])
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
    result = _check_log(folder, params, job.natom)
    trial = read_restart(folder / "restart.rst7")
    check(
        trial.natom == job.natom
        and not trial.velocities
        and np.allclose(trial.box, probes.box.values, atol=1e-5, rtol=0),
        "弛豫改变了盒子或原子数，或带速度",
    )
    xyz = np.asarray(trial.coordinates).reshape(-1, 3)
    selected, shift = restore_rigid(probes.box, probes.xyz[mapped], xyz[mapped])
    check(shift <= params["max_shift_A"], f"弛豫水氧最大位移 {shift:.4f} Å 超过限制")
    final = probes.xyz.copy()
    final[mapped] = selected
    # 先写后读。验收以及后续所有 λ 使用磁盘上实际的精度和同一坐标。
    start = probes.folder / "relaxed.rst7"
    state = Rst7(natom=job.natom, title="RBFE verified local water start", time=0.0)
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
    updated = a.xyz.copy()
    updated[local] = coords[mapped]
    adjusted = with_coordinates(a, updated)
    nearest = check_boundary(adjusted, ids, local, cfg, params)
    residual = contacts(adjusted, b, placed, cfg, ids)
    report = dict(
        status="FAIL" if residual else "PASS",
        water_count=len(ids),
        local_oxygen_A_1based=(local[:, 0] + 1).tolist(),
        max_shift_A=shift,
        nearby_min_oo_A=nearest,
        residual_contacts=residual,
        start_sha256=digest(start),
        minimization=result,
    )
    publish(probes.folder / "relaxation.json", encoded(report))
    check(not residual, "局部弛豫后仍有突变残基与水的重叠，见 relaxation.json")
    probes.xyz = coords
    return adjusted, report
