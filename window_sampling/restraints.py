"""构造离子单侧平底约束，用真实晶胞独立计算预期能量、受力与移动测试位置。
所有 Amber 原子编号从 1 开始，仅在索引坐标数组时减一。"""

import math

from .config import check


def disang(job):
    k = job.cfg["restraint"]["rk2"]
    text = []
    for ion in job.ions:
        atom = ion["hybrid_atom"]
        for ref, lower in job.anchors:
            text.extend(
                [
                    f"&rst iat={atom},{ref}, r1=0.0, r2={lower},",
                    f"     r3=999.0, r4=1000.0, rk2={k}, rk3=0.0, /",
                ]
            )
    return "\n".join(text) + "\n" if text else ""


def wall_value(job, xyz, box, atom):
    return wall_at(job, xyz, box, xyz[atom - 1])


def wall_at(job, xyz, box, position):
    import numpy as np

    anchors, limits = zip(*job.anchors)
    vectors = box.delta(position - xyz[np.array(anchors) - 1])
    distances = np.linalg.norm(vectors, axis=1)
    check(np.all(distances > 1e-6), "探针与约束锚点重合")
    k = job.cfg["restraint"]["rk2"]
    overlap = np.maximum(0, np.asarray(limits) - distances)
    force = np.sum((2 * k * overlap / distances)[:, None] * vectors, axis=0)
    return float(k * (overlap @ overlap)), force


def directions(axis):
    """先在朝向锚点的锥面上找无重叠位置。候选点顺序固定，方便重现。"""
    import numpy as np

    a = axis / np.linalg.norm(axis)
    b = np.cross(a, np.eye(3)[np.argmin(abs(a))])
    b /= np.linalg.norm(b)
    c = np.cross(a, b)
    for i in range(128):
        z = 1.0 - 0.8 * i / 128
        t = i * math.pi * (3 - math.sqrt(5))
        yield z * a + math.sqrt(1 - z * z) * (math.cos(t) * b + math.sin(t) * c)


def test_positions(job, xyz, box, atom):
    """逐个移动单个离子，其他原子保持原样。另选一个明确受力的入墙点做正对照。"""
    import numpy as np

    v = job.cfg["validation"]
    i = atom - 1
    origin = xyz[i]
    others = np.delete(xyz, i, axis=0)
    largest = max(r for _, r in job.anchors)
    refs = [j - 1 for j, r in job.anchors if r == largest]
    dx = box.delta(xyz[refs] - origin)
    axis = dx[np.argmin(np.linalg.norm(dx, axis=1))]
    check(np.linalg.norm(axis) > 0, "离子与锚点重合")
    clearance = v["probe_clearance_A"]
    for distance in v["move_distances_A"]:
        check(distance < box.cell.fast_radius, "移动距离超出周期盒安全距离")
        for u in directions(axis):
            point = origin + distance * u
            if box.minimum(point, others) >= clearance:
                yield "move", point
                break
        else:
            raise ValueError(f"离子 {atom} 找不到满足间隔的 {distance} Å 移动点")
    # 指向溶剂的方向优先。使至少一个 Cα 对产生确定且可测的约束能。
    r = largest - v["wall_penetration_A"]
    placed = xyz.copy()
    for u in directions(-axis):
        point = origin + axis + r * u
        if box.minimum(point, others) < clearance:
            continue
        placed[i] = point
        energy, force = wall_value(job, placed, box, atom)
        if (
            energy > 2 * v["energy_tolerance_kcal_mol"]
            and np.linalg.norm(force) > 2 * v["force_tolerance_kcal_mol_A"]
        ):
            yield "wall", point
            return
    raise ValueError(f"离子 {atom} 找不到能核验单侧下限的测试点")


def monitor(job, nc):
    """仅从保存帧读取溶质及补偿离子。按两套侧链的重原子并集保守报告接近事件。"""
    if not job.ions:
        return []
    import numpy as np

    from hybrid_topology.geometry import Box
    from md_workflow.trajectory import reader

    ions = [x["hybrid_atom"] for x in job.ions]
    results = [
        {
            "hybrid_atom": x,
            "min_solute_A": math.inf,
            "contacts": 0,
            "wall_frames": 0,
            "frames": 0,
            "max_wall_kcal_mol": 0.0,
        }
        for x in ions
    ]
    heavy = np.asarray(job.heavy) - 1
    limit = int(heavy.max()) + 1
    with reader()(nc) as dataset:
        var = dataset.variables
        for frame in range(var["coordinates"].shape[0]):
            box = Box([*var["cell_lengths"][frame], *var["cell_angles"][frame]])
            check(box.cell.fast_radius > job.cfg["restraint"]["site_min_A"], "轨迹晶胞不满足下限要求")
            atoms = np.ma.asarray(var["coordinates"][frame, :limit, :], dtype=float)
            check(not np.ma.is_masked(atoms) and np.isfinite(atoms).all(), "轨迹溶质坐标损坏")
            protein = np.asarray(atoms)
            for row, atom in zip(results, ions, strict=True):
                coord = np.ma.asarray(var["coordinates"][frame, atom - 1, :], dtype=float)
                check(not np.ma.is_masked(coord) and np.isfinite(coord).all(), "轨迹离子坐标损坏")
                pos = np.asarray(coord)
                distance = box.minimum(pos, protein[heavy])
                row["min_solute_A"] = min(row["min_solute_A"], distance)
                row["contacts"] += int(distance < job.cfg["restraint"]["contact_review_A"])
                energy, _ = wall_at(job, protein, box, pos)
                row["wall_frames"] += int(energy > 0)
                row["max_wall_kcal_mol"] = max(row["max_wall_kcal_mol"], energy)
                row["frames"] += 1
    return results
