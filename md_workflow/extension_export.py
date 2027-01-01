"""第 8 步只读全水续跑轨迹，调用 CPPTRAJ 导出同序的蛋白与离子。
逐帧对照时间、晶胞和坐标。导出失败不会改变模拟完成记录，不启动动力学计算。
"""

import os
import subprocess
from contextlib import suppress
from pathlib import Path
from tempfile import TemporaryDirectory

from amber_io import read_topology
from fep_common import digest, require
from local_runtime import engine

from .segments import checked, locked
from .trajectory import check_trajectory, reader

WATER = ("WAT", "HOH", "TIP3", "TIP3P")


def verify_copy(topology, full, parm, nc, params):
    import numpy as np

    top = read_topology(topology)
    reduced = read_topology(parm)
    keep, labels = [], []
    for i, name in enumerate(top.residue_names):
        if name.upper() not in WATER:
            keep.extend(range(top.residue_starts[i], top.residue_starts[i + 1]))
            labels.append(name)
    require(
        reduced.residue_names == labels and reduced.atom_names == [top.atom_names[i] for i in keep],
        "导出拓扑应仅删除水，不得丢失离子或改变原子顺序",
    )
    check_trajectory(nc, params, len(keep))
    with reader()(full) as original, reader()(nc) as copy:
        for key in ("cell_lengths", "cell_angles", "time"):
            reduced_values = np.ma.asarray(copy.variables[key][:]).copy()
            require(
                not np.ma.is_masked(reduced_values)
                and np.allclose(original.variables[key][:], reduced_values, rtol=1e-6, atol=0.001),
                f"去水副本 {key} 与原件不符",
            )
        for i in range(params["frames"]):
            xyz = np.ma.asarray(copy.variables["coordinates"][i]).copy()
            require(
                not np.ma.is_masked(xyz)
                and np.allclose(
                    xyz, original.variables["coordinates"][i][keep], rtol=1e-6, atol=0.001
                ),
                f"去水副本第 {i + 1} 帧不符",
            )


def _publish_pair(work, parm, nc):
    """在目录锁内成对发布。第二个链接失败时仅回收本次刚创建的第一个链接。"""
    source = work / parm.name
    os.link(source, parm)
    try:
        os.link(work / nc.name, nc)
    except BaseException:
        with suppress(FileNotFoundError):
            if os.path.samestat(source.lstat(), parm.lstat()):
                parm.unlink()
        raise


def export(case, target):
    with locked(target.directory):
        _, params = checked(case, target.version)
        stem = target.stem + "_solute_ions"
        parm = target.directory / (stem + ".prmtop")
        nc = target.directory / (stem + ".nc")
        top = case.directory(4) / "system.prmtop"
        full = target.file("nc")
        if os.path.lexists(parm) or os.path.lexists(nc):
            require(
                all(p.is_file() and not p.is_symlink() for p in (parm, nc)),
                "去水副本不完整，请保留并检查，拒绝覆盖",
            )
            verify_copy(top, full, parm, nc, params)
        else:
            with TemporaryDirectory(dir=target.directory, prefix=".export-") as tmp:
                work = Path(tmp)
                (work / top.name).symlink_to(top)
                (work / full.name).symlink_to(full)
                script = (
                    f"parm {top.name}\ntrajin {full.name}\n"
                    f"strip :{','.join(WATER)} parmout {parm.name}\n"
                    f"trajout {nc.name} netcdf\nrun\nquit\n"
                )
                result = subprocess.run(
                    [engine(6)], cwd=work, input=script, text=True, capture_output=True, check=False
                )
                if result.returncode:
                    raise ValueError(f"CPPTRAJ 导出失败 {(result.stdout + result.stderr)[-800:]}")
                verify_copy(top, full, work / parm.name, work / nc.name, params)
                checked(case, target.version)
                _publish_pair(work, parm, nc)
        for path in (parm, nc):
            print(f"{digest(path)}  {path}")
