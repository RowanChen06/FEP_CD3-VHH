"""共享 Amber 轨迹读取入口。第 7、8、10、11 步在同一进程内共用一把锁。
从打开到关闭文件保护 netCDF-C，只串行化文件访问，显卡上的模拟仍然并行。
"""

from contextlib import contextmanager
from threading import RLock

NETCDF_LOCK = RLock()


def reader():
    """预检时就确认依赖可用，实际进入上下文后再持锁打开文件。"""
    try:
        from netCDF4 import Dataset
    except ImportError:
        try:
            from scipy.io import netcdf_file as Dataset
        except ImportError as exc:
            raise ImportError("读取 Amber 轨迹需要 netCDF4 或 SciPy，请检查 FEP_PYTHON") from exc
        options = {"mmap": True}
    else:
        options = {}

    @contextmanager
    def open_dataset(path):
        with NETCDF_LOCK, Dataset(str(path), "r", **options) as dataset:
            yield dataset

    return open_dataset


def check_trajectory(path, params, natom):
    import numpy as np

    try:
        with reader()(path) as dataset:
            if getattr(dataset, "Conventions", "") not in ("AMBER", b"AMBER"):
                raise ValueError("缺少 AMBER 轨迹标识")
            count = params["frames"]
            if dataset.variables["coordinates"].shape != (count, natom, 3):
                raise ValueError("轨迹原子数或帧数与预期不符")
            for key in ("coordinates", "cell_lengths", "cell_angles"):
                values = np.ma.asarray(dataset.variables[key][-1]).copy()
                if np.ma.is_masked(values) or not np.isfinite(values).all():
                    raise ValueError(f"末帧 {key} 含缺失或非有限值")
                if key != "coordinates" and (values.shape != (3,) or (values <= 0).any()):
                    raise ValueError(f"末帧 {key} 无效")
                if key == "cell_angles" and (values >= 180).any():
                    raise ValueError("无效轨迹盒角")
            times = np.ma.asarray(dataset.variables["time"][:], dtype=float).copy()
            start = params["end_ps"] - params["nstlim"] * params["dt_ps"]
            expected = start + np.arange(1, count + 1) * params["ntwx"] * params["dt_ps"]
            if (
                times.shape != (count,)
                or np.ma.is_masked(times)
                or not np.allclose(times, expected, rtol=1e-6, atol=0.01)
            ):
                raise ValueError("轨迹时间与前序重启或输出间隔不符")
            return count
    except (
        OSError,
        RuntimeError,
        ValueError,
        TypeError,
        IndexError,
        KeyError,
        EOFError,
        OverflowError,
    ) as exc:
        raise ValueError(f"无法核验 NetCDF 轨迹 {path}，{exc}") from exc
