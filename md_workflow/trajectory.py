"""只读取轨迹头、时间轴与末帧，核对 NetCDF 类型、帧数、原子数和周期盒。
优先使用 netCDF4，支持用 SciPy 读取 Amber 的经典 NetCDF，避免整条轨迹载入内存。
"""


def reader():
    try:
        from netCDF4 import Dataset
    except ImportError:
        try:
            from scipy.io import netcdf_file
        except ImportError as exc:
            raise ImportError("核对第 7–8 步轨迹需要 netCDF4 或 SciPy，请检查 FEP_PYTHON") from exc
        return lambda path: netcdf_file(str(path), "r", mmap=True)
    return lambda path: Dataset(str(path), "r")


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
