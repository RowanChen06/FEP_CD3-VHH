"""仅为测试构造小型 NetCDF 文件，坐标无物理意义，不运行 MD。"""


def make_trajectory(path, natom, frames, end, interval):
    import numpy as np

    try:
        from netCDF4 import Dataset
    except ImportError:
        from scipy.io import netcdf_file as Dataset

    with Dataset(str(path), "w") as data:
        data.Conventions = "AMBER"
        for key, n in (("frame", frames), ("atom", natom), ("spatial", 3)):
            data.createDimension(key, n)
        times = data.createVariable("time", "f", ("frame",))
        times[:] = end - interval * np.arange(frames - 1, -1, -1)
        positions = data.createVariable("coordinates", "f", ("frame", "atom", "spatial"))
        positions[:] = np.zeros((frames, natom, 3), dtype="f")
        for name, value in (("cell_lengths", 50), ("cell_angles", 90)):
            var = data.createVariable(name, "f", ("frame", "spatial"))
            var[:] = np.full((frames, 3), value, dtype="f")
