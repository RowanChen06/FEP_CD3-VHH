#!/usr/bin/env python3
"""仅用于临时目录中的交接测试，模拟程序输出格式。此脚本不计算能量，不积分轨迹。"""

import os
import sys
from pathlib import Path

if __name__ == "__main__":
    if os.environ.get("VHH_TEMPORARY_TEST") != str(Path.cwd().parents[4]):
        sys.exit("Only for the temporary toy project")
    assert os.environ["CUDA_VISIBLE_DEVICES"] in {"GPU-a0", "GPU-a1"}
    args = dict(zip(sys.argv[2::2], sys.argv[3::2]))
    name = Path(args["-i"]).stem
    steps = {
        "heat": (200000, 200.0),
        "npt1": (250000, 700.0),
        "npt2": (250000, 1200.0),
        "npt3": (500000, 2200.0),
    }
    source = Path(args["-c"])
    if name in {"min1", "min", "min3_sd", "min4"}:
        assert args["-ref"] == "system.inpcrd"
        assert args["-c"] == {
            "min1": "system.inpcrd",
            "min": "min1.rst7",
            "min3_sd": "min.rst7",
            "min4": "min3_sd.rst7",
        }[name]
        header = "   NSTEP     ENERGY          RMS          GMAX         NAME    NUMBER\n"
        log = header + "      1   -1.05D+02     5.4E+00      30.0         N      1\n"
        log += (
            "\n   FINAL RESULTS\n\n"
            + header
            + f"   {500 if name == 'min4' else 4000}   -1.25D+02     1.3E-04      0.3          N      1\n"
        )
        state = source.read_text()
    else:
        if name == "npt3":
            assert "-ref" not in args
        else:
            assert Path(args["-ref"]).name == "min4.rst7"
        if name == "heat":
            assert args["-c"] == "min4.rst7"
        n, time = steps[name]
        lines = source.read_text().splitlines()
        count = int(lines[1].split()[0])
        coords = "\n".join(lines[2 : 2 + (3 * count + 5) // 6])
        state = f"toy stub\n{count:6d}{time:15.7E}\n{coords}\n"
        state += ("   0.0000000" * 6 + "\n") * (3 * count // 6)
        if count % 2:
            state += "   0.0000000" * 3 + "\n"
        state += lines[-1] + "\n"
        log = f"NSTEP = {n} TIME(PS) = {time}\n"
        from synthetic_nc import make_trajectory

        make_trajectory(Path(args["-x"]), count, n // (5000 if name == "heat" else 2500), time, 5.0)
    Path(args["-r"]).write_text(state)
    Path(args["-o"]).write_text(log)
    Path(args["-inf"]).write_text("test placeholder\n")
