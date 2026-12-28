#!/usr/bin/env python3
"""第 7 步，在本机 GPU 上从已复核的 min3_sd.rst7 开始 NVT 升温，并以同一坐标约束主链。
第 6 步通过或复核批准后才可升温。温度、时长和输出间隔读取 config/simulation_config.toml。
--dry-run 只预览参数。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(7, __doc__))
