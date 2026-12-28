#!/usr/bin/env python3
"""第 5 步，在同一张 GPU 上依次进行两轮主链约束最小化。
两轮参考均为第 4 步初始坐标，第二轮从 min1.rst7 接续，最终写出 min.rst7。
参数在 config/simulation_config.toml。--dry-run 只预览，不调用 pmemd。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(5, __doc__))
