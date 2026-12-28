#!/usr/bin/env python3
"""第 5 步，在同一张 GPU 上依次进行三轮主链约束最小化，每轮达到 RMS 目标可提前结束。
参考坐标固定为第 4 步 system.inpcrd。已核验的 min1、min2 自动复用。
第三轮从 min.rst7 做纯最速下降，单独写入 min3_sd.*，不读写原 min3.*。
参数取自 config/simulation_config.toml。--dry-run 仅预览，--status 只读核验。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(5, __doc__))
