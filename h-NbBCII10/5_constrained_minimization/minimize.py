#!/usr/bin/env python3
"""第 5 步，在同一张 GPU 上依次进行四轮主链约束最小化，各轮可提前收敛。
四轮均参考第 4 步 system.inpcrd。依次核验并复用 min1、min2（min.*）、min3_sd。
从 min3_sd.rst7 开始第四轮最速下降和共轭梯度精修，独立写入 min4.*。
参数取自 config/simulation_config.toml。--dry-run 仅预览，--status 只读核验。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(5, __doc__))
