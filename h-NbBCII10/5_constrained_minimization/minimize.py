#!/usr/bin/env python3
"""第 5 步，依次做两轮主链约束最小化，均以 system.inpcrd 为约束参考。
每轮先最速下降再共轭梯度，可提前收敛。已核验的轮次直接复用。
第二轮从 min1.rst7 开始，输出 min2.rst7 供第 6 步复核。
参数取自 config/simulation_config.toml。--dry-run 仅预览，--status 只读核验。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(5, __doc__))
