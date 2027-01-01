#!/usr/bin/env python3
"""第 10 步，按本 Framework 的转化清单构建复合物与游离 VHH 的 Amber 混合拓扑。
--dry-run 仅查看转换方案。--check-inputs 只读核对两端，第 9 步通过后才可 --run。
所有转换先 --suggest 检查水重叠，在 water_review.csv 逐行确认，变电荷再核对 ion_review.csv。
--check-review 只读验表，--run 再次核验后才构建。参数见 config/hybrid_config.toml。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from hybrid_topology.cli import main

if __name__ == "__main__":
    sys.exit(main(__doc__))
