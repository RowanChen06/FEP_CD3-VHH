#!/usr/bin/env python3
"""第 10 步，按本 Framework 的转化清单构建复合物与游离 VHH 的 Amber 混合拓扑。
--suggest-sidechains 生成侧链候选，人工确认后用 --check-sidechains 核验。
--suggest-solvent-ions 生成普通离子建议，逐行确认后用 --check-solvent-ions 验表。
--suggest 再检查水和补偿离子，--check-review 通过后才可 --run。
--batch 与第 11 步一致，参数见 config/hybrid_config.toml。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from hybrid_topology.cli import main

if __name__ == "__main__":
    sys.exit(main(__doc__))
