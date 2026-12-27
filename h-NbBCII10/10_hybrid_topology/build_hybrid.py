#!/usr/bin/env python3
"""第 10 步，按本 Framework 的转化清单构建复合物与游离 VHH 的 Amber 混合拓扑。
--dry-run 仅查看转换方案。--check-inputs 只读核对两端，第 9 步通过后才可 --run。
使用仓库根目录的 hybrid_topology 模块和 hybrid_config.toml，不启动 MD 或 FEP 窗口。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from hybrid_topology.cli import main

if __name__ == "__main__":
    sys.exit(main(__doc__))
