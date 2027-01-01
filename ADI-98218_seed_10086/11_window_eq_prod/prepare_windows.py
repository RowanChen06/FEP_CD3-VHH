#!/usr/bin/env python3
"""第 11 步，按本框架的转换清单准备和运行相对结合自由能 FEP 窗口。
--dry-run、--check-inputs、--status 只读。--prepare 只生成输入。
--validate 回放侧链和移水，联合弛豫蛋白和水，核验端点与离子。
--run 从本支共同起点按 λ 独立最小化、平衡和采样。--batch 与第 10 步相同。
生产段输出全 λ 能量供 MBAR 分析，本阶段不计算结合自由能。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from window_sampling.cli import main

if __name__ == "__main__":
    sys.exit(main(__doc__))
