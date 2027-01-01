#!/usr/bin/env python3
"""第 11 步，按本框架的转换清单准备和运行相对结合自由能 FEP 窗口。
--dry-run、--check-inputs、--status 只读。--prepare 只生成输入。
--validate 回放移水决定，按需弛豫局部水并做端点和离子测试。--run 仅补算通过验证的窗口，参数见 config/window_config.toml。
生产段输出全 λ 能量供 MBAR 分析，本阶段不计算结合自由能。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from window_sampling.cli import main

if __name__ == "__main__":
    sys.exit(main(__doc__))
