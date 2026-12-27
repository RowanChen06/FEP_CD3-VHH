#!/usr/bin/env python3
"""第 5 步，在本机 GPU 上进行主链约束能量最小化。
输入为第 4 步的拓扑和初始坐标。--dry-run 只检查模板，不调用 pmemd。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import main
from md_protocol import run_stage

if __name__ == "__main__":
    sys.exit(main(5, lambda case, args: run_stage(5, case, args), __doc__))
