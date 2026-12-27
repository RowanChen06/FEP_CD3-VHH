#!/usr/bin/env python3
"""第 7 步，在本机 GPU 上按 NVT 方案升温。
读取已检查的最小化坐标，150 ps 内从 10 K 升到 300 K，再维持 50 ps。
--dry-run 只预览参数。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import main
from md_protocol import run_stage

if __name__ == "__main__":
    sys.exit(main(7, lambda case, args: run_stage(7, case, args), __doc__))
