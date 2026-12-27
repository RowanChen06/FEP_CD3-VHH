#!/usr/bin/env python3
"""第 9 步，检查 NPT 末态能否用于后续评估。
按清单核验拓扑、重启、H 链突变、周期盒和重原子键长。仅复合物统计界面接触。
按端点输出 PASS、REVIEW 或 FAIL。本步不计算结合自由能。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from fep_common import main

from md_workflow.endpoints import check, prepare, summarize
from md_workflow.endpoints import interface as interface

if __name__ == "__main__":
    sys.exit(main(9, check, __doc__, summarize, prepare_batch=prepare))
