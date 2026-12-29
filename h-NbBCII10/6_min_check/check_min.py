#!/usr/bin/env python3
"""第 6 步，比较建模初态、第一轮和第二轮末态，按 min2.rst7 判断升温准备情况。
复查末段梯度和线搜索、键长、短接触、离子和复合物界面。
报告及待人工复核的 min_review.csv 写入 6_min_check/min2/，不沿用旧确认。
--dry-run 仅预览，不读取模拟结果，不调用 CPPTRAJ。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path[:0] = [str(Path(__file__).resolve().parents[n]) for n in (1, 2)]
from fep_common import main

from md_workflow.diagnostics import check, prepare
from md_workflow.review import check_summary

if __name__ == "__main__":
    sys.exit(main(6, check, __doc__, prepare_batch=prepare, report_batch=check_summary))
