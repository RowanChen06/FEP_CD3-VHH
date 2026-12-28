#!/usr/bin/env python3
"""第 6 步，比较建模初态和四轮末态，按 min4 的最终梯度及结构质量验收。
按轮统计末段梯度波动和 GMAX 原子频率。异常提前停止、线搜索失败等单独复核。
新报告及异常端点的 min_review.csv 写入 6_min_check/min4/，不沿用旧确认。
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
