#!/usr/bin/env python3
"""第 6 步，对照建模初态和三轮末态，按 min3_sd 的 RMS、GMAX 及结构质量验收。
阈值取自 config/simulation_config.toml。异常提前停止、线搜索失败等需单独复核。
新报告及异常端点的 min_review.csv 写入 6_min_check/min3_sd/，不沿用旧确认。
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
