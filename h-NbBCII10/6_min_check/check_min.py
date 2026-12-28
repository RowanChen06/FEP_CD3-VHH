#!/usr/bin/env python3
"""第 6 步，逐体系复核三轮最小化。对照建模初态和三轮末态，以 min3 作为升温前的末态。
参数取自 config/simulation_config.toml。复核表 min_review.csv 只列出需人工判断的端点。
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
