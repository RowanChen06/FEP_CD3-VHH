#!/usr/bin/env python3
"""第 8 步，在同一张 GPU 上依次完成三段 NPT 平衡。
从升温重启文件接续，按 config/simulation_config.toml 逐段降低主链约束，跳过已核验的段。
--dry-run 只预览三份输入。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(8, __doc__))
