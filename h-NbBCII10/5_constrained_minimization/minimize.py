#!/usr/bin/env python3
"""第 5 步，在同一张 GPU 上依次进行三轮主链约束最小化，每轮达到 RMS 目标可提前结束。
参考坐标固定为第 4 步 system.inpcrd。按 min1.rst7 → min.rst7 → min3.rst7 交接。
读取 config/simulation_config.toml，已核验的轮次自动跳过。--dry-run 仅预览。"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from md_protocol import launch

if __name__ == "__main__":
    sys.exit(launch(5, __doc__))
