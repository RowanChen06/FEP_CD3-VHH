"""第 5 步运行前检查端点目录。旧文件留在原处，明确报出冲突，禁止混用旧轮次。"""

import re

from . import ROUNDS

RESULT = re.compile(
    r"(min(?:\d+(?:_sd)?)?)(?:_metrics\.json|"
    r"\.(?:in|out|mdinfo|rst7|nc|engine\.log|metrics\.json|complete\.json))"
)


def check_layout(folder):
    """只查看当前端点，历史归档不参与状态判断或续算。"""
    if not folder.is_dir():
        return
    names = {path.name for path in folder.iterdir()}
    for name in sorted(names):
        match = RESULT.fullmatch(name)
        if not match:
            continue
        label = match[1]
        if label not in ROUNDS or name.endswith("_metrics.json"):
            raise ValueError(f"发现旧版最小化文件，请先独立归档对应批次 {folder / name}")
        if f"{label}.complete.json" not in names:
            raise ValueError(f"{label} 缺少完成记录，保留并核查已有文件 {folder / name}")
