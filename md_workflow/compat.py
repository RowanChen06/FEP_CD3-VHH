"""只读复用三轮方案之前的前两轮。仅接受已核对的脚本组合和不变的逐轮参数。
保留原收据和它在下游的 SHA-256，坐标、拓扑、日志及其他输入仍按原收据逐项核验。
"""

import json
from hashlib import sha256

from fep_common import STAGES, digest

# 两轮版 a975669 与三轮版。摘要涵盖所有第 5 步公共计算模块、入口及输入模板。
OLD = "84df18c5dab9adb5a57d76989ee0441cc5a1b629929f6b500840514d00fd37a3"
NEW = "92df1b7585eb38ba6e22c3e54d7016019203827f8b8ce2f4117f464eccc439d0"


def signature(code, local):
    return sha256(json.dumps({**code, **local}, sort_keys=True).encode()).hexdigest()


def legacy_inputs(info, current, root):
    """返回仅在内存中换算过入口及模板摘要的输入表。不匹配时拒绝继续。"""
    saved = info.get("project_inputs")
    if (
        info["label"] not in {"min1", "min"}
        or not isinstance(saved, dict)
        or saved.keys() != current.keys()
        or saved["parameters"] != current["parameters"]
        or not isinstance(saved["code"], dict)
        or saved["code"].keys() != current["code"].keys()
    ):
        return None
    paths = [f"{STAGES[5]}/{file}" for file in ("minimize.py", "min.in")]
    old = {p: info["inputs"].get(p) for p in paths}
    new = {p: digest(root / p) for p in paths}
    if signature(saved["code"], old) != OLD or signature(current["code"], new) != NEW:
        return None
    return {**info["inputs"], **new}
