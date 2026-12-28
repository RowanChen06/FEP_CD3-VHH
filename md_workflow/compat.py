"""只读复用已核实版本的 min1、min2、min3_sd。旧的混合算法 min3 不能替代 min3_sd。
保留原收据和它在下游的 SHA-256，坐标、拓扑、日志及其他输入仍按原收据逐项核验。
"""

import json
from hashlib import sha256

from fep_common import STAGES, digest

from . import ROUNDS

# 摘要涵盖第 5 步公共计算模块、入口及输入模板。按来源限定可复用的轮次。
PREVIOUS = {
    "84df18c5dab9adb5a57d76989ee0441cc5a1b629929f6b500840514d00fd37a3": ("min1", "min"),  # a975669
    "92df1b7585eb38ba6e22c3e54d7016019203827f8b8ce2f4117f464eccc439d0": ("min1", "min"),  # e34c277
    "76e3c0ae0a246899b56103c3478401b37ffd3cfbcc764f6811b173b02f8887ee": (
        "min1",
        "min",
        "min3_sd",
    ),  # fd36753
}
CURRENT = "14c74665cc249c951bad1bf2b22cddebe51f93ad244fadf1d7c7ea930acf0e78"


def signature(code, local):
    return sha256(json.dumps({**code, **local}, sort_keys=True).encode()).hexdigest()


def legacy_inputs(info, current, root):
    """返回仅在内存中换算过入口及模板摘要的输入表。不匹配时拒绝继续。"""
    saved = info.get("project_inputs")
    label = info["label"]
    if (
        not isinstance(saved, dict)
        or saved.keys() != current.keys()
        or saved["parameters"] != current["parameters"]
        or saved["parameters"]["round"] != ROUNDS.get(label)
        or not isinstance(saved["code"], dict)
        or saved["code"].keys() != current["code"].keys()
    ):
        return None
    paths = [f"{STAGES[5]}/{file}" for file in ("minimize.py", "min.in")]
    old = {p: info["inputs"].get(p) for p in paths}
    new = {p: digest(root / p) for p in paths}
    allowed = PREVIOUS.get(signature(saved["code"], old), ())
    if label not in allowed or signature(current["code"], new) != CURRENT:
        return None
    return {**info["inputs"], **new}
