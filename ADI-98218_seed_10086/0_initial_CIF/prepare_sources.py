#!/usr/bin/env python3
"""第 0 步，核验清单登记的 RFD4 原始复合物。
通常直接读本地 generated.cif。缺文件时可从指定的本地仓库或固定提交恢复。
--check-only 只读，--kept 包含所有父代与保留子代。AF3 文件不进入计算。"""

import os
import re
import sys
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import main, require


def prepare(case, args):
    source = case.source["source_path"]
    if args.fetch:
        repo = os.environ.get("FEP_RFD4_REPOSITORY", "RowanChen06/rfd4-CD3-VHH")
        require(
            re.fullmatch(r"[A-Za-z0-9_-]+/[A-Za-z0-9_.-]+", repo), "FEP_RFD4_REPOSITORY 应为 owner/repo"
        )
        url = (
            f"https://raw.githubusercontent.com/{repo}/"
            + case.source["source_commit"]
            + "/"
            + quote(source, safe="/")
        )
        origin = url
    else:
        origin = (args.rfd4_root / source) if args.rfd4_root else case.local
    if args.dry_run:
        print(f"  {origin}  SHA256={case.source['sha256']}")
        return
    from rfd4 import read_generated

    target = case.local
    if args.fetch and target.is_file():
        origin = target
        data = target.read_bytes()
    elif args.fetch:
        with urlopen(url, timeout=60) as stream:
            data = stream.read()
    else:
        data = origin.read_bytes()
    _, qc = read_generated(case, data)
    if target.exists():
        require(
            origin == target or target.read_bytes() == data, f"Local generated.cif differs: {target}"
        )
    elif args.run:
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as handle:
            handle.write(data)
    print(
        f"  SHA256, D/E, H({case.length}) and mutations verified. "
        f"nonfinite B={qc['nonfinite_b_iso']}, occupancy=0: {len(qc['zero_occupancy'])}"
    )
    for warning in qc["warnings"]:
        print(f"  REVIEW {warning}")


if __name__ == "__main__":
    sys.exit(main(0, prepare, __doc__))
