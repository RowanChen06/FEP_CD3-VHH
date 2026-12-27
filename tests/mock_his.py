#!/usr/bin/env python3
"""仅供临时目录内的测试使用。伪造命令行证据来检查表格读写，不作科学预测。"""

import os
import sys
from pathlib import Path

root = Path(os.environ["HIS_TEST_DIR"])
assert root in Path.cwd().parents
args = sys.argv[1:]
pdb = Path(args[-1])
assert pdb.name == "input.pdb"
lines = pdb.read_text().splitlines()
rings = [s for s in lines if s.startswith("ATOM") and s[17:20] == "HIS" and s[12:16].strip() == "NE2"]
assert rings
bound = any(s.startswith("ATOM") and s[21] == "D" for s in lines)
with (root / "calls.log").open("a") as log:
    log.write(f"{args[0]} {bound}\n")
if args[0] == "--pH":
    assert float(args[1]) == float(os.environ.get("HIS_TEST_PH", "7.35"))
    with pdb.with_suffix(".pka").open("w") as out:
        print("HIS  23 Z  12.30   unrelated preamble", file=out)
        print("SUMMARY OF THIS PREDICTION", file=out)
        print("       Group      pKa  model-pKa", file=out)
        for s in rings:
            pka = 8.90 if bound and os.environ.get("HIS_TEST_SHIFT") else 6.10
            print(f"   HIS{int(s[22:26]):4d} {s[21]} {pka:8.2f}       6.50", file=out)
else:
    assert args[0] == "-BUILD"
    print("USER  MOD Synthetic test")
    for line in lines:
        print(line)
        if line in rings:
            z = float(line[46:54]) + 1
            print(line[:12] + " HE2" + line[16:46] + f"{z:8.3f}" + line[54:76] + " H   new")
