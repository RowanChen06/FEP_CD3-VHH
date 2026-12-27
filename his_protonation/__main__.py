"""通用命令行入口。可单独复核一份 PDB 或两份配对 PDB，不查找项目目录或设计清单。

使用 python -m his_protonation --help 查看参数。此入口只生成建议或打印已确认模板。
"""

import argparse
import sys
from pathlib import Path

from . import DEFAULT_PH, PDBInput, Tools, read_confirmed, suggest


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--suggest", action="store_true", help="逐个评估并生成建议表")
    mode.add_argument("--check", action="store_true", help="只校验确认表并打印最终模板")
    parser.add_argument("--sample", required=True, help="自定义样本名")
    parser.add_argument("--out", type=Path, required=True, help="存放确认表与证据的目录")
    parser.add_argument("--ph", type=float, default=DEFAULT_PH)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--pdb", type=Path, help="单份未加氢 PDB")
    target.add_argument("--bound", type=Path, help="配对的结合态 PDB")
    parser.add_argument("--free", type=Path, help="配对的游离态 PDB")
    parser.add_argument("--chain", action="append", help="需逐位对照的共用链，可重复指定")
    parser.add_argument("--propka", default="propka3")
    parser.add_argument("--reduce", default="reduce")
    parser.add_argument("--dictionary", default="")
    args = parser.parse_args()
    if args.pdb:
        if args.free or args.chain:
            parser.error("--free 和 --chain 仅用于配对模式")
        inputs = [PDBInput(args.sample, "single", args.pdb)]
    else:
        if not args.free or not args.chain:
            parser.error("配对模式需 --bound、--free 和 --chain")
        inputs = [
            PDBInput(args.sample, role, path, role, tuple(args.chain))
            for role, path in (("bound", args.bound), ("free", args.free))
        ]
    try:
        if args.suggest:
            tools = Tools(args.propka, args.reduce, args.dictionary)
            print(suggest(inputs, args.out, ph=args.ph, tools=tools))
        else:
            for (sample, system), decisions in read_confirmed(inputs, args.out, ph=args.ph).items():
                print(
                    sample,
                    system,
                    " ".join(f"{ch}:{i}={s}" for (ch, i), s in decisions.items()) or "NO_HIS",
                )
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    sys.exit(main())
