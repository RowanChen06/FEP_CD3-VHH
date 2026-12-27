"""第 2 步的二硫键复核入口。按本框架的序列筛选结果读取第 1 步两支 CIF。

根目录子程序负责几何、分组及读表。此处声明 CD3 与 VHH 的角色，沿用 residues.py
中的配对规则。检查已有 PDB 时只读编号表、SSBOND 和文件摘要，不调用转换或 HIS 工具。
"""

import sys
from dataclasses import replace
from types import SimpleNamespace

from fep_common import (
    REFERENCE,
    ROOT,
    STAGES,
    SYSTEMS,
    cases,
    digest,
    read_csv,
    receipt,
    require,
    verify,
)
from residues import AA, CD3, check_sequence, disulfides, sites, validate_map

sys.path.insert(0, str(ROOT.parent))
import disulfide_review as ss

HERE = ROOT / STAGES[2]
POLICY = ss.ReviewPolicy(tuple(CD3), shared_name="CD3", individual_name="VHH")


def configure(mode):
    mode.add_argument("--suggest", action="store_true", help="只从第 1 步两支 CIF 生成二硫键复核表")
    mode.add_argument("--check-review", action="store_true", help="只读核对二硫键决定与对应结构")


def check_existing(case, structure, pairs):
    """只复用有完整收据、来源未变且配对一致的第 2 步产物。"""
    pdb = case.directory(2) / "system.pdb"
    mapping = case.directory(2) / "residue_map.csv"
    if not receipt(case, 2, "pdb").exists():
        require(
            not pdb.exists() and not mapping.exists(), f"{case.name} 存在无完成记录的第 2 步产物"
        )
        return None
    verify(case, 2, "pdb")
    rows = read_csv(mapping)
    require(validate_map(case, rows) == structure.names, f"{mapping} 与第 1 步残基不一致")
    expected = {tuple(sorted(p)) for p in pairs}
    with pdb.open(encoding="ascii") as stream:
        observed = [
            tuple(sorted(((s[15], int(s[17:21])), (s[29], int(s[31:35])))))
            for s in stream
            if s.startswith("SSBOND")
        ]
    require(
        len(observed) == len(expected) and set(observed) == expected,
        f"{pdb} 的 SSBOND 与声明配对不符",
    )
    distances = {(r["pdb_chain"], int(r["pdb_resseq"])): r["sg_distance_angstrom"] for r in rows}
    result = {}
    for a, b in expected:
        require(distances[a] == distances[b], f"{mapping} 中 {a} 与 {b} 两端的 SG 距离不一致")
        result[ss.pair_label((a, b))] = float(distances[a])
    return result


def collect(case):
    verify(case, 1, "ecto")
    path = case.directory(1) / "structure.cif"
    model = ss.read_cif(path, digest(path))
    require(list(model.names) == list(sites(case)), f"{path} 的链或编号不符")
    check_sequence(case, "".join(AA[v] for (ch, _), v in model.names.items() if ch == "H"))
    pairs = tuple(disulfides(model.names))
    exists = check_existing(case, model, pairs)
    return ss.BondInput(
        case.name, case.system, "bound" if case.bound else "free", model, pairs
    ), exists


def preflight(selected, args, *, stage):
    """在任何端点写入或跳过前检查整批。局部选择仍核对原有共享决定的全部成员。"""
    suggesting = stage == 2 and args.suggest
    book = ss.Review(HERE)
    if not suggesting:
        require(book.choices, "请先执行第 2 步 --all --suggest，人工确认二硫键后再继续")
    designs = {case.name: case for case in selected}
    requested = set(designs)
    if stage != 2 or not args.all:
        missing = sorted(book.samples - requested)
        if missing:
            extra = cases(SimpleNamespace(all=False, design=missing, system="both"), 2)
            designs.update({case.name: case for case in extra})
    if not suggesting:
        require(book.samples == set(designs), "二硫键确认表的设计范围与输入不符，请先核对建议批次")
    inputs = []
    existing = {}
    for case in designs.values():
        for system in SYSTEMS:
            item, found = collect(replace(case, system=system))
            inputs.append(item)
            if found is not None:
                existing[item.sample, item.system] = found
    reference = ss.read_cif(REFERENCE, digest(REFERENCE))
    decisions, details, exceptions = book.evaluate(
        inputs, reference, POLICY, verify_all=args.verify_all
    )
    for row in details:
        key = row["sample"], row["system"]
        if key in existing:
            pair = row["pair"]
            # 编号表保留三位小数，复核明细保留四位，允许末位舍入差。
            require(
                abs(existing[key][pair] - float(row["sg_distance_A"])) <= 0.00055,
                f"{key} {pair} 与已保存的 Sγ–Sγ 距离不一致",
            )
    print(
        f"二硫键复核覆盖 {len(inputs)} 份 CIF，{len(details)} 条配对，"
        f"{len(decisions)} 项决定，{len(exceptions)} 条异常。只读核对已有 PDB {len(existing)} 份。",
        flush=True,
    )
    if suggesting:
        path = book.save(decisions, details, exceptions)
        print(f"请在 {path} 填写人工列。明细 {ss.DETAILS}，异常 {ss.EXCEPTIONS}。")
        print("仅生成二硫键复核表，未写入 PDB 或调用 HIS 计算。")
        return
    count = book.require_approved(decisions, requested)
    print(f"所选设计的 {count} 项二硫键决定已通过检查。")
    return book
