#!/usr/bin/env python3
"""第 1 步，先按父代筛选 VHH 序列代表，再用同一份 RFD4 预测构建两支 CIF。

父代始终保留。子代只让 RFD4 的 keep=1 参与，按 ftag 和数字 rep 升序，
完整 H 链与父代相同则复用父代，其余同序列子代仅保留首个。不同父代互不合并。
--all --select-only 从第 0 步原件核对序列，写出 sequence_selection.csv，不生成结构。
--all --run 执行同一筛选。复合物保留 D/E/H 并给 CD3 两个截断端加 NME，
游离态直接提取 H 链。第 2 步沿用同一名单，两支都不重折叠、不优化坐标。
"""

import json
import math
import re
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import (  # noqa: E402
    ERRORS,
    REFERENCE,
    ROOT,
    STAGES,
    Case,
    SelectionError,
    digest,
    main,
    publish,
    read_csv,
    relative,
    require,
    stamp,
    write_csv,
)
from residues import AA, CD3, check_sequence  # noqa: E402

REPORT = ROOT / STAGES[1] / "sequence_selection.csv"
DERIVED = ("role", "canonical_id", "endpoint_subdir")
REASONS = {
    "parent": "父代，独立端点",
    "not_kept": "上游 keep=0，仅存档，不参加选代表",
    "same_as_parent": "保留子代与本父代 H 链相同，复用父代",
    "duplicate": "与同父代较早的保留子代 H 链相同，复用代表",
    "representative": "保留且与父代不同，该 H 链的首个保留子代",
}


def order_key(row):
    """从第 0 步自己的目录取生成编号，绝不从可能指向别人的 endpoint_subdir 取。"""
    name, parent = row["design_id"], row["parent_id"]
    folder = relative(row["source_dir"]).relative_to(STAGES[0])
    require(
        name and parent and re.fullmatch(r"[0-9a-f]{64}", row["h_sequence_sha256"]),
        f"{name} 缺少有效的父代或 H 链摘要",
    )
    if row["generation"] == "parent":
        require(
            name == parent and not row["keep"] and folder == Path(parent) / "parent",
            f"{name} 父代信息或目录不符",
        )
        return parent, "", -1
    match = re.fullmatch(r"(f[0-9]+)_rep([0-9]+)", folder.name)
    require(
        row["generation"] == "offspring"
        and name != parent
        and row["keep"] in {"0", "1"}
        and folder.parent == Path(parent) / "offspring"
        and match,
        f"{name} 子代信息不符，需要 keep=0/1 和 <父代>/offspring/fXXX_repN",
    )
    return parent, match[1], int(match[2])


def sequence_plan(designs):
    """按完整 H 链序列的 SHA-256 分组。输入中旧的 role、代表编号和端点目录不参与决策。"""
    require(designs, "设计清单为空")
    by_order = {}
    for row in designs.values():
        key = order_key(row)
        require(key not in by_order, f"同一父代下的生成编号重复 {key}")
        by_order[key] = row
    ordered = [by_order[key] for key in sorted(by_order)]
    representatives = {}
    # 第一遍只允许父代和通过上游筛选的子代占用名额。父代在本组内排第一。
    for row in ordered:
        parent = row["parent_id"]
        require(
            parent in designs and designs[parent]["generation"] == "parent",
            f"{row['design_id']} 缺少父代 {parent}",
        )
        if row["generation"] == "parent" or row["keep"] == "1":
            representatives.setdefault((parent, row["h_sequence_sha256"]), row["design_id"])

    # 第二遍给每个原件标明去向。keep=0 即使匹配已有序列，也只能追溯，不能建端点。
    result = {}
    for row in ordered:
        name, parent = row["design_id"], row["parent_id"]
        target = representatives.get((parent, row["h_sequence_sha256"]), "")
        if name == parent:
            role = "parent"
        elif row["keep"] == "0":
            role = "not_kept"
        elif target == parent:
            role = "same_as_parent"
        else:
            role = "representative" if name == target else "duplicate"
        folder = relative(designs[target]["source_dir"]).relative_to(STAGES[0]) if target else ""
        result[name] = dict(row, role=role, canonical_id=target, endpoint_subdir=str(folder))
    return result


def verify_sequence(case):
    """从原始 generated.cif 的 H 链逐残基核查分组键、长度和相对父代的突变。"""
    import gemmi

    data = case.local.read_bytes()
    require(sha256(data).hexdigest() == case.source["sha256"], f"Wrong SHA-256 for {case.name}")
    model = gemmi.make_structure_from_block(gemmi.cif.read_string(data).sole_block())
    require(
        len(model) == 1 and sum(c.name == "H" for c in model[0]) == 1,
        f"{case.name} 需要单一模型和一条 H 链",
    )
    check_sequence(case, "".join(AA[res.name] for res in model[0]["H"]))


def save_selection(rows):
    """仅发布整份通过校验的筛选表，内容相同时不改写。"""
    with tempfile.TemporaryDirectory(dir=REPORT.parent) as tmp:
        path = Path(tmp) / REPORT.name
        write_csv(path, rows)
        if not REPORT.exists() or REPORT.read_bytes() != path.read_bytes():
            path.replace(REPORT)


def selection_report(plan, sources, *, fresh):
    """完整核查时逐份读取原件。重复运行只复用原件和序列摘要均未改变的核查结果。"""
    # 每批只核对一次目录。未登记的原件没有上游 keep 信息，不能静默漏选。
    root = ROOT / STAGES[0]
    registered = {relative(item["local_path"]) for item in sources.values()}
    extra = sorted(
        path.relative_to(root)
        for pattern in ("*/parent/generated.cif", "*/offspring/*/generated.cif")
        for path in root.glob(pattern)
        if path.relative_to(root) not in registered
    )
    require(not extra, f"发现未登记的第 0 步原件，请核对两份清单 {extra}")
    cached = {}
    if REPORT.is_file() and not fresh:
        cached = {row.get("design_id"): row for row in read_csv(REPORT)}
    report = []
    for name, row in plan.items():
        require(name in sources, f"{name} 缺少第 0 步 generated.cif 来源记录")
        parent, tag, rep = order_key(row)
        case = Case(row, sources[name], plan[parent]["h_sequence_sha256"], "source")
        record = {
            "parent_id": parent,
            "design_id": name,
            "ftag": tag,
            "replicate": str(rep) if tag else "",
            "keep": row["keep"],
            "selected": "1" if row["role"] in {"parent", "representative"} else "0",
            "role": row["role"],
            "canonical_id": row["canonical_id"],
            "reason": REASONS[row["role"]],
            "mutations": row["mutations"],
            "n_changes": row["n_changes"],
            "h_length": row["h_length"],
            "endpoint_subdir": row["endpoint_subdir"],
            "h_sequence_sha256": row["h_sequence_sha256"],
            "parent_sha256": case.parent_hash,
            "generated_sha256": case.source["sha256"],
        }
        if cached.get(name) == record:
            require(digest(case.local) == case.source["sha256"], f"Wrong SHA-256 for {name}")
        else:
            verify_sequence(case)
        report.append(record)
    return report


def select_sequences(designs, sources, args, stage):
    """在公共调度器展开两支前调用。第 2 步复算清单规则，无需再解析原件。"""
    plan = sequence_plan(designs)
    only = stage == 1 and getattr(args, "select_only", False)
    problems = []
    for name, row in plan.items():
        for field in DERIVED:
            if designs[name].get(field) != row[field]:
                problems.append(f"{name} {field}: {designs[name].get(field)!r} 应为 {row[field]!r}")
    if problems:
        message = "筛选结果与 design_manifest.csv 不符，请复核后再运行\n" + "\n".join(problems)
        # 新批次可先独立算出这三列。构建结构前必须与已登记的端点一致。
        require(only, message)
        print("注意，仅输出重新计算的名单，不改写设计清单。", message, file=sys.stderr)
    if stage == 2:
        return plan

    counts = Counter(row["role"] for row in plan.values())
    print(
        "第 1 步序列筛选："
        f"父代 {counts['parent']}，未保留 {counts['not_kept']}，与父代同序列 {counts['same_as_parent']}，"
        f"子代间重复 {counts['duplicate']}，独立子代 {counts['representative']}"
    )
    full = getattr(args, "all", False)
    run = getattr(args, "run", False)
    deep = getattr(args, "verify_all", False)
    if getattr(args, "dry_run", False):
        for name, row in plan.items():
            if row["role"] not in {"parent", "representative"} and (full or name in args.design):
                print(
                    f"  {name}  {REASONS[row['role']]}  canonical_id={row['canonical_id'] or '-'}"
                )
    elif full and (only or run or deep):
        try:
            report = selection_report(plan, sources, fresh=only or deep)
            if only or run:
                save_selection(report)
                print(f"  已核对 {len(report)} 份原件，筛选明细见 {REPORT.relative_to(ROOT)}")
            elif REPORT.exists():
                require(
                    read_csv(REPORT) == report, "筛选明细与原件不符，请重新执行 --all --select-only"
                )
        except ERRORS as exc:
            raise SelectionError(f"第 1 步筛选检查失败，{exc}") from exc
    return plan


# RFD4 中的 CD3 正好止于截断处，没有后一残基可供定位 C 端 NME。
def unit(vector):
    length = vector.length()
    if not math.isfinite(length) or length < 1e-6:
        raise ValueError("Degenerate CD3 C-terminal geometry")
    return vector * (1.0 / length)


def planar_direction(axis, toward, angle_degrees):
    perpendicular = unit(toward - axis * axis.dot(toward))
    angle = math.radians(angle_degrees)
    return axis * math.cos(angle) - perpendicular * math.sin(angle)


def make_nme(last):
    import gemmi

    carbonyl = last["C"][0].pos
    oxygen = last["O"][0].pos
    alpha_carbon = last["CA"][0].pos
    direction = planar_direction(unit(oxygen - carbonyl), alpha_carbon - carbonyl, 123.0)
    nitrogen = carbonyl + direction * 1.33
    methyl = (
        nitrogen + planar_direction(unit(carbonyl - nitrogen), alpha_carbon - nitrogen, 121.7) * 1.45
    )
    cap = gemmi.Residue()
    cap.name = "NME"
    cap.seqid = gemmi.SeqId(last.seqid.num + 1, " ")
    cap.het_flag = "H"
    for name, element, position in (("N", "N", nitrogen), ("CH3", "C", methyl)):
        atom = gemmi.Atom()
        atom.name = name
        atom.element = gemmi.Element(element)
        atom.pos = position
        cap.add_atom(atom)
    return cap


def make_ecto(structure, bound):
    import gemmi

    # Create a new model so the free CIF cannot retain CD3 polymer tables.
    result = gemmi.Structure()
    result.name = "RFD4_CD3_VHH" if bound else "RFD4_VHH"
    model = gemmi.Model("1")
    for ch in ("D", "E", "H") if bound else ("H",):
        chain = structure[0][ch].clone()
        if ch in CD3:
            for number, res in enumerate(chain, CD3[ch][0]):
                res.seqid = gemmi.SeqId(number, " ")
            chain.add_residue(make_nme(chain[-1]))
        for position, res in enumerate(chain, 1):
            res.subchain = ch
            res.entity_id = ch
            res.entity_type = gemmi.EntityType.Polymer
            res.label_seq = position
            for atom in res:
                if not math.isfinite(atom.b_iso):
                    atom.b_iso = 0.0  # metadata only; no change to the predicted positions
        model.add_chain(chain)
    result.add_model(model)
    result.setup_entities()
    for entity in result.entities:
        entity.full_sequence = [r.name for r in result[0][entity.name]]
    result.assign_serial_numbers()
    return result


@lru_cache(maxsize=2)
def load_pair(path, file_stamp, reference_stamp, row, source, parent_hash):
    """两支共享一次 CIF 解析。make_ecto 复制需要的链，避免互相修改。"""
    from rfd4 import read_generated

    case = Case(dict(row), dict(source), parent_hash, "source")
    return read_generated(case, path.read_bytes())


def prepare(case, args):
    if args.dry_run:
        print("  generated.cif ->", "D22-105+NME E23-126+NME H" if case.bound else "H only")
        return
    with publish(case, 1, "ecto", [case.local, REFERENCE], ["structure.cif", "source.json"]) as work:
        if work is None:
            return
        raw, qc = load_pair(
            case.local,
            stamp(case.local),
            stamp(REFERENCE),
            tuple(case.row.items()),
            tuple(case.source.items()),
            case.parent_hash,
        )
        ecto = make_ecto(raw, case.bound)
        import gemmi

        groups = gemmi.MmcifOutputGroups(True)
        # 预测结构还没有实验晶胞或模拟盒，不能沿用 Gemmi 的默认 1 Å 晶胞。
        groups.cell = groups.symmetry = False
        groups.auth_all = True
        ecto.make_mmcif_document(groups).write_file(str(work / "structure.cif"))
        record = dict(case.identity, source=case.source, source_qc=qc, chains=[c.name for c in ecto[0]])
        (work / "source.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        print(f"  {len(qc['warnings'])} raw geometry notices, see source.json")


if __name__ == "__main__":
    sys.exit(main(1, prepare, __doc__, selector=select_sequences))
