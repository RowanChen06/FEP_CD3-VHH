"""第 3 步的调用层，读取本项目的转化清单、突变和两支 PDB。

每份 PDB 单独分析。向根目录 his_protonation 声明 CD3 的 D/E 链为共享链，
VHH 的 H 链按设计和体系单独确认。先整批读表核验，再交给 prepare_leap_pdb。
"""

import json
import os
import re
import sys
from dataclasses import replace
from functools import lru_cache

from fep_common import ROOT, STAGES, SYSTEMS, digest, read_csv, require, stamp, verify
from residues import CD3, validate_map

sys.path.insert(0, str(ROOT.parent))
import his_protonation as his

HERE = ROOT / STAGES[3]
SNAPSHOT = "his_decisions.json"
TABLE = HERE / his.TABLE
POLICY = his.ReviewPolicy(tuple(CD3), shared_name="CD3", individual_name="VHH")


def configure(parser, mode):
    mode.add_argument("--suggest", action="store_true", help="只评估两支 PDB 并生成 HIS 人工确认表")
    mode.add_argument(
        "--check-review", action="store_true", help="只核对输入、三张表和人工决定，不写 PDB"
    )
    parser.add_argument("--ph", type=float, help="本次 pH，默认读取 FEP_HIS_PH 或 7.35")


def ph_value():
    return float(os.environ.get("FEP_HIS_PH", his.DEFAULT_PH))


def planned_designs():
    """只从转化清单取端点，父代被多次引用时仍只准备一次。"""
    names = []
    for row in read_csv(ROOT / "transformation_manifest.csv"):
        if row["status"].lower() in {"cancelled", "canceled", "excluded", "disabled"}:
            continue
        require(row["endpoint_a"] and row["endpoint_b"], "转化清单中的端点不能为空")
        names.extend((row["endpoint_a"], row["endpoint_b"]))
    require(names, "转化清单中没有可选的端点")
    return list(dict.fromkeys(names))


def pair(case):
    return [replace(case, system=system) for system in SYSTEMS]


def pdb_input(case):
    labels = {}
    for change in case.row["mutations"].split():
        match = re.fullmatch(r"[A-Z](\d+)H", change)
        if match:
            labels["H", int(match[1])] = change
    return his.PDBInput(
        sample=case.name,
        system=case.system,
        path=case.directory(2) / "system.pdb",
        role="bound" if case.bound else "free",
        paired_chains=("H",),
        labels=labels,
    )


def map_sites(case):
    verify(case, 2, "pdb")
    rows = read_csv(case.directory(2) / "residue_map.csv")
    names = validate_map(case, rows)
    return {site for site, name in names.items() if name == "HIS"}


def selection(selected):
    unique = {case.name: case for case in selected}
    return [case for first in unique.values() for case in pair(first)]


def preflight(selected, args):
    """先验收全部输入和确认，再允许通用调度器发布任一端点。"""
    if args.ph is not None:
        os.environ["FEP_HIS_PH"] = str(args.ph)
    if not (args.suggest or args.check_review or args.run):
        return
    group = selection(selected)
    inputs = [pdb_input(case) for case in group]
    sites = {(x.name, x.system): map_sites(x) for x in group}
    for item in inputs:
        require(
            item.labels.keys() <= sites[item.sample, item.system],
            f"{item.sample} 突变标注与 HIS 位点不符",
        )
    if args.suggest:
        tools = his.Tools(
            propka=os.environ.get("PROPKA", "propka3"),
            reduce=os.environ.get("REDUCE", "reduce"),
            dictionary=os.environ.get("REDUCE_HET_DICT", ""),
            tag=os.environ.get("FEP_HIS_TOOL_TAG", ""),
        )
        path = his.suggest_grouped(
            inputs,
            HERE,
            POLICY,
            replace_all=args.all,
            ph=ph_value(),
            tools=tools,
            jobs=args.jobs or int(os.environ.get("FEP_CPU_JOBS", "4")),
        )
        print(f"已核对 {len(inputs)} 份 PDB，pH {ph_value():g}。请手动复核 {path}")
        print(
            f"CD3 每个位点统一确认，VHH 分别确认。只读明细 {his.DETAILS}，异常 {his.EXCEPTIONS}。"
        )
        print("复核后可使用 --check-review 只读检查。此次未生成 LEaP PDB。")
        return
    args.review_table, args.review_digest = his.load_grouped(HERE, POLICY)
    if args.all:
        require(
            set(args.review_table) == {x.sample for x in inputs},
            "确认表的设计范围与转化清单不一致，请检查清单与建议批次",
        )
    for key, expected in sites.items():
        sample, system = key
        rows = args.review_table.get(sample, {}).values()
        observed = {
            (r["chain"], int(r["pdb_resseq"])) for r in rows if r["chain"] and r["system"] == system
        }
        require(expected == observed, f"{key} 的 HIS 明细与第 2 步编号表不符")
    if args.check_review:
        decisions = {
            r["decision_id"]: r
            for sample in {x.sample for x in inputs}
            for r in args.review_table.get(sample, {}).values()
            if r["chain"]
        }
        print(f"只读检查 {len(inputs)} 份 PDB、{len(decisions)} 项决定。不写入 PDB。", flush=True)
    args.approved = his.read_confirmed(inputs, HERE, ph=ph_value(), table=args.review_table)
    for case in group:
        key = (case.name, case.system)
        require(sites[key] == set(args.approved[key]), f"{key} 已确认位点与第 2 步不符")
        if (case.directory(3) / "leap_pdb.complete.json").exists():
            verify(case, 3, "leap_pdb")
    if args.check_review:
        print(f"已核对 {len(inputs)} 份 PDB 的确认结果与位点映射。未生成 LEaP PDB。")


def snapshot(case, decisions, table):
    """在端点记录所用建议批次及最终状态，不将整张会继续增补的表当作固定输入。"""
    reference = next(iter(table[case.name].values()))["review_id"]
    return dict(
        sample=case.name,
        system=case.system,
        ph=ph_value(),
        review_id=reference,
        decision_ids=sorted(
            r["decision_id"]
            for r in table[case.name].values()
            if r["system"] == case.system and r["chain"]
        ),
        pdb_sha256=digest(case.directory(2) / "system.pdb"),
        states=[
            dict(chain=ch, pdb_resseq=i, state=state)
            for (ch, i), state in sorted(decisions.items())
        ],
    )


def current_table():
    return _table(tuple(stamp(HERE / name) for name in (his.TABLE, his.DETAILS, his.EXCEPTIONS)))


@lru_cache(maxsize=2)
def _table(metadata):
    return his.load_grouped(HERE, POLICY)[0]


def approved_states(case):
    """复查建议批次和实际状态。只改备注不会使已有结果失效。"""
    path = case.directory(3) / SNAPSHOT
    record = json.loads(path.read_text())
    inputs = [pdb_input(x) for x in pair(case)]
    table = current_table()
    approved = his.read_confirmed(inputs, HERE, ph=ph_value(), table=table)
    states = approved[case.name, case.system]
    require(
        record == snapshot(case, states, table), f"确认结果与已生成的 {path} 不符，请先归档旧结果"
    )
    return states


def template(name, site, decisions):
    if name == "HIS":
        require(decisions.get(site) in his.STATES, f"{site} 缺少已确认的 HIS 模板")
        return decisions[site]
    return "CYX" if name == "CYS" else name
