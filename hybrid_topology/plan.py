"""按 comparison_id 组织方向明确的转换路径。只读预览使用第 4 步映射与科学参数。
多段路径按起点、终点连通关系排序，不按清单行号猜测。两条热力学支路共用同一转换。
"""

import itertools
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

from fep_common import ROOT, SYSTEMS, cases, read_csv, relative, require
from residues import AA, validate_map

HERE = ROOT / "10_hybrid_topology"
DEFAULT_BATCH = "sidechain_v1"
MANIFEST = ROOT / "transformation_manifest.csv"
KINDS = {"parent_vs_parent", "parent_vs_offspring", "offspring_vs_offspring"}
INACTIVE = {"cancelled", "canceled", "excluded", "disabled"}


@dataclass(frozen=True)
class Edge:
    comparison: str
    kind: str
    start: str
    end: str
    folder: str
    step: str
    a: str
    b: str

    def destination(self, system, *, batch=DEFAULT_BATCH):
        base = batch_root(batch) / relative(self.folder) / system
        result = base / self.step if self.step else base
        require(result.resolve() == result.absolute(), "输出路径越界或经过符号链接")
        return result


@dataclass(frozen=True)
class Change:
    position: int
    amber: int
    before: str
    after: str
    template_a: str
    template_b: str

    @property
    def mutation(self):
        return f"{self.before}{self.position}{self.after}"


@dataclass(frozen=True)
class Plan:
    edge: Edge
    a: object
    b: object
    changes: tuple
    delta: int
    flags: tuple
    batch: str = DEFAULT_BATCH

    @property
    def workspace(self):
        return batch_root(self.batch)

    @property
    def after_ions(self):
        """旧批次根目录的水和补偿离子表保留，只读取离子复核后独立生成的版本。"""
        path = self.workspace / "after_ions"
        require(path.resolve() == path.absolute(), "溶剂复核目录不能经过符号链接")
        return path

    @property
    def directory(self):
        return self.edge.destination(self.a.system, batch=self.batch)

    @property
    def mutations(self):
        return " ".join(c.mutation for c in self.changes)

    @property
    def identity(self):
        return dict(
            comparison_id=self.edge.comparison,
            transformation_id=self.edge.step,
            system=self.a.system,
            step_from=self.a.name,
            step_to=self.b.name,
            mutations=self.mutations,
            delta_charge_e=self.delta,
        )


def compact(indices):
    blocks = []
    for _, group in itertools.groupby(enumerate(indices), lambda x: x[1] - x[0]):
        numbers = [value for _, value in group]
        blocks.append(f"{numbers[0]}-{numbers[-1]}" if len(numbers) > 1 else str(numbers[0]))
    require(blocks, "空的 Amber 掩码")
    return "@" + ",".join(blocks)


def identifier(text):
    require(
        isinstance(text, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", text),
        f"不安全的编号 {text!r}",
    )
    return text


def batch_root(batch):
    """旧结果始终留在原处。一个新批次完整隔离确认表、汇总、构建和下游窗口。"""
    root = HERE / "batches" / identifier(batch)
    require(root.resolve() == root.absolute(), "阶段 10 批次目录不能经过符号链接")
    return root


def edges(rows, requested=None):
    groups = defaultdict(list)
    for r in rows:
        if r["status"].strip().lower() in INACTIVE:
            continue
        key = identifier(r["comparison_id"])
        if requested and key not in requested:
            continue
        groups[key].append(r)
    missing = set(requested or []) - groups.keys()
    require(not missing, f"没有启用的比较 {sorted(missing)}")
    require(groups, "转化清单中没有启用的比较")
    folders = set()
    result = []
    for key, items in groups.items():
        kinds = {
            (
                r["comparison_type"],
                identifier(r["endpoint_a"]),
                identifier(r["endpoint_b"]),
                r["relative_dir"],
            )
            for r in items
        }
        require(len(kinds) == 1, f"{key} 各段的比较定义或目录不一致")
        kind, start, end, folder = kinds.pop()
        parts = relative(folder).parts
        require(
            start != end
            and kind in KINDS
            and parts[0] == kind
            and parts[-1] == key
            and len(parts) == (3 if kind == "parent_vs_offspring" else 2)
            and Path(folder) not in folders,
            f"{key} 目录、端点或比较类型无效",
        )
        folders.add(Path(folder))
        todo = {}
        identifiers = set()
        for row in items:
            step, a, b = [row[k] for k in ("transformation_id", "step_from", "step_to")]
            if not any((step, a, b)):
                require(len(items) == 1, f"{key} 多段转换须逐行指定实际起止端点和编号")
                a, b = start, end
            else:
                identifier(step)
                identifier(a)
                identifier(b)
            require(
                step not in identifiers and a != b and a not in todo, f"{key} 分支、重复编号或自环"
            )
            identifiers.add(step)
            todo[a] = Edge(key, kind, start, end, folder, step, a, b)
        current = start
        while current in todo and current != end:
            edge = todo.pop(current)
            result.append(edge)
            current = edge.b
        require(
            not todo and current == end, f"{key} 从 {start} 到 {end} 的路径中断、成环或有多余段"
        )
    return result


def select(requested=None):
    selection = edges(read_csv(MANIFEST), requested)
    names = list(dict.fromkeys(n for edge in selection for n in (edge.a, edge.b)))
    endpoints = cases(SimpleNamespace(all=False, design=names, system="both"), 4)
    lookup = {(case.name, case.system): case for case in endpoints}
    for edge in selection:
        a, b = [lookup[n, SYSTEMS[0]].row for n in (edge.start, edge.end)]
        roles = tuple(row["role"] == "parent" for row in (a, b))
        require(
            roles
            == {
                "parent_vs_parent": (True, True),
                "parent_vs_offspring": (True, False),
                "offspring_vs_offspring": (False, False),
            }[edge.kind],
            f"{edge.comparison} 端点类型不符",
        )
        if edge.kind == "parent_vs_offspring":
            require(
                b["parent_id"] == edge.start == Path(edge.folder).parts[1],
                f"{edge.comparison} 父代不符",
            )
    return selection, lookup


def metadata(case):
    base = case.directory(4)
    rows = read_csv(base / "residue_map.csv")
    validate_map(case, rows)
    metrics = json.loads((base / "build_metrics.json").read_text())
    require(
        all(int(r["amber_resseq"]) == i for i, r in enumerate(rows, 1)), f"{base} Amber 编号异常"
    )
    require(metrics["solute_residues"] == len(rows), f"{base} 溶质残基数不符")
    require(
        metrics["protein_force_field"] == "ff14SB" and metrics["water_model"] == "TIP3P",
        "目前支持标准 ff14SB + TIP3P，不可丢弃 CMAP 或四点水虚位点",
    )
    return rows, metrics


def describe(edge, a, b, source_a, source_b, cfg):
    rows_a, ma = source_a
    rows_b, mb = source_b
    require(a.name == edge.a and b.name == edge.b and a.system == b.system, "端点与转换不匹配")
    require(a.length == b.length and len(rows_a) == len(rows_b), "插入或缺失需要单独的拓扑方案")
    require(ma["amber_inputs_sha256"] == mb["amber_inputs_sha256"], "两端 Amber 参数来源不一致")
    changes = []
    for ra, rb in zip(rows_a, rows_b, strict=True):
        for key in (
            "pdb_chain",
            "pdb_resseq",
            "pdb_icode",
            "amber_resseq",
            "disulfide_partner_pdb",
        ):
            require(ra[key] == rb[key], f"两端 {key} 不一致，检查编号及二硫键")
        if ra["resname"] == rb["resname"]:
            require(ra["amber_resname"] == rb["amber_resname"], "未突变残基的质子化或模板不同")
            continue
        require(ra["pdb_chain"] == "H" and not ra["disulfide_partner_pdb"], "禁止改动抗原或二硫键")
        changes.append(
            Change(
                int(ra["pdb_resseq"]),
                int(ra["amber_resseq"]),
                AA[ra["resname"]],
                AA[rb["resname"]],
                ra["amber_resname"],
                rb["amber_resname"],
            )
        )
    require(changes, f"{a.name} 和 {b.name} 没有独立的序列变化")
    qa, qb = ma["solute_charge_e"], mb["solute_charge_e"]
    require(type(qa) is int and type(qb) is int, "溶质净电荷应为整数")
    delta = qb - qa
    return Plan(edge, a, b, tuple(changes), delta, risk_flags(changes, delta, cfg))


def risk_flags(changes, delta, cfg):
    """在计划与实际构建时使用同一套复核规则。"""
    flags = []
    if delta:
        require(cfg["mode"] == "coion", f"ΔQ={delta:+d}，当前策略拒绝净电荷变化")
        flags.append("COION")
    if len(changes) >= cfg["multi_site_review_from"]:
        flags.append("MULTI_SITE")
    if any("P" in (c.before, c.after) for c in changes):
        flags.append("PRO_RING")
    if any("G" in (c.before, c.after) for c in changes):
        flags.append("GLY_CHIRALITY")
    return tuple(flags)


def paired_plans(edge, lookup, cache, cfg):
    """即使只构建一支，也核对四个端点的参数来源和两支的模板、净电荷变化。"""
    plans = []
    sources = set()
    for system in SYSTEMS:
        a, b = [lookup[name, system] for name in (edge.a, edge.b)]
        for case in (a, b):
            key = (case.name, case.system)
            if key not in cache:
                cache[key] = metadata(case)
            source = cache[key][1]["amber_inputs_sha256"]
            require(
                isinstance(source, str) and re.fullmatch(r"[0-9a-f]{64}", source),
                f"{key} 缺少有效的 Amber 参数摘要",
            )
            sources.add(source)
        plans.append(describe(edge, a, b, cache[a.name, system], cache[b.name, system], cfg))
    require(len(sources) == 1, f"{edge.comparison} 复合物和游离态的 Amber 参数来源不一致")

    def signature(plan):
        return (plan.delta, [(c.mutation, c.template_a, c.template_b) for c in plan.changes])

    require(
        signature(plans[0]) == signature(plans[1]),
        f"{edge.comparison} 两支突变、模板或净电荷变化不一致",
    )
    destinations = {p.directory.resolve() for p in plans}
    require(len(destinations) == len(SYSTEMS), "复合物与游离态使用了相同的输出目录")
    return plans
