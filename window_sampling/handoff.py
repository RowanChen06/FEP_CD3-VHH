"""只读校验当前框架的转换、第 9 步验收和第 10 步构建记录。
沿用第 10 步的校验器，既不补建上游，也不把未确认或失效的移水和补偿离子决定带入窗口。"""

import csv
import json
from dataclasses import dataclass, replace
from pathlib import Path
from threading import Lock

import fep_common
from amber_io import SOLVENT, Cell, read_restart
from fep_common import ROOT, SYSTEMS, digest, read_csv

from his_protonation import DETAILS, EXCEPTIONS, TABLE
from hybrid_topology import config as hybrid
from hybrid_topology import (
    ion_review,
    records,
    sidechain_review,
    solvent_ion_review,
    water_review,
)
from hybrid_topology.plan import HERE, MANIFEST, paired_plans, select
from md_workflow import review as min_review
from md_workflow import selection

from .config import CONFIG, check, labels
from .inputs import MASKS

STAGE = ROOT / "11_window_eq_prod"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def plans_for(args, hcfg):
    edges, lookup = select(args.comparison)
    cache, plans = {}, []
    for edge in edges:
        if args.transformation is not None and edge.step != args.transformation:
            continue
        for plan in paired_plans(edge, lookup, cache, hcfg):
            if args.system in ("both", plan.a.system):
                plans.append(replace(plan, batch=args.batch))
    check(plans and args.system in ("both", *SYSTEMS), "未选中有效的转换和支路")
    return plans


def validate_masks(plan, masks, ions, natom):
    check([masks["lambda0"], masks["lambda1"]] == [plan.edge.a, plan.edge.b], "掩码方向不符")
    groups = masks["atom_indices_1_based"]
    for key in MASKS:
        ids = groups[key]
        check(
            ids
            and all(type(i) is int and 1 <= i <= natom for i in ids)
            and ids == sorted(set(ids)),
            f"{key} 编号重复、越界或乱序",
        )
        # 只接受第 10 步生成的连续区间语法。按上限检查后再展开，避免大范围误输入。
        expanded = []
        check(masks[key].startswith("@"), f"{key} 缺少原子编号前缀")
        for block in masks[key][1:].split(","):
            a, sep, b = block.partition("-")
            start, stop = int(a), int(b if sep else a)
            check(1 <= start <= stop <= natom, f"{key} 区间无效")
            expanded.extend(range(start, stop + 1))
        check(expanded == ids, f"{key} 与展开的原子表不符")
    a, b, sa, sb = (set(groups[k]) for k in MASKS)
    check(not a & b and sa < a and sb < b, "两端重叠或软核区越界")
    pairs = masks["matched_pairs_1_based"]
    check(
        [p[0] for p in pairs] == sorted(a - sa) and [p[1] for p in pairs] == sorted(b - sb),
        "两端共用原子配对不一致",
    )
    co = {r["hybrid_atom"] for r in ions}
    check(
        len(co) == len(ions) == abs(plan.delta)
        and co <= sa
        and all(r["species"] == ("Na+" if plan.delta > 0 else "Cl-") for r in ions)
        and sum(r["charge_e"] for r in ions) == plan.delta,
        "补偿离子的编号、符号或数量不符",
    )


def local_residues(path, state, radius, neighbors):
    """按混合拓扑编号取 A/B 突变区重原子的邻域并集，使用周期盒。显式纳入已调整邻居。"""
    import numpy as np

    from hybrid_topology.geometry import Box
    from hybrid_topology.ion_pairs import _squared_distances

    box = Box(state.box)
    check(radius < box.cell.fast_radius, "蛋白局部半径超过半盒高")
    xyz = np.asarray(state.coordinates).reshape(-1, 3)
    centers, ids, residues, known = [], [], [], set()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["hybrid_resname"].upper() in SOLVENT:
                break
            if row["atom_name"].lstrip("0123456789").startswith("H"):
                continue
            n, i = int(row["hybrid_residue"]), int(row["hybrid_atom"]) - 1
            if row["role"] != "shared":
                centers.append(i)
            elif row["hybrid_resname"] in {"CYX", "PRO", "GLY", "NME", "ACE", "NHE"}:
                continue
            if row["role"] == "shared":
                known.add(n)
            ids.append(i)
            residues.append(n)
    check(centers and set(neighbors) <= known, "突变区为空或侧链调整邻居不属于共享蛋白")
    region = set(neighbors)
    points = xyz[ids]
    residues = np.asarray(residues)
    for i in centers:
        near = _squared_distances(box, points - xyz[i], radius) <= radius**2
        region.update(residues[near].tolist())
    return sorted(region)


def anchors(plan, masks, cfg):
    """只取两端完全共用的蛋白 Cα。位点下限施加在其最近的未突变 VHH 序列邻居上。"""
    residues = {
        int(r["amber_resseq"]): r for r in read_csv(plan.a.directory(4) / "residue_map.csv")
    }
    common, heavy = {}, []
    altered = set(
        masks["atom_indices_1_based"]["timask1"] + masks["atom_indices_1_based"]["timask2"]
    )
    with (plan.directory / "atom_mapping.csv").open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            if row["hybrid_resname"].upper() in SOLVENT:
                break
            if not row["atom_name"].lstrip("0123456789").startswith("H"):
                heavy.append(int(row["hybrid_atom"]))
            if row["role"] == "shared" and row["atom_name"] == "CA":
                res, idx = int(row["hybrid_residue"]), int(row["hybrid_atom"])
                check(
                    idx not in altered and res in residues and res not in common,
                    "共用 Cα 与突变区或残基映射冲突",
                )
                common[res] = idx
    vhh = {i: int(residues[i]["pdb_resseq"]) for i in common if residues[i]["pdb_chain"] == "H"}
    check(vhh, "找不到两端共用的 VHH Cα")
    sites = set()
    for c in plan.changes:
        nearest = min(abs(x - c.position) for x in vhh.values())
        sites.update(i for i, x in vhh.items() if abs(x - c.position) == nearest)
    r = cfg["restraint"]
    return [
        (atom, r["site_min_A"] if res in sites else r["protein_min_A"])
        for res, atom in common.items()
    ], heavy


class EndpointApprovals:
    """每个物理端点缓存一次人工复核，供引用它的比较、重复和窗口共享。
    固定产物仍核对摘要。可编辑表变化后按原有规则重新判定，只改备注不撤销批准。
    """

    def __init__(self, case, choice=None):
        self.case = case
        self.choice = choice if choice is not None else selection.confirmation(case)
        self.his = fep_common.his_review()
        self.his_files = tuple(self.his.HERE / name for name in (TABLE, DETAILS, EXCEPTIONS))
        self.minimum = ROOT / fep_common.MIN_CHECK_DIR / "min_review.csv"
        self.fixed = {
            path: digest(path)
            for path in (
                case.directory(3) / self.his.SNAPSHOT,
                fep_common.receipt(case, 6, "check"),
                case.directory(6) / "check_summary.json",
            )
        }
        self._lock = Lock()
        self._verified = None

    def _state(self):
        # 只缓存文件标识，不在每个端点保留整张 HIS 表。
        # 第 6 步无异常时可以没有复核表，删除原有批准表也必须触发复核。
        return (
            tuple(fep_common.stamp(path) for path in self.his_files),
            self.his.ph_value(),
            fep_common.stamp(self.minimum) if self.minimum.exists() else None,
        )

    def check_unchanged(self):
        with self._lock:
            # 启动与发布都复查第 9 步。即使 HIS 和最小化表没变，选版也可能已撤回。
            self.choice.check_unchanged()
            for path, sha in self.fixed.items():
                check(digest(path) == sha, f"人工复核对应的端点记录已改变 {path}")
            current = self._state()
            if current == self._verified:
                return
            # 复用两支 HIS 配对及快照检查，并按本端点 check_sha256 核对 APPROVE 和理由。
            self.his.approved_states(self.case)
            min_review.require_ready(self.case)
            check(self._state() == current, "核对期间 HIS 或最小化确认发生变化，请重试")
            self._verified = current


@dataclass
class Job:
    plan: object
    cfg: dict
    dest: Path
    natom: int
    masks: dict
    ions: list
    anchors: list
    heavy: list
    reviews: list
    source: dict
    watch: dict
    tables: tuple

    @property
    def key(self):
        return self.dest.relative_to(ROOT.parent).as_posix()

    @property
    def grid(self):
        return labels(self.cfg, self.plan.delta)

    @property
    def topology(self):
        return self.plan.directory / "hybrid.prmtop"

    @property
    def initial(self):
        return self.plan.directory / "hybrid.rst7"

    def unchanged(self):
        for path, sha in self.watch.items():
            check(digest(path) == sha, f"上游、配置或脚本在运行期间改变 {path}")
        for table in self.tables:
            table.check_unchanged()


def scripts():
    sources = [
        *sorted(Path(__file__).parent.glob("*.py")),
        STAGE / "prepare_windows.py",
        ROOT / "local_runtime.py",
        ROOT.parent / "md_workflow/trajectory.py",
        ROOT.parent / "md_workflow/logs.py",
    ]
    return {p: digest(p) for p in sources}


def verified_jobs(plans, cfg, hcfg, args):
    """同一批次每个物理端点只验收一次。已有 Stage 10 内容全部按 SHA-256 复核。"""
    for plan in plans:
        check(
            (plan.directory / records.MANIFEST_NAME).is_file(),
            f"等待第 10 步 {plan.directory / records.MANIFEST_NAME}",
        )
    fep_common.STRICT_VERIFY = args.verify_all
    unique = {(c.name, c.system): c for p in plans for c in (p.a, p.b)}
    ds = records.verify_disulfides(
        list({c.name: c for c in unique.values()}.values()), args.verify_all
    )
    root = plans[0].workspace
    check(all(p.workspace == root for p in plans), "不能混用不同构建批次")
    after = plans[0].after_ions
    salts = solvent_ion_review.Review(root)
    book = ion_review.Review(after) if any(p.delta for p in plans) else None
    waters = water_review.Review(after)
    sides = sidechain_review.Review(root)
    code = scripts()
    static = {p: digest(p) for p in [CONFIG, hybrid.CONFIG, MANIFEST, ROOT / "design_manifest.csv"]}
    approvals = {}
    for key, case in unique.items():
        choice = records.verify_endpoint(case, ds)
        approvals[key] = EndpointApprovals(case, choice)
    jobs = []
    for p in plans:
        base = p.directory
        expected = records.identity(p, hcfg)
        records.approvals(p, expected, book, waters, sides, salts)
        receipt = base / records.MANIFEST_NAME
        sha = digest(receipt)
        result = records.verify_result(base, expected)
        outputs = read(receipt)["outputs"]
        check(sha == digest(receipt), "读取时第 10 步记录发生变化")
        check(
            read(base / "validation/cross_endpoint_14.json")["status"] == "PASS",
            "跨端点 1–4 未通过",
        )
        for row in read_csv(base / "validation/endpoint_validation.csv"):
            check(abs(float(row["net_charge_e"])) <= hcfg["charge_tolerance_e"], "物理端点未电中性")
        masks = read(base / "masks.json")
        ions = read(base / "coions.json")["selected"]
        natom = result["hybrid_natom"]
        validate_masks(p, masks, ions, natom)
        state = read_restart(base / "hybrid.rst7")
        check(state.natom == natom and not state.velocities, "混合坐标应无速度，原子数要与拓扑一致")
        cell = Cell(state.box)
        check(cell.fast_radius > cfg["dynamics"]["cutoff_angstrom"], "非键截断超出周期盒安全距离")
        refs, heavy = anchors(p, masks, cfg) if ions else ([], [])
        if refs:
            check(max(r for _, r in refs) < cell.fast_radius, "单侧下限超出周期盒安全距离")
            for ion in ions:
                for atom, limit in refs:
                    distance = cell.distance(state.coordinates, ion["hybrid_atom"] - 1, atom - 1)
                    check(
                        distance >= limit,
                        f"补偿离子与 Cα {atom} 初始距离 {distance:.3f} Å，已进入约束区",
                    )
        dest = STAGE / base.relative_to(HERE) / "runs" / args.label
        check(dest.resolve() == dest and base.resolve() == base, "禁止用符号链接重定向阶段目录")
        watch = {
            **static,
            **code,
            receipt: sha,
            **{base / k: v for k, v in outputs.items()},
            **{ROOT.parent / k: v for k, v in expected["inputs"].items()},
        }
        for name in ("water_trajectory_sha256", "solvent_trajectory_sha256"):
            if name in expected:
                watch[selection.selected(p.a).file("nc")] = expected[name]
        # 离子选择已由当前 YES 决定逐项核对。其他需要查看的风险单独列出。
        reviews = sorted(set(result["review_codes"].split("|")) - {"", "COION"})
        source = {
            "framework": ROOT.name,
            "task": p.identity,
            "build_sha256": sha,
            "files": {k: v for k, v in outputs.items() if k in records.REQUIRED},
            "scripts": {k.relative_to(ROOT.parent).as_posix(): v for k, v in code.items()},
            "coions": ions,
            "batch": p.batch,
            "box": list(state.box),
            "sidechain_review": expected["sidechain_review"],
            "local_residues": local_residues(
                base / "atom_mapping.csv",
                state,
                cfg["relaxation"]["shell_A"],
                expected["sidechain_review"]["selection"]["neighbors"],
            ),
            "solvent_ion_review": expected["solvent_ion_review"],
            "water_review": expected["water_review"],
            "reviews": reviews,
        }
        tables = (ds, sides, salts, waters, book) if ions else (ds, sides, salts, waters)
        tables += tuple(approvals[c.name, c.system] for c in (p.a, p.b))
        job = Job(p, cfg, dest, natom, masks, ions, refs, heavy, reviews, source, watch, tables)
        job.unchanged()
        jobs.append(job)
    return jobs
