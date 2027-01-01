"""第 10 步命令行。按转换选择复合物和游离态，按 A 端分组复用拓扑。
先确认联合侧链，再确认普通离子，最后生成移水和补偿离子建议。整批所选支路通过后才可构建。
"""

import argparse
import csv
import json
import os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from hashlib import sha256

import fep_common
from fep_common import SYSTEMS, digest, require

from leap_build.report import _write_reports
from md_workflow import segments, selection

from . import ion_review, sidechain_review, solvent_ion_review, water_review
from .config import load
from .plan import (
    DEFAULT_BATCH,
    HERE,
    batch_root,
    identifier,
    metadata,
    paired_plans,
    select,
)
from .records import (
    MANIFEST_NAME,
    approvals,
    approve_sidechain,
    approve_solvent,
    check_destination,
    endpoint_paths,
    identity,
    publication,
    trajectory_digest,
    verify_disulfides,
    verify_endpoint,
    verify_result,
)

SALT_MODES = ("salt-suggest", "salt-review")
LATER_MODES = ("suggest", "review", "run", "status")
SUGGESTIONS = ("side-suggest", "salt-suggest", "suggest")

FIELDS = (
    "comparison_id",
    "transformation_id",
    "system",
    "step_from",
    "step_to",
    "mutations",
    "delta_charge_e",
    "status",
    "quality",
    "review_codes",
    "hybrid_natom",
    "coion_count",
    "water_count",
    "moved_waters",
    "moved_solvent_ions",
    "kept_waters",
    "parmed",
    "numerical_status",
    "pmemd_status",
    "directory",
    "error",
)


def result(plan):
    return dict(
        plan.identity,
        directory=plan.directory.relative_to(HERE).as_posix(),
        review_codes="|".join(plan.flags),
    )


class Source:
    """同一组建议只载入一次 A，水和补偿离子至多共同扫描一次全水末段。"""

    def __init__(self, case, cfg, disulfides):
        self.case = case
        self.cfg = cfg
        self.disulfides = disulfides
        self.choice = self.seen = self.original = self.stats = None
        self.ids = self.cavities = self.history = None
        self.salt_history = self.bulk = self.monitor = None

    def verify(self):
        files = endpoint_paths(self.case)
        if self.seen is None:
            self.choice = verify_endpoint(self.case, self.disulfides)
            self.seen = [(path, digest(path)) for path in files]
        else:
            require(
                [(path, digest(path)) for path in files] == self.seen, "A 端输入变化，不能继续复用"
            )

    def physical(self):
        if self.original is None:
            from .build import load_physical

            self.original = load_physical(self.case, metadata(self.case), self.cfg)
        return self.original

    def sidechains(self, plan, expected, sides, mode, deep):
        """仅依赖蛋白和 B 端轨迹，绝不提前选择水或补偿离子。"""
        from .build import load_physical
        from .sidechains import candidates

        sid = sides.source(plan, expected)
        previous = sides.existing(plan, sid)
        if mode == "side-review":
            approve_sidechain(plan, expected, sides)
        if previous and not deep:
            return previous
        a = self.physical()
        b = load_physical(plan.b, metadata(plan.b), self.cfg)
        items = candidates(plan, a, b, self.cfg)
        rows = sidechain_review.evidence(plan, sid, items)
        if mode == "side-review":
            require(rows == previous, "轨迹重新取样与侧链明细不一致")
        return rows

    def collect_salt(self, plan, expected, salts, deep):
        """只回放已选侧链，记录普通离子与蛋白的接触，不提前生成移水证据。"""
        from .build import load_physical
        from .sidechains import replay
        from .solvent_ions import contacts
        from .solvent_sites import solutes

        sid = solvent_ion_review.source_id(expected)
        prior = None if deep else salts.existing(plan, sid)
        if prior:
            if prior[0]["atom"] and not plan.delta:
                trajectory_digest(plan.a)
            return dict(sid=sid, prior=prior)
        a = self.physical()
        b = load_physical(plan.b, metadata(plan.b), self.cfg)
        a, placed = replay(plan, a, b, self.cfg, expected["sidechain_review"])
        groups = contacts(a, b, placed, self.cfg)
        return dict(sid=sid, salt_groups=groups, solute=solutes(a, b, placed) if groups else None)

    def finish_salt(self, plan, draft, row, salts, mode):
        from .solvent_sites import Bulk

        details = draft.get("prior")
        if not details:
            groups = draft["salt_groups"]
            stats = {n: self.salt_history.result(n, self.stats[n]) for n in groups}
            sites = {}
            if any(not stat["protected"] for stat in stats.values()):
                if self.bulk is None:
                    self.bulk = Bulk(self.physical(), self.cfg)
                sites = self.bulk.choices(groups, draft["solute"], stats)
            details = solvent_ion_review.evidence(plan, draft["sid"], groups, sites, stats)
        if mode == "salt-review":
            require(details == salts.existing(plan, draft["sid"]), "普通离子复算与明细不符")
            row.update(status="APPROVED")
            return
        proposed = solvent_ion_review.suggestions(details)
        blocked = any(r["severity"] == "BLOCK" and not int(r["site_count"]) for r in proposed)
        row.update(
            status="NO_VALID_SET" if blocked else "SUGGESTED",
            salt_proposal=details,
            ions=" ".join(f"{r['species']}{r['atom']} {r['suggested_action']}" for r in proposed),
        )

    def collect(self, plan, expected, book, waters, deep):
        """先做逐转换几何检查，只保留小型明细，及时释放每个 B 端。"""
        from . import solvent_sites
        from .build import load_physical
        from .ion_pairs import _distances
        from .sidechains import replay
        from .water_contacts import by_oxygen, contacts, inventory
        from .water_history import History
        from .water_sites import Cavities

        draft = dict(wid=water_review.source_id(expected))
        if not deep:
            draft["water"] = waters.existing(plan, draft["wid"])
        if plan.delta:
            draft["iid"] = ion_review.source_id(expected)
            if not deep:
                draft["ion"] = book.existing(plan, draft["iid"])
        if draft.get("water") and (not plan.delta or draft.get("ion")):
            return draft
        a = self.physical()
        b = load_physical(plan.b, metadata(plan.b), self.cfg)
        a, placed = replay(plan, a, b, self.cfg, expected["sidechain_review"])
        salt = expected["solvent_ion_review"]
        a, audit = solvent_sites.apply(a, b, placed, self.cfg, salt)
        draft["reserved"] = {d["atom"] for d in salt["decisions"]}
        if not draft.get("water"):
            if self.ids is None:
                self.ids = inventory(a)
            groups = by_oxygen(contacts(a, b, placed, self.cfg, self.ids))
            draft.update(groups=groups, sites={})
            if groups:
                if placed.neighbor_a or audit["moves"]:
                    # 对照本支应用后的坐标判断末态配位，历史占有率仍来自原始 A 轨迹。
                    if self.monitor is None:
                        self.monitor = History(
                            self.physical(), self.ids, (), metadata(self.case)[0], self.cfg
                        )
                    draft["last"] = {
                        o: self.monitor.network(a.xyz, a.box, self.monitor.lookup[o])
                        for o in groups
                    }
                    cavities = Cavities(a, self.ids, self.cfg)
                else:
                    if self.cavities is None:
                        self.cavities = Cavities(a, self.ids, self.cfg)
                    cavities = self.cavities
                draft["sites"] = cavities.choices(b, placed, groups)
        if plan.delta and not draft.get("ion"):
            draft["pool"] = list(_distances(a, b, placed, plan.delta, self.cfg))
        return draft

    def scan(self, drafts):
        """同一所选 A 端只读一次轨迹。无冲突且不需离子证据时完全跳过。"""
        from .ion_pairs import scan_pairs
        from .water_history import History

        requested = {o for draft in drafts for o in draft.get("groups", {})}
        ordinary = {n for draft in drafts for n in draft.get("salt_groups", {})}
        if not requested and not ordinary and not any("pool" in d for d in drafts):
            return
        a = self.physical()
        observer = None
        if ordinary:
            from .solvent_ions import History as SaltHistory

            trajectory_digest(self.case)
            self.salt_history = SaltHistory(a, ordinary, self.cfg)
            observer = self.salt_history.observe
        elif requested:
            trajectory_digest(self.case)
            self.history = History(a, self.ids, requested, metadata(self.case)[0], self.cfg)
            observer = self.history.observe
        target = selection.selected(self.case)
        params = None
        if target.version != segments.BASE:
            _, params = segments.checked(self.case, target.version)
        self.stats = scan_pairs(
            a,
            target.file("nc"),
            self.cfg,
            params=params,
            observer=observer,
            protein_and_ions=bool(ordinary),
        )

    def finish(self, plan, draft, row, book, waters, mode):
        from .ion_pairs import rank

        wd = draft.get("water") or water_review.evidence(
            plan,
            draft["wid"],
            len(self.ids),
            draft["groups"],
            draft["sites"],
            self.history,
            draft.get("last"),
        )
        proposed = water_review.suggestions(wd)
        blocked = any(r["severity"] == "BLOCK" and r["site_count"] == "0" for r in proposed)
        if mode == "review":
            require(wd == waters.existing(plan, draft["wid"]), "重新计算的水分子证据与明细不符")
        else:
            row.update(water_proposal=wd)
        if plan.delta:
            details = draft.get("ion")
            if not details:
                pool = rank(
                    self.physical(),
                    plan.delta,
                    self.cfg,
                    self.stats,
                    draft["pool"],
                    draft["reserved"],
                )
                details = ion_review.evidence(plan, draft["iid"], pool)
            if mode == "review":
                require(
                    details == book.existing(plan, draft["iid"]), "重新计算的离子证据与明细不符"
                )
            else:
                ions = ion_review.suggestions(details)
                blocked |= ions[0]["hint"] != "CHECK"
                row.update(proposal=details, ions=" ".join(r["suggested_atom"] for r in ions))
        row["water_hits"] = sum(bool(r["oxygen"]) for r in proposed)
        row["status"] = (
            "APPROVED" if mode == "review" else ("NO_VALID_SET" if blocked else "SUGGESTED")
        )


def _check_tables(*tables):
    for table in tables:
        if table is not None:
            table.check_unchanged()


def _failed(row, exc):
    row.update(status="FAIL", quality="FAIL", error=f"{type(exc).__name__} {exc}")


def group(plans, cfg, mode, deep, disulfides=None, book=None, waters=None, sides=None, salts=None):
    """同组复用一个 A 端、候选空隙和末段扫描。建议由主进程统一合并。"""
    fep_common.STRICT_VERIFY = deep
    source = Source(plans[0].a, cfg, disulfides)
    rows, drafts = [], []
    if waters is None and mode in LATER_MODES:
        waters = water_review.Review(plans[0].after_ions)
    if salts is None and mode in SALT_MODES + LATER_MODES:
        salts = solvent_ion_review.Review(plans[0].workspace)
    if sides is None and mode != "check":
        sides = sidechain_review.Review(plans[0].workspace)
    tables = (disulfides, book, waters, sides, salts)
    for plan in plans:
        row = result(plan)
        rows.append(row)
        try:
            if not (plan.directory / MANIFEST_NAME).is_file():
                if mode in ("status", "run"):
                    check_destination(plan.directory)
                if mode == "status":
                    row.update(status="PENDING")
                    continue
                missing = [
                    case.name for case in (plan.a, plan.b) if not endpoint_paths(case)[-1].is_file()
                ]
                if missing:
                    row.update(status="WAITING", error=f"等待第 9 步末态报告 {', '.join(missing)}")
                    continue
            source.verify()
            choice = verify_endpoint(plan.b, disulfides)
            reviews = (*tables, source.choice, choice)
            if mode == "check":
                trajectory_digest(plan.b)
                if plan.delta:
                    trajectory_digest(plan.a)
                row.update(status="READY")
                continue
            expected = identity(plan, cfg)
            if mode in ("side-suggest", "side-review"):
                details = source.sidechains(plan, expected, sides, mode, deep)
                suggestion = sidechain_review.suggestions(details)[0]
                _check_tables(*reviews)
                if mode == "side-review":
                    row.update(status="APPROVED")
                else:
                    candidate = suggestion["suggested_candidate"]
                    row.update(
                        status="SUGGESTED" if candidate else "NO_VALID_SET",
                        candidate=candidate,
                        side_proposal=details,
                    )
                continue
            if mode in SALT_MODES:
                if mode == "salt-review":
                    approve_solvent(plan, expected, sides, salts)
                else:
                    approve_sidechain(plan, expected, sides)
                draft = source.collect_salt(plan, expected, salts, deep)
                drafts.append((plan, row, draft, choice))
                continue
            if mode == "suggest":
                approve_solvent(plan, expected, sides, salts)
            else:
                approvals(plan, expected, book, waters, sides, salts)
            if mode == "suggest" or (mode == "review" and deep):
                draft = source.collect(plan, expected, book, waters, deep)
                drafts.append((plan, row, draft, choice))
                continue
            _check_tables(*reviews)
            if mode == "review":
                row.update(status="APPROVED")
                continue
            if mode == "status":
                row.update(verify_result(plan.directory, expected), status="VERIFIED")
                continue
            require(mode == "run", "仅 --run 可构建混合拓扑")
            with publication(plan, expected, reviews=reviews) as (work, outcome):
                if work is None:
                    _check_tables(*reviews)
                    row.update(outcome, status="SKIP")
                    continue
                from .build import build, load_physical

                original = source.physical()
                mutant = load_physical(plan.b, metadata(plan.b), cfg)
                try:
                    outcome.update(
                        build(
                            work,
                            plan,
                            original,
                            mutant,
                            cfg,
                            approved=expected.get("ion_review", ()),
                            water=expected["water_review"],
                            sidechain=expected["sidechain_review"],
                            solvent=expected["solvent_ion_review"],
                        )
                    )
                finally:
                    del mutant
            row.update(outcome, status="BUILT")
        except Exception as exc:
            _failed(row, exc)
    if drafts:
        try:
            source.scan([d for _, _, d, _ in drafts])
            source.choice.check_unchanged()
            for plan, row, draft, choice in drafts:
                try:
                    choice.check_unchanged()
                    if mode in SALT_MODES:
                        source.finish_salt(plan, draft, row, salts, mode)
                    else:
                        source.finish(plan, draft, row, book, waters, mode)
                except Exception as exc:
                    _failed(row, exc)
        except Exception as exc:
            for _, row, _, _ in drafts:
                _failed(row, exc)
    for plan, row in zip(plans, rows, strict=True):
        details = row.get("quality", "") if row.get("quality") != row.get("status") else ""
        water = f"冲突水 {row['water_hits']}" if "water_hits" in row else ""
        print(
            f"  {plan.a.system} {plan.a.name} -> {plan.b.name} {row.get('status', '')} "
            f"{row.get('candidate', row.get('ions', details))} {water} {row.get('error', '')}".rstrip(),
            flush=True,
        )
    return rows


def _reports_present(plan):
    # 一条支路尚未确认时，交由 group 单独报错，仍检查其他就绪的端点。
    try:
        return all(endpoint_paths(c)[-1].is_file() for c in (plan.a, plan.b))
    except (*fep_common.ERRORS, csv.Error, TypeError):
        return False


def run_groups(plans, args, cfg):
    if not plans:
        return []
    root = plans[0].workspace
    require(all(p.workspace == root for p in plans), "不允许混用第 10 步批次")
    charged = [plan for plan in plans if plan.delta]
    sides = sidechain_review.Review(root) if args.mode != "check" else None
    salts = solvent_ion_review.Review(root) if args.mode in SALT_MODES + LATER_MODES else None
    waters = water_review.Review(plans[0].after_ions) if args.mode in LATER_MODES else None
    fep_common.STRICT_VERIFY = args.verify_all
    book = None
    if charged and (
        args.mode in ("suggest", "review", "run")
        or (args.mode == "status" and any((p.directory / MANIFEST_NAME).is_file() for p in charged))
    ):
        book = ion_review.Review(plans[0].after_ions)
    if args.mode in ("salt-suggest", "suggest", "run"):
        # 在整个批次开始前检查所有需要人工决定的支路，防止已有部分产物才发现缺行。
        for p in plans:
            if args.mode == "run":
                approvals(p, identity(p, cfg), book, waters, sides, salts)
            elif args.mode == "suggest":
                approve_solvent(p, identity(p, cfg), sides, salts)
            else:
                approve_sidechain(p, identity(p, cfg), sides)

    grouped = defaultdict(list)
    for plan in plans:
        grouped[plan.a.name, plan.a.system].append(plan)
    candidates = {
        case.name: case
        for p in plans
        if (p.directory / MANIFEST_NAME).is_file()
        or (args.mode != "status" and _reports_present(p))
        for case in (p.a, p.b)
    }
    disulfides = (
        verify_disulfides(list(candidates.values()), args.verify_all) if candidates else None
    )
    tasks = [
        (items, cfg, args.mode, args.verify_all, disulfides, book, waters, sides, salts)
        for items in grouped.values()
    ]
    count = min(args.jobs, len(tasks))
    if count <= 1:
        rows = [row for task in tasks for row in group(*task)]
    else:
        # ParmEd 和 sander 有可变的进程级状态，各组用独立进程。
        with ProcessPoolExecutor(max_workers=count) as pool:
            futures = [pool.submit(group, *task) for task in tasks]
            rows = [row for future in futures for row in future.result()]
    _check_tables(disulfides, book, waters, sides, salts)
    if args.mode in SUGGESTIONS:
        if any(row["status"] in ("FAIL", "WAITING") for row in rows):
            print("本批未全部就绪，保留原表。可用 --comparison 或 --system 缩小选择。")
        else:
            if args.mode == "side-suggest":
                batches = [(sides, sidechain_review, [row.pop("side_proposal") for row in rows])]
            elif args.mode == "salt-suggest":
                batches = [(salts, solvent_ion_review, [row.pop("salt_proposal") for row in rows])]
            else:
                batches = [(waters, water_review, [row.pop("water_proposal") for row in rows])]
                if book is not None:
                    batches.append(
                        (
                            book,
                            ion_review,
                            [row.pop("proposal") for row in rows if "proposal" in row],
                        )
                    )
            lookup = {ion_review.key(p): p for p in plans}
            require(load() == cfg, "生成建议期间参数发生变化")
            for _, module, proposals in batches:
                for details in proposals:
                    task = tuple(details[0][k] for k in ion_review.KEY)
                    plan = lookup[task]
                    if not plan.delta and (
                        (module is water_review and details[0]["oxygen"])
                        or (module is solvent_ion_review and details[0]["atom"])
                    ):
                        trajectory_digest(plan.a)
                    expected = identity(plan, cfg)
                    if module is sidechain_review:
                        sid = sides.source(plan, expected)
                    else:
                        if module is solvent_ion_review:
                            approve_sidechain(plan, expected, sides)
                        else:
                            approve_solvent(plan, expected, sides, salts)
                        sid = module.source_id(expected)
                    require(
                        details[0]["source_id"] == sid,
                        f"{task} 生成建议期间输入发生变化",
                    )
            target = plans[0].after_ions if args.mode == "suggest" else root
            target.mkdir(parents=True, exist_ok=True)
            updates = [(table, proposals) for table, _, proposals in batches]
            guards = {"side-suggest": (), "salt-suggest": (sides,), "suggest": (sides, salts)}
            ion_review.save_together(*updates, guards=guards[args.mode])
            for table, _ in updates:
                print(f"人工确认 {target / table.table}，只读明细 {target / table.detail}")
    return rows


def summary(rows, args):
    if args.all:
        suffix = "" if args.system == "both" else "_" + args.system
    else:
        key = json.dumps([sorted(set(args.comparison)), args.system])
        suffix = "_selection_" + sha256(key.encode()).hexdigest()[:12]
    name = f"hybrid_build_summary{suffix}.csv"
    base = batch_root(args.batch)
    base.mkdir(parents=True, exist_ok=True)
    _write_reports(base, {name: (FIELDS, rows)})
    print(f"汇总 {base / name}")


def main(description):
    parser = argparse.ArgumentParser(description=description, allow_abbrev=False)
    select_arg = parser.add_mutually_exclusive_group(required=True)
    select_arg.add_argument("--all", action="store_true", help="所有已启用的比较")
    select_arg.add_argument(
        "--comparison", action="append", metavar="ID", help="比较编号，可重复指定"
    )
    modes = parser.add_mutually_exclusive_group(required=True)
    for flag, value, help_text in (
        ("--dry-run", "preview", "仅预览方向、突变、编号、电荷和输出路径，不依赖第 9 步"),
        ("--check-inputs", "check", "只读核验第 9 步末态及全部交接记录"),
        ("--suggest-sidechains", "side-suggest", "生成蛋白冲突明细和侧链确认表，不选水或离子"),
        ("--check-sidechains", "side-review", "只读核验已选侧链，--verify-all 重新取样"),
        (
            "--suggest-solvent-ions",
            "salt-suggest",
            "检查普通 Na⁺/Cl⁻，生成稳定性证据和体相建议，暂不检查移水",
        ),
        (
            "--check-solvent-ions",
            "salt-review",
            "只读核验普通离子确认，--verify-all 重扫接触和轨迹",
        ),
        ("--suggest", "suggest", "检查水重叠并生成移水和补偿离子建议，保留人工决定，不构建"),
        ("--check-review", "review", "只读核验所选支路的水和补偿离子确认，不构建"),
        ("--status", "status", "只读核验已经发布的混合拓扑"),
        ("--run", "run", "构建缺失的混合拓扑，并写出本批汇总"),
    ):
        modes.add_argument(flag, dest="mode", action="store_const", const=value, help=help_text)
    parser.add_argument(
        "--verify-all", action="store_true", help="重算大文件摘要，建议和验表模式还会重新扫描轨迹"
    )
    parser.add_argument("--system", choices=(*SYSTEMS, "both"), default="both")
    parser.add_argument("--batch", default=DEFAULT_BATCH, help="隔离历史产物的第 10 步批次名")
    parser.add_argument(
        "--jobs", type=int, default=os.environ.get("FEP_HYBRID_JOBS", "1"), help="并行 A 端组数"
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs 应为正整数")
    try:
        identifier(args.batch)
        cfg = load()
        selection, lookup = select(args.comparison)
    except (ValueError, OSError, KeyError, RuntimeError) as exc:
        parser.error(str(exc))
    plans, rows, cache = [], [], {}
    systems = SYSTEMS if args.system == "both" else (args.system,)
    for edge in selection:
        try:
            for plan in paired_plans(edge, lookup, cache, cfg):
                if plan.a.system not in systems:
                    continue
                plan = replace(plan, batch=args.batch)
                plans.append(plan)
                if args.mode == "preview":
                    details = " ".join(
                        f"{c.mutation}(:{c.amber} {c.template_a}->{c.template_b})"
                        for c in plan.changes
                    )
                    ions = (
                        f" {abs(plan.delta)}×{'Na+' if plan.delta > 0 else 'Cl-'}"
                        if plan.delta
                        else ""
                    )
                    print(
                        f"{edge.comparison}/{edge.step or 'direct'} {plan.a.system} {edge.a} -> {edge.b} "
                        f"{details} ΔQ={plan.delta:+d} e{ions} {'|'.join(plan.flags) or '-'} "
                        f"-> {plan.directory.relative_to(HERE)}"
                    )
        except (ValueError, OSError, KeyError, IndexError, RuntimeError) as exc:
            print(f"FAIL {edge.comparison} {exc}")
            for system in systems:
                rows.append(
                    dict(
                        comparison_id=edge.comparison,
                        transformation_id=edge.step,
                        system=system,
                        step_from=edge.a,
                        step_to=edge.b,
                        status="FAIL",
                        quality="FAIL",
                        error=str(exc),
                    )
                )
    if rows and args.mode in (*SUGGESTIONS, "run"):
        print("所选转换存在计划错误，未写入建议或构建混合拓扑。")
        return 1
    if args.mode != "preview":
        try:
            rows.extend(run_groups(plans, args, cfg))
        except fep_common.ERRORS as exc:
            parser.error(str(exc))
    if args.mode == "run":
        summary(rows, args)
    statuses = Counter(row["status"] for row in rows)
    fail = statuses["FAIL"]
    review = sum(row.get("quality") == "REVIEW" for row in rows)
    waiting = statuses["WAITING"]
    counts = f"{len(selection)} 个转换，{len(selection) * len(systems)} 个体系，其中 {sum(p.delta != 0 for p in plans)} 个改变净电荷，需确认 {sum(abs(p.delta) for p in plans)} 个补偿离子"
    if args.mode == "preview":
        print(
            f"{counts}，{sum(bool(p.flags) for p in plans)} 个有预先复核提示，{fail} 个计划错误。只读预览。"
        )
    elif args.mode == "check":
        print(f"{counts}，{statuses['READY']} 个输入就绪，{waiting} 个等待上游，{fail} 个失败")
    elif args.mode in SUGGESTIONS:
        print(
            f"{counts}，{statuses['SUGGESTED']} 个有建议，{statuses['NO_VALID_SET']} 个无合格组合，"
            f"{waiting} 个等待上游，{fail} 个失败。仅生成建议，未构建。"
        )
    elif args.mode in ("side-review", "salt-review", "review"):
        print(
            f"{counts}，{statuses['APPROVED']} 个已确认，{waiting} 个等待上游，{fail} 个失败。只读验表。"
        )
    elif args.mode == "status":
        print(
            f"{counts}，{statuses['VERIFIED']} 个已核验，{statuses['PENDING']} 个未构建，"
            f"{review} 个待复核，{fail} 个失败"
        )
    else:
        print(
            f"{counts}，{statuses['BUILT']} 个新建，{statuses['SKIP']} 个复用，"
            f"{waiting} 个等待上游，{review} 个待复核，{fail} 个失败"
        )
    return int(bool(fail or review or waiting or statuses["NO_VALID_SET"]))
