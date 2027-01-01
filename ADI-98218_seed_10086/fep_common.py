"""管理一个 Framework 的样本选择、阶段目录和断点续跑。
启动前一次读取设计和来源清单，仅把尚未完成的端点交给本机调度。
写入时锁定端点目录，检查产物后最后发布校验记录，避免读到半成品。"""

import argparse
import csv
import fcntl
import json
import os
import re
import sys
import tempfile
from contextlib import contextmanager
from copy import copy
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
from itertools import pairwise
from pathlib import Path

from local_runtime import GPU_STAGES, dispatch, engine, ids, workers

STRICT_VERIFY = False
SS_REVIEW = None
ROOT = Path(__file__).resolve().parent
sys.path.insert(1, str(ROOT.parent))
from md_workflow import ROUNDS

STAGES = (
    "0_initial_CIF",
    "1_ecto_CIF",
    "2_pdb",
    "3_leap_pdb",
    "4_build",
    "5_constrained_minimization",
    "6_min_check",
    "7_heating",
    "8_npt_equilibration",
    "9_endpoint_check",
)
SYSTEMS = ("CD3-VHH", "VHH")
REFERENCE = ROOT / STAGES[0] / "CD3" / "CD3_ecto_D22-105_E23-126.cif"


class SelectionError(RuntimeError):
    """已选定框架，但第 0 步原件或第 1 步筛选表未通过检查。"""


def require(ok, message):
    if not ok:
        raise ValueError(message)


def stamp(path):
    st = path.stat()
    return (st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_dev, st.st_ino)


def digest(path):
    return _digest(path, stamp(path))


@lru_cache(maxsize=4096)
def _digest(path, metadata):
    """按路径、inode、时间和大小缓存本次调用的校验，文件变化后自动失效。"""
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    require(metadata == stamp(path), f"File changed during verification: {path}")
    return value.hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, fields=None):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def relative(value):
    path = Path(value)
    require(
        value and not path.is_absolute() and ".." not in path.parts and path.parts,
        f"Unsafe relative path: {value!r}",
    )
    return path


@dataclass(frozen=True)
class Case:
    row: dict
    source: dict
    parent_hash: str
    system: str

    @property
    def name(self):
        return self.row["design_id"]

    @property
    def bound(self):
        return self.system == SYSTEMS[0]

    @property
    def length(self):
        return int(self.row["h_length"])

    @property
    def local(self):
        return ROOT / STAGES[0] / relative(self.source["local_path"])

    def directory(self, stage):
        base = MIN_CHECK_DIR if stage == 6 else STAGES[stage]
        return ROOT / base / self.system / relative(self.row["endpoint_subdir"])

    @property
    def identity(self):
        return dict(
            design_id=self.name,
            system=self.system,
            generated_sha256=self.source["sha256"],
            h_sequence_sha256=self.row["h_sequence_sha256"],
            parent_sha256=self.parent_hash,
            mutations=self.row["mutations"],
            endpoint_subdir=self.row["endpoint_subdir"],
        )


@lru_cache(maxsize=1)
def disulfide_review():
    """在第 2 步入口加载二硫键复核，也供已有 PDB 进入后续建模前检查。"""
    return import_module("2_pdb.review_disulfides")


@lru_cache(maxsize=1)
def his_review():
    """仅在进入第 3 步或核对其产物时加载该阶段的调用脚本。"""
    return import_module("3_leap_pdb.review_his")


def cases(args, stage, selector=None):
    rows = read_csv(ROOT / "design_manifest.csv")
    designs = {row["design_id"]: row for row in rows}
    require(len(designs) == len(rows), "Duplicate design_id")
    sources = {}
    for item in read_csv(ROOT / STAGES[0] / "structure_sources.csv"):
        if Path(item["local_path"]).name != "generated.cif":
            continue
        name = item["design_id"]
        require(name in designs and name not in sources, f"Unknown or duplicate generated.cif: {name}")
        require(
            relative(item["source_path"]).name.endswith("_generated.cif")
            and re.fullmatch(r"[0-9a-f]{64}", item["sha256"])
            and re.fullmatch(r"[0-9a-f]{40}", item["source_commit"]),
            f"Invalid source: {name}",
        )
        require(
            Path(STAGES[0]) / relative(item["local_path"])
            == relative(designs[name]["source_dir"]) / "generated.cif",
            f"Source mismatch: {name}",
        )
        sources[name] = item
    if stage in (1, 2):
        # 在 --all / --design 和两支展开之前，统一按第 1 步规则确定哪些设计有独立端点。
        if selector is None:
            selector = import_module("1_ecto_CIF.prepare_ecto").select_sequences
        designs = selector(designs, sources, args, stage)
    canonical = {}
    destinations = set()
    for name, row in designs.items():
        if row["role"] not in {"parent", "representative"}:
            continue
        require(
            row["canonical_id"] == name and (row["role"] == "parent" or row["keep"] == "1"),
            f"Invalid canonical role: {name}",
        )
        subdir = relative(row["endpoint_subdir"])
        require(
            subdir not in destinations and Path(STAGES[0]) / subdir == relative(row["source_dir"]),
            f"Duplicate or mismatched endpoint_subdir: {name}",
        )
        canonical[name] = subdir
        destinations.add(subdir)

    names = args.design or list(canonical)
    if stage >= 3 and getattr(args, "all", False):
        # 显式多段转换还需要中间端点。只遍历一次清单，保持首次出现顺序。
        names = []
        for edge in read_csv(ROOT / "transformation_manifest.csv"):
            if edge["status"].strip().lower() in {"cancelled", "canceled", "excluded", "disabled"}:
                continue
            require(edge["endpoint_a"] and edge["endpoint_b"], "转化清单中的端点不能为空")
            names.extend((edge["endpoint_a"], edge["endpoint_b"]))
            names.extend(edge[key] for key in ("step_from", "step_to") if edge.get(key))
        require(names, "转化清单中没有可选的端点")
    if stage == 0 and args.kept:
        names = [key for key, r in designs.items() if r["role"] == "parent" or r["keep"] == "1"]
    systems = ("source",) if stage == 0 else (SYSTEMS if args.system == "both" else (args.system,))
    selected = []
    for name in dict.fromkeys(names):
        require(name in designs and name in sources, f"Unknown design or missing RFD4 source: {name}")
        row = designs[name]
        parent = designs.get(row["parent_id"])
        require(parent and parent["role"] == "parent", f"Missing parent for {name}")
        require(
            stage == 0 or name in canonical,
            f"{name} ({row['role']}) has no independent endpoint, canonical_id={row['canonical_id']!r}",
        )
        for system in systems:
            selected.append(Case(row, sources[name], parent["h_sequence_sha256"], system))
    require(selected, "No matching designs")
    return selected


LABELS = {
    1: ("ecto",),
    2: ("pdb",),
    3: ("leap_pdb",),
    4: ("build",),
    5: ROUNDS,
    6: ("check",),
    7: ("heat",),
    8: ("npt1", "npt2", "npt3"),
}
# 复核输出按末轮配置名分开保存。入口和模板仍在第 6 步根目录。
MIN_CHECK_DIR = Path(STAGES[6]) / ROUNDS[-1]
# 依赖按实际交接顺序核验。缺失中间一段时不允许从孤立的末段记录继续。
PREVIOUS = {
    (5, LABELS[5][0]): (4, "build"),
    **{(5, after): (5, before) for before, after in pairwise(LABELS[5])},
    (6, "check"): (5, LABELS[5][-1]),
    (7, "heat"): (6, "check"),
    (8, "npt1"): (7, "heat"),
    (8, "npt2"): (8, "npt1"),
    (8, "npt3"): (8, "npt2"),
}
ERRORS = (OSError, ValueError, RuntimeError, KeyError, ImportError, IndexError)


def already_done(case, stage):
    labels = LABELS[stage]
    for label in reversed(labels):
        if receipt(case, stage, label).exists():
            verify(case, stage, label)
            if stage == 5 and label == ROUNDS[0]:
                from md_workflow.logs import abnormal_stop, read_metrics

                require(not abnormal_stop(read_metrics(case, label)), "min1 异常中止，需排查后再继续")
            return label == labels[-1]
    if stage == 5:
        from md_workflow.compat import check_layout

        check_layout(case.directory(5))
    return False


def main(
    stage, action, description, summarize=None, *, selector=None, prepare_batch=None, report_batch=None
):
    # 标准 NPT 仍走原有三段与完成记录。续跑另行选择、锁定和发布，不改 LABELS。
    if stage == 8:
        if "--extend" in sys.argv[1:]:
            from md_workflow.extension import main as extend

            return extend()
        description += " 可选续跑见 --extend --help。"
    if stage == 9:
        if any(arg.split("=", 1)[0] in {"--extension", "--suggest", "--check-review"}
               for arg in sys.argv[1:]):
            from md_workflow.selection import main as select_endpoint

            return select_endpoint()
        description += " 续跑复核及末态确认见 --suggest --help。"
    parser = argparse.ArgumentParser(description=description, allow_abbrev=False)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--design", action="append", metavar="ID", help="按清单编号指定，可多次使用")
    group.add_argument(
        "--all",
        action="store_true",
        help="转化清单中的去重端点" if stage >= 3 else "所有父代及保留子代中的序列代表",
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--dry-run", action="store_true", help="只预览，按体系和长度各显示一次模板")
    mode.add_argument("--run", action="store_true", help="执行这一步，跳过已核验的端点")
    if stage == 1:
        mode.add_argument(
            "--select-only",
            action="store_true",
            help="配合 --all 核查所有原始 H 链，写筛选表，不生成 CIF 或 PDB",
        )
    if stage == 0:
        group.add_argument("--kept", action="store_true", help="包含所有父代及保留子代，含同序列样本")
        mode.add_argument("--check-only", action="store_true", help="只读校验原始结构及序列")
        origin = parser.add_mutually_exclusive_group()
        origin.add_argument("--rfd4-root", type=Path, help="可选的本地 rfd4-CD3-VHH 根目录")
        origin.add_argument(
            "--fetch", action="store_true", help="仅从上游固定版本恢复缺失的 generated.cif"
        )
    else:
        parser.add_argument("--system", choices=(*SYSTEMS, "both"), default="both")
        parser.add_argument("--verify-all", action="store_true", help="复核记录时对大文件也重算 SHA-256")
        if stage in LABELS or stage == 9:
            mode.add_argument(
                "--status",
                action="store_true",
                help="只读核查本阶段，阶段 9 只读复核末态，不调用外部程序",
            )
    if stage == 2:
        disulfide_review().configure(mode)
    if stage == 3:
        his_review().configure(parser, mode)
    if stage in GPU_STAGES:
        parser.add_argument("--gpus", help="在可用卡中指定子集，例如 0,2,4")
    parser.add_argument("--jobs", type=int, help="本次最大并发，GPU 每卡最多一个端点")
    args = parser.parse_args()
    if stage == 1 and args.select_only and (not args.all or args.system != "both"):
        parser.error("--select-only 用于整个 Framework，请使用 --all 并保留默认的双体系")
    if args.jobs is not None and args.jobs < 1:
        parser.error("--jobs 必须为正整数")
    global STRICT_VERIFY, SS_REVIEW
    SS_REVIEW = None
    STRICT_VERIFY = getattr(args, "verify_all", False)
    try:
        if stage in GPU_STAGES and args.gpus:
            ids(args.gpus)
        selected = cases(args, stage, selector=selector)
        if prepare_batch:
            prepare_batch(args)
        if stage == 1 and args.select_only:
            return 0
        if stage == 2 and args.dry_run:
            print("二硫键先用 --suggest 生成建议，人工填写后 --check-review 验表，再 --run。")
        if stage == 2 and args.status:
            print("仅核对已有 PDB 完成记录。人工决定请另用 --check-review 检查。")
        if stage == 2 and (args.suggest or args.check_review or args.run):
            SS_REVIEW = disulfide_review().preflight(selected, args, stage=stage)
            if not args.run:
                return 0
        # 已有第 2 步文件同样受人工复核约束。只读查看 HIS、状态和计划不触发新计算。
        if (stage == 3 and (args.suggest or args.run)) or (stage == 4 and args.run):
            SS_REVIEW = disulfide_review().preflight(selected, args, stage=stage)
        if stage == 3:
            his_review().preflight(selected, args)
            if args.suggest or args.check_review:
                return 0
    except SelectionError as exc:
        print(f"FAILED {exc}", file=sys.stderr)
        return 1
    except ERRORS as exc:
        parser.error(str(exc))

    def execute(case, device):
        local = copy(args)
        local.device = device
        if stage == 5 and args.dry_run:
            local.verified_rounds = existing_segments[case.name, case.system]
        try:
            result = action(case, local)
            return {} if result is None else result
        except ERRORS as error:
            print(f"FAILED {case.name} {case.system}: {error}", file=sys.stderr)
            return {"status": "FAIL", "error": str(error)}

    failures, reviews, skipped, pending = 0, 0, 0, []
    outcomes = {}
    existing_segments = {}
    previews = set()
    for case in selected:
        path = case.local if stage == 0 else case.directory(stage)
        label = f"[{stage}] {case.name} {case.system} -> {path.relative_to(ROOT)}"
        if stage in LABELS and (not args.dry_run or stage == 5):
            if stage in (5, 7, 8):
                existing_segments[case.name, case.system] = tuple(
                    name for name in LABELS[stage] if receipt(case, stage, name).is_file()
                )
            try:
                if already_done(case, stage):
                    quality = ""
                    if stage == 5 and args.status:
                        from md_workflow.reports import minimum_status

                        quality = minimum_status(case)
                    if stage == 6:
                        from md_workflow.review import disposition

                        quality = disposition(case)
                        reviews += int(quality == "REVIEW")
                        failures += int(quality == "FAIL")
                    print(f"{label}  SKIP verified {LABELS[stage][-1]} {quality}".rstrip())
                    outcomes[case.name, case.system] = {"status": "SKIP", "quality": quality}
                    skipped += 1
                    continue
                if args.status:
                    partial = [k for k in LABELS[stage] if receipt(case, stage, k).is_file()]
                    if stage == 5:
                        todo = [k for k in ROUNDS if k not in partial]
                        print(
                            f"{label}  PENDING {','.join(todo)} (verified {','.join(partial) or '-'})"
                        )
                    else:
                        print(
                            f"{label}  PENDING"
                            + (f" (verified {','.join(partial)})" if partial else "")
                        )
                    continue
                if stage >= 5:
                    for part in LABELS[stage]:
                        if receipt(case, stage, part).is_file():
                            continue
                        files = [f"{part}.{ext}" for ext in ("in", "out", "mdinfo", "rst7", "nc")]
                        if stage == 5:
                            files.extend([f"{part}.engine.log", f"{part}.metrics.json"])
                        for filename in files:
                            output = path / filename
                            require(not os.path.lexists(output), f"Untracked output exists: {output}")
                if stage >= 5 and not args.dry_run:
                    previous, name = PREVIOUS[stage, LABELS[stage][0]]
                    required = receipt(case, previous, name)
                    require(required.is_file(), f"缺少第 {previous} 步的完成记录 {required}")
                    verify(case, previous, name)
                    if stage == 7:
                        from md_workflow.review import require_ready

                        require_ready(case)
            except ERRORS as error:
                print(f"{label}  FAILED {error}", file=sys.stderr)
                outcomes[case.name, case.system] = {"status": "FAIL", "error": str(error), "blocked": True}
                failures += 1
                continue
        print(label, flush=True)
        key = (case.system, case.length, existing_segments.get((case.name, case.system), ()))
        if args.dry_run and stage in (5, 6, 7, 8) and key in previews:
            continue
        previews.add(key)
        pending.append(case)
    results = []
    if pending:
        try:
            if args.run and stage in (5, 6, 7, 8):
                SS_REVIEW = disulfide_review().preflight(pending, args, stage=stage)
            if args.run and stage in (7, 8):
                from md_workflow.trajectory import reader

                reader()
            args.executable = engine(stage, preview=args.dry_run)
            if args.dry_run:
                results = dispatch(pending, [None], execute)
            else:
                with workers(stage, args, len(pending)) as slots:
                    results = dispatch(pending, slots, execute)
        except ERRORS as exc:
            print(f"FAILED {exc}", file=sys.stderr)
            if not report_batch or not args.run:
                return 1
            results = [{"status": "FAIL", "error": str(exc), "blocked": True} for _ in pending]
    if report_batch and args.run:
        # 一次汇总本次选择的完整批次，包含跳过和失败的端点。预览及只读检查不写表。
        outcomes.update(((c.name, c.system), r) for c, r in zip(pending, results, strict=True))
        for key, labels in existing_segments.items():
            outcomes[key] = dict(outcomes[key], existing_segments=labels)
        try:
            report_batch(selected, outcomes, args)
        except ERRORS as exc:
            print(f"汇总失败 {exc}", file=sys.stderr)
            return 1
    failures += sum(row.get("status") == "FAIL" for row in results)
    reviews += sum(row.get("status") == "REVIEW" for row in results)
    if summarize and args.run and args.all and all("design_id" in r for r in results):
        summarize(results, args.system)
    if stage == 6 and not args.dry_run:
        print(
            f"{len(selected)} selected, {failures} failed, {reviews} need review, "
            f"{skipped} verified and skipped"
        )
    else:
        print(
            f"{len(selected)} selected, {failures + reviews} unsuccessful, {skipped} verified and skipped"
        )
    return 1 if failures or reviews else 0


@lru_cache(maxsize=16)
def stage_code(stage):
    """每个阶段只查一次脚本目录，记录能改变结构、拓扑或模拟参数的脚本。"""
    local = tuple(sorted((ROOT / STAGES[stage]).glob("*.py")))
    shared = [ROOT / "residues.py"]
    if stage == 1:
        shared.append(ROOT / "rfd4.py")
    if stage >= 4:
        shared.extend([ROOT / "amber_io.py", ROOT / STAGES[3] / "review_his.py"])
    if stage >= 5:
        shared.append(ROOT / "md_protocol.py")
    return (*local, *shared)


def shared_build_inputs():
    """新记录使用仓库相对路径。各体系的建模参数快照仍保存在原端点目录。"""
    from leap_build.config import SIMULATION_REL

    repo = ROOT.parent
    sources = [repo / SIMULATION_REL, *sorted((repo / "leap_build").glob("*.py"))]
    return {p.relative_to(repo).as_posix(): digest(p) for p in sources}


# 只接受已核实的旧版 → 当前版组合。兼容旧参数读取、汇总与说明文字更新。
# 任何其他文件或散列改变仍须复核，不能因为目录调整忽略建模参数或脚本内容。
BUILD_COMPAT = {
    "leap_build/config.py": (
        {
            "d41049bc57931f4b368bbd345830acc06601b1b4b3db9a0e7cc51b2d7f0d1ed2",
            "9c40f6b3f2cc31495efc2cf4a896830d693f2cf5f45e9f6c5c48f38a686e2166",
            "c8cd39a2a8e6239895197fbe20a3eb033429733b449094304d99c2a5eef35aa3",
        },
        "1d7fcd4d5d91b8e157cc69c976ec72b5ed1ba03f497a59a4ce2402d15e696a7b",
    ),
    "leap_build/report.py": (
        {"0765b715f8a8de6b368b0605b89894441e93f98ae7cc995b12f43de23388d243"},
        "7d1db34a69ad73c1155c2788f197ec3e5afe5628e98f1bae195ea67312569d7c",
    ),
    "leap_build/__init__.py": (
        {"05f14086b2b2271e3dad5bf7c97ccc1002a043356da81f99d9e85b4096ba645e"},
        "6d2cdba36378097b2c80817396e23ed899475c1aad118bd840ecceea2b293426",
    ),
    "leap_build/leap.py": (
        {"891aa4263a24ad03bd640e9d15a512dc57792fd875856ab86203c411c07db55f"},
        "3051fba340d29077e6c47d73c842fc54651828269d5f03e4af0c49ab89fe3530",
    ),
    "4_build/run_leap_build.py": (
        {"014eab6a497a262078d03766e614ba172629832adbf6be53eae54d42508a854b"},
        "cac17bf01cd408854fd0590bdcf86b0d50fa4b245c79ad5e5b1732e976db5691",
    ),
}


def compatible_build_code(name, recorded, current):
    versions = BUILD_COMPAT.get(name)
    return versions is not None and current == versions[1] and recorded in versions[0]


def build_matches(info, directory):
    from leap_build.config import SIMULATION_REL, load_config, matches_snapshot

    saved = dict(info.get("project_inputs", {}))
    current = shared_build_inputs()
    snapshot = Path(SIMULATION_REL).name
    # 只在内存中转换旧键。两个键同时出现时拒绝歧义，不从仓库根目录读取旧配置。
    if snapshot in saved and SIMULATION_REL not in saved:
        saved[SIMULATION_REL] = saved.pop(snapshot)
    if saved.keys() != current.keys() or saved[SIMULATION_REL] != info["outputs"].get(snapshot):
        return False
    for name in current.keys() - {SIMULATION_REL}:
        if saved[name] != current[name] and not compatible_build_code(name, saved[name], current[name]):
            return False
    return matches_snapshot(
        directory / snapshot, saved[SIMULATION_REL], load_config(ROOT.parent / SIMULATION_REL)
    )


def protocol_inputs(stage, label):
    """软件按实际阶段记录，参数按轮次记录。下游阈值变化不触发上游重算。"""
    from leap_build.config import SIMULATION_REL
    from md_workflow.config import parameters

    repo = ROOT.parent
    modules = {
        5: ("engine", "logs"),
        6: ("diagnostics", "geometry", "bonds", "review", "logs", "engine"),
        7: ("engine", "logs", "trajectory"),
        8: ("engine", "logs", "trajectory"),
    }
    files = [repo / "md_workflow" / (name + ".py") for name in ("__init__", "config", *modules[stage])]
    return {
        "parameters": parameters(stage, label, repo / SIMULATION_REL),
        "code": {p.relative_to(repo).as_posix(): digest(p) for p in files},
    }


def input_template(path):
    """只剥离模板头的中文阅读说明，保证实际交给 Amber 的内容是纯 ASCII。"""
    text = path.read_text(encoding="utf-8")
    if text.startswith("# 说明 "):
        text = text.partition("\n")[2]
    require(text.isascii(), f"请使用 ASCII 编写 Amber 模板正文 {path}")
    return text


def receipt(case, stage, label):
    return case.directory(stage) / f"{label}.complete.json"


def verify(case, stage, label, *, expected_inputs=None, required_outputs=()):
    """Validate the exact files belonging to this design before continuing."""
    path = receipt(case, stage, label)
    if stage == 5 and label == ROUNDS[0]:
        from md_workflow.compat import check_layout

        check_layout(path.parent)
    info = json.loads(path.read_text(encoding="utf-8"))
    require(
        info["identity"] == case.identity and info["stage"] == stage and info["label"] == label,
        f"Wrong endpoint or stage: {path}",
    )
    if stage == 4:
        require(
            build_matches(info, path.parent),
            f"第 4 步共享参数或代码已改变，请先归档旧建模结果和下游产物：{path}",
        )
    recorded = info["inputs"]
    if stage in (5, 6, 7, 8):
        current = protocol_inputs(stage, label)
        require(
            info.get("project_inputs") == current,
            f"第 {stage} 步 {label} 参数或共享程序不匹配，请先归档受影响的输出和后续阶段 {path}",
        )
        previous = verify(case, *PREVIOUS[stage, label])
        require(previous.relative_to(ROOT).as_posix() in info["inputs"], f"缺少前序记录 {previous}")
        if stage == 5:
            expected = {f"{label}.{ext}" for ext in ("in", "out", "rst7", "engine.log")}
            expected.add(f"{label}.metrics.json")
            require(expected <= info["outputs"].keys(), f"最小化完成记录缺少必要产物 {path}")
        elif stage == 6:
            from md_workflow.diagnostics import check_outputs

            require(
                set(check_outputs(case)) <= info["outputs"].keys(),
                f"第 6 步完成记录缺少复核产物 {path}",
            )
        if stage in (5, 6, 7):
            # 即使收据编号正确，也要核对实际使用的坐标，禁止跨轮跳接或沿用旧复核。
            source_stage, source_label = PREVIOUS[stage, label]
            if stage == 7:
                source_stage, source_label = 5, LABELS[5][-1]
            restart = "system.inpcrd" if source_stage == 4 else f"{source_label}.rst7"
            source = case.directory(source_stage) / restart
            require(source.relative_to(ROOT).as_posix() in recorded, f"缺少前序坐标 {source}")
        if stage in (5, 6):
            initial = case.directory(4) / "system.inpcrd"
            require(initial.relative_to(ROOT).as_posix() in recorded, f"缺少建模初态 {initial}")
        if stage == 6:
            first = case.directory(5) / f"{ROUNDS[0]}.rst7"
            require(first.relative_to(ROOT).as_posix() in recorded, f"缺少第一轮坐标 {first}")
        if stage == 8 and current["parameters"]["restraint_wt"]:
            reference = case.directory(5) / f"{ROUNDS[-1]}.rst7"
            require(reference.relative_to(ROOT).as_posix() in recorded, f"缺少约束参考 {reference}")
        if stage == 7:
            from md_workflow.review import require_ready

            require_ready(case)
    if expected_inputs is not None:
        require(
            recorded == expected_inputs and set(required_outputs).issubset(info["outputs"]),
            f"Existing {label} inputs or required files differ: {path}",
        )
    for base, group, files in ((path.parent, "outputs", info["outputs"]), (ROOT, "inputs", recorded)):
        require(files, f"Empty {group}: {path}")
        for name, expected in files.items():
            target = base / relative(name)
            # 大文件的大小和修改时间都未变时可快检。跨机器复制或显式深检仍核对完整内容。
            cached = info.get("large_files", {}).get(group, {}).get(name)
            if cached and not STRICT_VERIFY and list(stamp(target)[:2]) == cached:
                continue
            actual = digest(target)
            if stage == 4 and group == "inputs" and compatible_build_code(name, expected, actual):
                continue
            require(actual == expected, f"Changed {group}: {target}")
    if stage in (3, 4):
        his_review().approved_states(case)
    return path


@contextmanager
def publish(case, stage, label, inputs, outputs, *, settings=None):
    """Preserve failed scratch directories for diagnosis. Publish the receipt last."""
    path = receipt(case, stage, label)
    dest = path.parent
    dest.mkdir(parents=True, exist_ok=True)
    lock = os.open(dest, os.O_RDONLY | os.O_DIRECTORY)
    try:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"另一个进程正在写入 {dest}") from exc
        inputs = [*inputs, *stage_code(stage)]
        project_inputs = shared_build_inputs() if stage == 4 else None
        if stage in (5, 6, 7, 8):
            project_inputs = protocol_inputs(stage, label)
            require(settings == project_inputs["parameters"], f"批次启动后 {label} 参数有变化")
            require(receipt(case, *PREVIOUS[stage, label]) in inputs, f"{label} 缺少交接记录")
        fingerprints = {p.relative_to(ROOT).as_posix(): digest(p) for p in inputs}
        if path.exists():
            verify(case, stage, label, expected_inputs=fingerprints, required_outputs=outputs)
            print(f"  SKIP verified {label}")
            yield None
            return
        for name in outputs:
            require(not os.path.lexists(dest / name), f"Untracked output exists: {dest / name}")
        work = Path(tempfile.mkdtemp(prefix=f".{label}-", dir=dest))
        try:
            yield work
            for name in outputs:
                require((work / name).stat().st_size > 0, f"Empty output: {name}")
            if SS_REVIEW is not None and stage >= 2:
                SS_REVIEW.check_unchanged()
            if stage in (7, 8):
                from md_workflow.review import require_ready

                require_ready(case)
            require(
                fingerprints == {p.relative_to(ROOT).as_posix(): digest(p) for p in inputs},
                f"Input changed during {label}",
            )
            files = {
                p.relative_to(work).as_posix(): digest(p)
                for p in work.rglob("*")
                if p.is_file() and not p.is_symlink()
            }
            meta = dict(
                identity=case.identity, stage=stage, label=label, inputs=fingerprints, outputs=files
            )
            if stage == 4:
                from leap_build.config import SIMULATION_REL

                require(project_inputs == shared_build_inputs(), "建模期间共享配置或代码被修改")
                require(
                    files.get(Path(SIMULATION_REL).name) == project_inputs[SIMULATION_REL],
                    "建模配置快照不一致",
                )
                meta["project_inputs"] = project_inputs
            if stage in (5, 6, 7, 8):
                require(
                    project_inputs == protocol_inputs(stage, label), f"{label} 运行期间参数或程序已变化"
                )
                meta["project_inputs"] = project_inputs
            if stage >= 4:
                meta["large_files"] = {}
                for group, base in (("outputs", work), ("inputs", ROOT)):
                    meta["large_files"][group] = {
                        name: list(info[:2])
                        for name in meta[group]
                        if (info := stamp(base / name))[0] >= 1024 * 1024
                    }
            done = work / path.name
            done.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            items = [p for p in work.iterdir() if p != done]
            for child in items + [done]:
                require(
                    not os.path.lexists(dest / child.name), f"Refusing overwrite: {dest / child.name}"
                )
            for child in items + [done]:
                child.rename(dest / child.name)
            work.rmdir()
        except BaseException:
            print(f"  Incomplete, inspect {work}", file=sys.stderr)
            raise
    finally:
        os.close(lock)
