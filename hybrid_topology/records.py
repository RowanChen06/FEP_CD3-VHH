"""阶段 10 的依赖和断点保护。复核两端完整重启链与末态报告后才允许构建。
所有文件定位均相对于当前仓库。只在专属转换目录写入，最后发布完成记录。
"""

import csv
import fcntl
import json
import os
import tempfile
from contextlib import contextmanager
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace

from fep_common import ROOT, digest, disulfide_review, read_csv, require

from md_workflow import endpoints as endpoints
from md_workflow import selection

from . import ion_review, sidechain_review, solvent_ion_review, water_review
from .config import load, runtime
from .ion_review import fingerprint
from .plan import HERE, MANIFEST, edges

VERSION = 5
MANIFEST_NAME = "build_manifest.json"
REQUIRED = {
    "hybrid.prmtop",
    "hybrid.rst7",
    "atom_mapping.csv",
    "masks.json",
    "mutations.csv",
    "coions.json",
    "sidechain_selection.json",
    "solvent_ion_relocation.json",
    "water_relocation.json",
    "validation/water_before.csv",
    "validation/water_after.csv",
    "validation/endpoint_validation.csv",
    "validation/cross_endpoint_14.json",
    "validation/geometry_review.csv",
    "validation/lambda0.in",
    "validation/lambda1.in",
}
RESERVED = {p.split("/")[0] for p in REQUIRED} | {MANIFEST_NAME}


def check_destination(dest):
    for name in sorted(RESERVED):
        require(not os.path.lexists(dest / name), f"已有未登记产物，拒绝覆盖 {dest / name}")


def endpoint_paths(case):
    build = case.directory(4)
    target = selection.selected(case)
    return (
        build / "build.complete.json",
        build / "system.prmtop",
        build / "residue_map.csv",
        build / "build_metrics.json",
        target.record,
        target.file("rst7"),
        target.report,
    )


def verify_disulfides(cases, deep=False):
    """整批只做一次第 2 步复核，复用前和发布前还需确认表格没有改变。"""
    return disulfide_review().preflight(cases, SimpleNamespace(verify_all=deep), stage=10)


def verify_endpoint(case, disulfides=None):
    """第 9 步表需与当前重启、参数及拓扑相符。只读复核不改写原表。"""
    choice = selection.confirmation(case)
    if disulfides is None:
        disulfides = verify_disulfides([case])
    disulfides.check_unchanged()
    selection.verify_report(case, choice.target)
    return choice


def trajectory_digest(case):
    """绑定指定端点正式选择的全水轨迹与同一段完成记录，去水副本不能代替原件。"""
    target = selection.selected(case)
    path = target.file("nc")
    receipt = json.loads(target.record.read_text(encoding="utf-8"))
    value = digest(path)
    require(receipt["outputs"].get(path.name) == value, f"第 8 步轨迹与完成记录不符 {path}")
    return value


def fingerprints(plan):
    repo = ROOT.parent
    scripts = sorted((repo / "hybrid_topology").glob("*.py"))
    paths = [
        HERE / "build_hybrid.py",
        *scripts,
        ROOT / "amber_io.py",
        ROOT / "residues.py",
        ROOT / "fep_common.py",
        repo / "md_workflow/endpoints.py",
        repo / "md_workflow/handoff.py",
        repo / "md_workflow/segments.py",
        repo / "md_workflow/selection.py",
        *endpoint_paths(plan.a),
        *endpoint_paths(plan.b),
    ]
    paths.extend([repo / "md_workflow/config.py", repo / "md_workflow/trajectory.py"])
    result = {p.relative_to(repo).as_posix(): digest(p) for p in paths}
    path = selection.selected(plan.b).file("nc")
    result[path.relative_to(repo).as_posix()] = trajectory_digest(plan.b)
    if plan.delta:
        path = selection.selected(plan.a).file("nc")
        result[path.relative_to(repo).as_posix()] = trajectory_digest(plan.a)
    return result


def identity(plan, cfg):
    return dict(
        version=VERSION,
        batch=plan.batch,
        edge=asdict(plan.edge),
        task=plan.identity,
        settings=cfg,
        required_reviews=list(plan.flags),
        inputs=fingerprints(plan),
    )


def approve_sidechain(plan, expected, sides):
    require(sides is not None, "请先 --suggest-sidechains 并确认侧链")
    expected["sidechain_review"] = sides.approved(plan, sides.source(plan, expected))


def approve_solvent(plan, expected, sides, salts):
    """普通离子复核是水表和补偿离子表的共同前置条件，包括 ΔQ=0 和 CLEAR。"""
    approve_sidechain(plan, expected, sides)
    require(salts is not None, "缺少普通离子确认表")
    salt = salts.approved(plan, solvent_ion_review.source_id(expected))
    expected["solvent_ion_review"] = salt
    if not plan.delta and salt["decisions"]:
        expected["solvent_trajectory_sha256"] = trajectory_digest(plan.a)


def approvals(plan, expected, book, waters, sides, salts):
    """第 10、11 步只认当前支路的同一套人工决定。中性冲突也要核对全水轨迹。"""
    approve_solvent(plan, expected, sides, salts)
    water = waters.approved(plan, water_review.source_id(expected))
    expected["water_review"] = water
    if plan.delta:
        require(book is not None, "缺少离子确认表，请先 --suggest")
        expected["ion_review"] = book.approved(plan, ion_review.source_id(expected))
        reserved = {d["atom"] for d in expected["solvent_ion_review"]["decisions"]}
        require(
            not reserved.intersection(r["atom"] for r in expected["ion_review"]),
            "普通离子不能兼作补偿离子",
        )
    elif water["decisions"] and "solvent_trajectory_sha256" not in expected:
        # 常规中性转换无冲突时不需要原始轨迹。必须做水位判断时单独绑定，
        # 保持现有建议的 source_id 不受其他转换或手工列影响。
        expected["water_trajectory_sha256"] = trajectory_digest(plan.a)


def verify_quality(dest, expected, result):
    """复核码必须与计划、几何明细和两份物理端点验收结果一致。"""
    report = dest / "validation"
    issues = {"0": set(), "1": set()}
    for row in read_csv(report / "geometry_review.csv"):
        require(
            row["lambda"] in issues and row["issue"] in {"GRAFT_BOND", "SOFTCORE_CONTACT"},
            "几何复核表含未知端点或异常类型",
        )
        issues[row["lambda"]].add(row["issue"])
    checks = read_csv(report / "endpoint_validation.csv")
    require(
        len(checks) == 2 and {r["lambda"] for r in checks} == issues.keys(), "端点验收记录不完整"
    )
    for row in checks:
        status = "REVIEW" if issues[row["lambda"]] else "PASS"
        require(
            row["topology_status"] == "PASS"
            and row["geometry_status"] == status
            and row["numerical_status"] == result["numerical_status"],
            f"λ={row['lambda']} 的端点验收与几何明细或数值状态不一致",
        )
    codes = set(expected["required_reviews"]).union(*issues.values())
    if expected["sidechain_review"]["selection"]["status"] == "REVIEW":
        codes.add("PROTEIN_CONTACT")
    if any(
        d["action"] == "KEEP" for d in expected.get("solvent_ion_review", {}).get("decisions", ())
    ):
        codes.add("SOLVENT_ION_CONTACT")
    require(
        "|".join(sorted(codes)) == result["review_codes"]
        and result["quality"] == ("REVIEW" if codes else "PASS"),
        f"混合拓扑验收状态与复核项不一致 {dest}",
    )


def verify_sidechain(dest, expected):
    selection = json.loads((dest / "sidechain_selection.json").read_text(encoding="utf-8"))
    require(
        selection == expected["sidechain_review"]
        and selection["selection"]["status"] in ("PASS", "REVIEW")
        and selection["source_id"] == sidechain_review.source_id(expected, selection["source_id"]),
        "侧链确认、构象来源或蛋白冲突复核不一致",
    )


def verify_solvent(dest, expected, result):
    """回读普通离子审计，核对原子编号、两端共享、目标位置及与全部炼金掩码的隔离。"""
    approval = expected["solvent_ion_review"]
    audit = json.loads((dest / "solvent_ion_relocation.json").read_text(encoding="utf-8"))
    items = {d["atom"]: d for d in approval["decisions"]}
    moves = [n for n, d in items.items() if d["action"] == "MOVE"]
    require(
        approval["source_id"] == solvent_ion_review.source_id(expected)
        and audit["review_id"] == fingerprint(approval)
        and audit["kept"] == [n for n, d in items.items() if d["action"] == "KEEP"]
        and moves == [m["atom"] for m in audit["moves"]]
        and len(moves) == result["moved_solvent_ions"]
        and not set(items).intersection(d["atom"] for d in expected.get("ion_review", [])),
        "普通离子确认、移位记录或补偿离子选择不一致",
    )
    if not items:
        return
    masks = json.loads((dest / "masks.json").read_text(encoding="utf-8"))["atom_indices_1_based"]
    excluded = {i for name in ("timask1", "timask2", "scmask1", "scmask2") for i in masks[name]}
    mapping = {}
    with (dest / "atom_mapping.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            n = int(r["source_a_atom"] or 0)
            relocated = r["coordinate_source"] == "A_solvent_ion_relocated"
            require(relocated == (n in moves), "普通离子坐标来源标记错误")
            if n not in items:
                continue
            h = int(r["hybrid_atom"])
            require(
                n not in mapping
                and r["role"] == "shared"
                and int(r["lambda0_atom"]) == n
                and int(r["lambda1_atom"]) > 0
                and h not in excluded
                and r["hybrid_resname"].upper() == items[n]["species"].upper(),
                "普通离子必须两端共享且不参与炼金变化",
            )
            mapping[n] = h
    require(mapping.keys() == items.keys(), "已复核普通离子映射不完整")
    for move in audit["moves"]:
        d = items[move["atom"]]
        require(
            move["hybrid_atom"] == mapping[d["atom"]]
            and move["site"] == d["site"]
            and move["species"] == d["species"]
            and move["new"] == d["destination"]["xyz_A"],
            "普通离子目标或编号与确认不符",
        )


def verify_ions(dest, expected, result):
    """把批准的原拓扑编号与成品里的 A 端映射、软核掩码和离子记录逐项对齐。"""
    delta = expected["task"]["delta_charge_e"]
    approved = expected.get("ion_review", [])
    require(result["coion_count"] == len(approved) == abs(delta), "电荷补偿离子数量不一致")
    data = json.loads((dest / "coions.json").read_text(encoding="utf-8"))
    selected = data["selected"]
    require(
        data["delta_charge_e"] == delta
        and data["mode"] == expected["settings"]["mode"]
        and len(selected) == len(approved),
        "补偿离子记录与转换不符",
    )
    if not delta:
        return
    masks = json.loads((dest / "masks.json").read_text(encoding="utf-8"))["atom_indices_1_based"]
    # 映射可能包含数十万个水原子，逐行读取，避免为复核再装载整张表。
    with (dest / "atom_mapping.csv").open(encoding="utf-8-sig", newline="") as handle:
        mapped = {
            int(r["source_a_atom"]): int(r["hybrid_atom"])
            for r in csv.DictReader(handle)
            if r["role"] == "a_coion"
        }
    require(len(mapped) == len(approved), "补偿离子映射数量不符")
    for row, choice in zip(selected, approved, strict=True):
        hybrid = mapped.get(choice["atom"])
        require(
            all(row.get(k) == v for k, v in choice.items())
            and row["hybrid_atom"] == hybrid
            and hybrid in masks["scmask1"]
            and hybrid in masks["timask1"]
            and row["charge_e"] == (1 if delta > 0 else -1),
            "补偿离子与已确认编号、映射或掩码不符",
        )


def verify_water(dest, expected, result):
    """核验水数、两端编号、完整移水记录、人工决定和实际残余接触。只流式读取大映射表。"""
    choice = expected.get("water_review")
    require(choice, "缺少水分子确认")
    info = json.loads((dest / "water_relocation.json").read_text(encoding="utf-8"))
    n = choice["count"]
    moves = [d for d in choice["decisions"] if d["action"] == "MOVE"]
    kept = [d["oxygen"] for d in choice["decisions"] if d["action"] == "KEEP"]
    require(
        info["review_id"] == fingerprint(choice)
        and n > 0
        and n
        == info["count"]
        == info["lambda0_count"]
        == info["lambda1_count"]
        == result["water_count"]
        and info["kept"] == kept
        and result["kept_waters"] == len(kept)
        and len(moves) == result["moved_waters"] == len(info["moves"])
        and all(
            int(r["water_count"]) == n
            for r in read_csv(dest / "validation/endpoint_validation.csv")
        ),
        "水数、端点验收或移水决定不一致",
    )
    before = read_csv(dest / "validation/water_before.csv")
    after = read_csv(dest / "validation/water_after.csv")
    require(
        {int(r["oxygen"]) for r in before} == {d["oxygen"] for d in choice["decisions"]}
        and after == [r for r in before if int(r["oxygen"]) in kept]
        and all(r["severity"] == "REVIEW" for r in after),
        "移水前后接触与已确认决定不一致",
    )
    mapped = {}
    for d, move in zip(moves, info["moves"], strict=True):
        o = d["oxygen"]
        require(
            move["oxygen"] == o
            and move["source_atoms"] == [o, o + 1, o + 2]
            and move["site"] == d["site"]
            and move["new"] == d["destination"],
            "移水原子编号或目标位置不符",
        )
        mapped.update(zip(move["source_atoms"], move["hybrid_atoms"], strict=True))
    masks = json.loads((dest / "masks.json").read_text(encoding="utf-8"))["atom_indices_1_based"]
    excluded = set(masks["timask1"] + masks["timask2"])
    count = 0
    last_a = last_b = 0
    with (dest / "atom_mapping.csv").open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            relocated = row["coordinate_source"] == "A_water_relocated"
            if row["hybrid_resname"] != "WAT":
                require(not relocated, "不能移动非水原子")
                continue
            src = int(row["source_a_atom"])
            atom, other = int(row["hybrid_atom"]), int(row["lambda1_atom"])
            require(
                row["role"] == "shared"
                and atom not in excluded
                and int(row["lambda0_atom"]) == src > last_a
                and other > last_b
                and (src in mapped) == relocated,
                "水原子不共享、顺序错误或进入炼金掩码",
            )
            if relocated:
                require(mapped.pop(src) == atom, "移水的混合拓扑编号不符")
            count += 1
            last_a, last_b = src, other
    require(not mapped and count == 3 * n, "水原子数量与映射不一致")


def verify_result(dest, expected):
    require(not (dest / MANIFEST_NAME).is_symlink(), "混合拓扑完成记录不能是符号链接")
    manifest = json.loads((dest / MANIFEST_NAME).read_text(encoding="utf-8"))
    require(
        all(manifest.get(k) == v for k, v in expected.items()),
        f"已保存的转换定义、输入、参数或脚本不一致 {dest}",
    )
    outputs = manifest["outputs"]
    require(REQUIRED <= outputs.keys(), "混合拓扑完成记录缺少必需文件")
    for name, sha in outputs.items():
        path = dest / name
        require(
            path.resolve().is_relative_to(dest.resolve())
            and not path.is_symlink()
            and path.is_file()
            and digest(path) == sha,
            f"混合拓扑产物发生变化 {path}",
        )
    result = manifest["result"]
    verify_quality(dest, expected, result)
    verify_ions(dest, expected, result)
    verify_solvent(dest, expected, result)
    verify_water(dest, expected, result)
    verify_sidechain(dest, expected)
    require(
        result["numerical_status"]
        == ("NOT_RUN" if expected["settings"]["single_point"] == "off" else "PASS"),
        "数值校验状态与参数不一致",
    )
    return result


@contextmanager
def publication(plan, expected, *, reviews=()):
    dest = plan.directory
    dest.mkdir(parents=True, exist_ok=True)
    fd = os.open(dest, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (dest / MANIFEST_NAME).is_file():
            yield None, verify_result(dest, expected)
            return
        check_destination(dest)
        versions = runtime(expected["settings"]["single_point"])
        work = Path(tempfile.mkdtemp(dir=dest, prefix=".hybrid-"))
        result = {}
        try:
            yield work, result
            require(result.get("quality") in {"PASS", "REVIEW"}, "验收未完成")
            verify_quality(work, expected, result)
            verify_ions(work, expected, result)
            verify_solvent(work, expected, result)
            verify_water(work, expected, result)
            verify_sidechain(work, expected)
            require(
                load() == expected["settings"]
                and plan.edge in edges(read_csv(MANIFEST), [plan.edge.comparison])
                and fingerprints(plan) == expected["inputs"],
                "构建期间输入、参数、代码或转换清单发生变化",
            )
            for name in ("water_trajectory_sha256", "solvent_trajectory_sha256"):
                if name in expected:
                    require(
                        trajectory_digest(plan.a) == expected[name], "构建期间 A 端轨迹发生变化"
                    )
            files = {
                p.relative_to(work).as_posix(): digest(p)
                for p in work.rglob("*")
                if p.is_file() and not p.is_symlink() and p.stat().st_size > 0
            }
            require(REQUIRED <= files.keys(), f"缺少产物 {sorted(REQUIRED - files.keys())}")
            data = dict(expected, outputs=files, result=result, environment=versions)
            done = work / MANIFEST_NAME
            done.write_text(
                json.dumps(data, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2)
                + "\n",
                encoding="utf-8",
            )
            items = [p for p in work.iterdir() if p != done] + [done]
            for path in items:
                require(not os.path.lexists(dest / path.name), f"拒绝覆盖 {dest / path.name}")
            # 在耗时的拓扑回读、映射核验和文件摘要之后，最后再检查人工决定。
            for book in reviews:
                if book is not None:
                    book.check_unchanged()
            for path in items:
                path.rename(dest / path.name)
            work.rmdir()
        except BaseException:
            print(f"  构建未完成，排错目录 {work}", flush=True)
            raise
    finally:
        os.close(fd)
