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

from md_workflow import endpoints

from .config import load, runtime
from .plan import HERE, MANIFEST, edges

VERSION = 2
MANIFEST_NAME = "build_manifest.json"
REQUIRED = {
    "hybrid.prmtop",
    "hybrid.rst7",
    "atom_mapping.csv",
    "masks.json",
    "mutations.csv",
    "coions.json",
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
    npt = case.directory(8)
    return (
        build / "build.complete.json",
        build / "system.prmtop",
        build / "residue_map.csv",
        build / "build_metrics.json",
        npt / "npt3.complete.json",
        npt / "npt3.rst7",
        case.directory(9) / "endpoint_check.csv",
    )


def verify_disulfides(cases, deep=False):
    """整批只做一次第 2 步复核，复用前和发布前还需确认表格没有改变。"""
    return disulfide_review().preflight(cases, SimpleNamespace(verify_all=deep), stage=10)


def verify_endpoint(case, disulfides=None):
    """第 9 步表需与当前重启、参数及拓扑相符。只读复核不改写原表。"""
    report = endpoint_paths(case)[-1]
    require(report.is_file(), f"缺少第 9 步末态报告 {report.relative_to(ROOT)}")
    rows = read_csv(report)
    require(
        len(rows) == 1 and rows[0]["status"] == "PASS", f"第 9 步尚未通过 {report.relative_to(ROOT)}"
    )
    if disulfides is None:
        disulfides = verify_disulfides([case])
    disulfides.check_unchanged()
    args = SimpleNamespace(status=True, dry_run=False)
    endpoints.prepare(args)
    current = endpoints.check(case, args)
    require(current["status"] == "PASS", f"当前端点检查未通过 {case.name} {current['notes']}")
    for field in endpoints.FIELDS:
        require(
            str(current.get(field, "")) == rows[0][field],
            f"第 9 步 {case.name} {case.system} 的 {field} 已失效，请核对末态报告",
        )


def trajectory_digest(case):
    """补偿离子需要逐帧证据，显式核对 A 端轨迹和第 8 步原始完成记录。"""
    npt = case.directory(8)
    path = npt / "npt3.nc"
    receipt = json.loads((npt / "npt3.complete.json").read_text(encoding="utf-8"))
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
        *endpoint_paths(plan.a),
        *endpoint_paths(plan.b),
    ]
    if plan.delta:
        paths.extend([repo / "md_workflow/config.py", repo / "md_workflow/trajectory.py"])
    result = {p.relative_to(repo).as_posix(): digest(p) for p in paths}
    if plan.delta:
        path = plan.a.directory(8) / "npt3.nc"
        result[path.relative_to(repo).as_posix()] = trajectory_digest(plan.a)
    return result


def identity(plan, cfg):
    return dict(
        version=VERSION,
        edge=asdict(plan.edge),
        task=plan.identity,
        settings=cfg,
        required_reviews=list(plan.flags),
        inputs=fingerprints(plan),
    )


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
    require(len(checks) == 2 and {r["lambda"] for r in checks} == issues.keys(), "端点验收记录不完整")
    for row in checks:
        status = "REVIEW" if issues[row["lambda"]] else "PASS"
        require(
            row["topology_status"] == "PASS"
            and row["geometry_status"] == status
            and row["numerical_status"] == result["numerical_status"],
            f"λ={row['lambda']} 的端点验收与几何明细或数值状态不一致",
        )
    codes = set(expected["required_reviews"]).union(*issues.values())
    require(
        "|".join(sorted(codes)) == result["review_codes"]
        and result["quality"] == ("REVIEW" if codes else "PASS"),
        f"混合拓扑验收状态与复核项不一致 {dest}",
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
            require(
                load() == expected["settings"]
                and plan.edge in edges(read_csv(MANIFEST), [plan.edge.comparison])
                and fingerprints(plan) == expected["inputs"],
                "构建期间输入、参数、代码或转换清单发生变化",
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
                json.dumps(data, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2) + "\n",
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
