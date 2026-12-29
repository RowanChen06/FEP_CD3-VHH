"""管理第 6 步复核和升温前的确认。仅含异常的端点需要单独批准。
手工决定绑定当前端点的完整检查记录。重做检查后，保留旧决定供查阅，不自动沿用。
"""

import csv
import fcntl
import json
import os
import tempfile
from pathlib import Path

from fep_common import MIN_CHECK_DIR, ROOT, digest, receipt, require, write_csv

from leap_build.report import _write_reports, report_suffix

from .config import MIN_RESTART, ROUNDS
from .reports import IDENTITY, identity

FIELDS = ("design_id", "system", "check_sha256", "review_codes", "decision", "reason")
TAIL_FIELDS = (
    "tail_count",
    "tail_first_step",
    "tail_last_step",
    *(f"tail_{name}_{key}" for name in ("rms", "gmax") for key in ("min", "median", "max", "std")),
    "tail_pass_count",
    "tail_pass_fraction",
    "tail_gmax_peak_step",
    "tail_gmax_peak_site",
    "tail_gmax_peak_atom_index",
    "tail_top_atom_index",
    "tail_top_site",
    "tail_top_count",
    "tail_top_fraction",
    "tail_top_ties",
)
SUMMARY = (
    "quality",
    "review_codes",
    "final_restart",
    "rms_review",
    "gmax_review",
    "rms_priority",
    "gmax_priority",
    "gradient_band",
    *(
        f"{name}_{key}"
        for name in ROUNDS
        for key in (
            "steps",
            "converged",
            "reached_limit",
            "linmin_restarts",
            "repeated_linmin_failure",
            "rms",
            "gmax",
            "gmax_site",
            "gmax_atom_index",
        )
    ),
    *TAIL_FIELDS,
    "peptide_flags",
    "ss_flags",
    "leap_pairs",
    "leap_remaining",
    "his_flags",
    "ions_checked",
    "interface_ions",
    "new_interface_ions",
    "ion_solute_short",
    "ion_ion_short",
    "bond_flags",
    "water_flags",
    "heavy_flags",
    "backbone_rmsd_A",
    "interface_rmsd_A",
    "interface_contacts",
    "interface_initial_contacts",
    "interface_native_contacts",
    "interface_new_contacts",
    "interface_native_fraction",
    "interface_min_A",
)


def key(case):
    return case.name, case.system, digest(receipt(case, 6, "check"))


def decisions(path):
    if not path.is_file():
        return {}
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        require(tuple(reader.fieldnames or []) == FIELDS, f"请保留复核表原始列名和顺序 {path}")
        for row in reader:
            token = tuple(row[k] for k in FIELDS[:3])
            require(
                None not in row and None not in row.values() and token not in result,
                f"复核表有重复记录或列数不符 {path}",
            )
            result[token] = row
    return result


def disposition(case, table=None):
    """调用前应已验证 check.complete.json 及其输入和产物。"""
    data = json.loads((case.directory(6) / "check_summary.json").read_text())
    require(data.get("final_restart") == MIN_RESTART, f"第 6 步未复核当前末态 {MIN_RESTART}")
    require(data["quality"] in ("PASS", "REVIEW", "FAIL"), "无效的最小化检查状态")
    if data["quality"] != "REVIEW":
        return data["quality"]
    if table is None:
        table = decisions(ROOT / MIN_CHECK_DIR / "min_review.csv")
    row = table.get(key(case))
    if row and row["decision"].strip().upper() == "APPROVE" and row["reason"].strip():
        return "APPROVED"
    return "REVIEW"


def require_ready(case):
    status = disposition(case)
    require(
        status != "FAIL",
        f"{case.name} {case.system} 第 6 步检查失败，需排查原因，不能手工放行",
    )
    require(
        status in ("PASS", "APPROVED"),
        f"{case.name} {case.system} 第 6 步仍有异常，请先查看报告并填写 {MIN_CHECK_DIR}/min_review.csv",
    )


def merge_reviews(path, requests):
    """持锁合并多个批次。只追加新记录，保留历史手工列，不删除未选中的端点。"""
    lock = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        table = decisions(path)
        old_size = len(table)
        for case, codes in requests:
            token = key(case)
            table.setdefault(token, dict(zip(FIELDS, (*token, codes, "PENDING", ""), strict=True)))
        if old_size != len(table):
            with tempfile.TemporaryDirectory(dir=path.parent, prefix=".review-") as scratch:
                temp = Path(scratch) / path.name
                write_csv(temp, list(table.values()), FIELDS)
                os.replace(temp, path)
        return table
    finally:
        os.close(lock)


def check_summary(selected, outcomes, args):
    directory = ROOT / MIN_CHECK_DIR
    # 若全批在前置检查时失败，仍须在独立目录写失败汇总。
    directory.mkdir(parents=True, exist_ok=True)
    requests, rows = [], []
    for case in selected:
        result = outcomes[case.name, case.system]
        row = dict(
            identity(case),
            status=result["status"],
            error=result.get("error", ""),
            endpoint=case.directory(6).relative_to(directory).as_posix(),
        )
        if row["status"] == "FAIL" and not result.get("checked"):
            row["quality"] = "FAIL"
        else:
            row.update(json.loads((case.directory(6) / "check_summary.json").read_text()))
            # SKIP 仅描述本次调度。保留原检查结论，人工决定单独反映在 heat_gate。
            row["status"] = row["quality"]
            if row["quality"] == "REVIEW":
                requests.append((case, row["review_codes"]))
        rows.append(row)
    table = merge_reviews(directory / "min_review.csv", requests) if requests else {}
    for case, row in zip(selected, rows, strict=True):
        row["heat_gate"] = "FAIL" if row["quality"] == "FAIL" else disposition(case, table)
    summary = "min_check_summary" + report_suffix(selected, args) + ".csv"
    _write_reports(
        directory,
        {summary: ((*IDENTITY, "status", "heat_gate", *SUMMARY, "endpoint", "error"), rows)},
    )
    print(
        f"第 6 步汇总 {directory / summary}，{sum(r['heat_gate'] == 'REVIEW' for r in rows)} 个体系待复核，"
        f"{sum(r['heat_gate'] == 'FAIL' for r in rows)} 个失败"
    )
