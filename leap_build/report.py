"""整理每个体系的建模指标和复核项。汇总只读取本次选中的端点，不扫描旧工作目录。

按清单顺序写表。失败项只保留错误信息，定向重试使用独立文件名，不覆盖全批记录。
"""

import csv
import fcntl
import json
import os
import tempfile
from hashlib import sha256
from pathlib import Path

from .config import matches_snapshot
from .quality import warning

ISSUE_FIELDS = ("source", "line", "severity", "code", "message")
METRICS = (
    "quality",
    "review_count",
    "review_codes",
    "tleap_warnings",
    "protein_force_field",
    "water_model",
    "box_shape",
    "buffer_A",
    "his_ph",
    "salt",
    "placement",
    "target_salt_M",
    "realized_salt_M",
    "mobile_ion_strength_M",
    "solute_charge_e",
    "final_charge_e",
    "salt_pairs",
    "counterion",
    "counterions",
    "na_count",
    "cl_count",
    "water_count",
    "probe_volume_A3",
    "box_volume_A3",
    "a_A",
    "b_A",
    "c_A",
    "alpha_deg",
    "beta_deg",
    "gamma_deg",
    "min_image_gap_A",
    "image_atom_1",
    "image_atom_2",
    "total_atoms",
    "solute_residues",
    "disulfides",
    "nme_count",
    "hid",
    "hie",
    "hip",
    "zero_occupancy_atoms",
    "min_ion_solute_A",
    "min_ion_ion_A",
    "short_ion_pairs",
    "short_ion_solute",
    "interface_na",
    "interface_cl",
    "config_sha256",
    "amber_inputs_sha256",
)
ID_FIELDS = ("design_id", "system")
SUMMARY_FIELDS = (
    *ID_FIELDS,
    "parent_id",
    "mutations",
    "status",
    "delta_charge_vs_parent_e",
    *METRICS,
    "error",
    "endpoint",
)


def save_metrics(work, metrics, notices, write_csv):
    reviews = [r for r in notices if r["severity"] == "REVIEW"]
    metrics.update(
        quality="REVIEW" if reviews else "PASS",
        review_count=len(reviews),
        review_codes="|".join(sorted({r["code"] for r in reviews})),
    )
    if set(metrics) != set(METRICS):
        raise ValueError(f"建模指标字段不匹配 {set(metrics) ^ set(METRICS)}")
    (work / "build_metrics.json").write_text(
        json.dumps(metrics, ensure_ascii=False, allow_nan=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    write_csv(work / "build_warnings.csv", notices, ISSUE_FIELDS)


def report_suffix(selected, args):
    if args.all:
        return "" if args.system == "both" else "_" + args.system
    keys = sorted((c.name, c.system) for c in selected)
    return "_selection_" + sha256(json.dumps(keys).encode()).hexdigest()[:12]


def _write_reports(directory, tables):
    """同批的各表先写到临时目录，锁内替换并最后发布汇总表。"""
    with tempfile.TemporaryDirectory(dir=directory, prefix=".report-") as scratch:
        for name, (fields, rows) in tables.items():
            with (Path(scratch) / name).open("w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        lock = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
        try:
            fcntl.flock(lock, fcntl.LOCK_EX)
            for name in tables:
                os.replace(Path(scratch) / name, directory / name)
        finally:
            os.close(lock)


def summarize(directory, selected, outcomes, args):
    """读取已经校验过的端点数据。电荷差只在本批同一体系的父本也成功时计算。"""
    rows, issues, charges = [], [], {}
    for case in selected:
        key = (case.name, case.system)
        outcome = outcomes[key]
        endpoint = case.directory(4)
        identity = dict(design_id=case.name, system=case.system)
        row = dict(
            identity,
            parent_id=case.row["parent_id"],
            mutations=case.row["mutations"],
            status=outcome["status"],
            error=outcome.get("error", ""),
            endpoint=endpoint.relative_to(directory).as_posix(),
        )
        if row["status"] == "FAIL":
            row["quality"] = "FAIL"
            notices = [warning("BUILD_FAILED", row["error"], "driver", severity="FAIL")]
        else:
            data = json.loads((endpoint / "build_metrics.json").read_text(encoding="utf-8"))
            if set(data) != set(METRICS) or not matches_snapshot(
                endpoint / "simulation_config.toml", data["config_sha256"], args.cfg
            ):
                raise ValueError(f"无法按本次配置合并 {endpoint}")
            row.update(data)
            charges[key] = data["solute_charge_e"]
            with (endpoint / "build_warnings.csv").open(encoding="utf-8", newline="") as f:
                notices = list(csv.DictReader(f))
        rows.append(row)
        issues.extend(dict(identity, **issue) for issue in notices)

    def batch_notice(row, issue):
        issues.append(dict(design_id=row["design_id"], system=row["system"], **issue))
        row["quality"] = "REVIEW"
        row["review_count"] += 1
        row["review_codes"] = "|".join(filter(None, (row["review_codes"], issue["code"])))

    signatures = {r["amber_inputs_sha256"] for r in rows if r["status"] != "FAIL"}
    deltas = {}
    for row in rows:
        parent = charges.get((row["parent_id"], row["system"]))
        if parent is not None and "solute_charge_e" in row:
            delta = row["solute_charge_e"] - parent
            row["delta_charge_vs_parent_e"] = delta
            deltas.setdefault(row["design_id"], set()).add(delta)
    for row in rows:
        if len(signatures) > 1 and row["status"] != "FAIL":
            batch_notice(
                row,
                warning(
                    "MIXED_AMBER_INPUTS",
                    "本批次的 tleap 或加载参数不完全一致，核对 build_provenance.json",
                    "batch",
                ),
            )
        changes = deltas.get(row["design_id"], set())
        if "delta_charge_vs_parent_e" not in row or not any(changes):
            continue
        issue = (
            warning("CHARGE_DELTA_MISMATCH", "复合物和游离态相对父本的电荷变化不同", "batch")
            if len(changes) > 1
            else warning(
                "CHARGE_CHANGE",
                f"相对父本电荷变化 {row['delta_charge_vs_parent_e']:+d} e，FEP 前需复核电荷处理",
                "batch",
            )
        )
        batch_notice(row, issue)
    suffix = report_suffix(selected, args)
    summary = f"build_summary{suffix}.csv"
    warnings = f"build_warnings{suffix}.csv"
    _write_reports(
        directory,
        {
            warnings: ((*ID_FIELDS, *ISSUE_FIELDS), issues),
            summary: (SUMMARY_FIELDS, rows),
        },
    )
    review = sum(r["quality"] == "REVIEW" for r in rows)
    print(f"建模汇总 {directory / summary}，{review} 个体系需复核。明细 {warnings}")
