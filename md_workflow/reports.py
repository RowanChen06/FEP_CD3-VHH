"""汇总本次选中的端点。定向重试使用独立文件名，跳过项从已核验的结果读取。"""

import json

from fep_common import ERRORS, LABELS, ROOT, STAGES, receipt, verify

from leap_build.report import _write_reports, report_suffix

IDENTITY = ("design_id", "system", "parent_id", "mutations")


def identity(case):
    return dict(
        design_id=case.name,
        system=case.system,
        parent_id=case.row["parent_id"],
        mutations=case.row["mutations"],
    )


def segment_results(case, stage, result):
    """以逐段完成记录为准。保留失败前已发布的段，后续未执行段不继承报错。"""
    stopped = False
    for label in LABELS[stage]:
        if stopped:
            yield label, "NOT_RUN", ""
            continue
        if receipt(case, stage, label).is_file():
            try:
                verify(case, stage, label)
            except ERRORS as exc:
                stopped = True
                yield label, "FAIL", str(exc)
            else:
                reused = result["status"] == "SKIP" or label in result.get("existing_segments", ())
                yield label, "SKIP" if reused else "DONE", ""
            continue
        stopped = True
        status = "BLOCKED" if result.get("blocked") else "FAIL"
        yield label, status, result.get("error") or f"缺少 {label} 的完成记录"


def simulation_summary(stage, selected, outcomes, args):
    directory = ROOT / STAGES[stage]
    if stage == 5:
        fields = (
            "restraint_wt",
            "maxcyc",
            "drms",
            "energy_first",
            "energy_final",
            "rms_final",
            "gmax_final",
            "gmax_site",
            "steps",
            "converged",
            "reached_limit",
            "issues",
        )
    else:
        fields = ("steps", "time_ps", "frames", "restraint_wt")
    rows = []
    for case in selected:
        result = outcomes[case.name, case.system]
        for label, status, error in segment_results(case, stage, result):
            params = args.settings[label]
            folder = case.directory(stage)
            row = dict(
                identity(case),
                segment=params.get("round", label),
                status=status,
                endpoint=folder.relative_to(directory).as_posix(),
                error=error,
            )
            if status in {"DONE", "SKIP"}:
                if stage == 5:
                    data = json.loads((folder / f"{label}_metrics.json").read_text())
                    first, final = data["first"], data["final"]
                    row.update(
                        restraint_wt=data["restraint_wt"],
                        maxcyc=data["maxcyc"],
                        drms=data["drms"],
                        energy_first=first["energy_kcal_mol"],
                        energy_final=final["energy_kcal_mol"],
                        rms_final=final["rms_gradient"],
                        gmax_final=final["gmax"],
                        gmax_site=final["gmax_site"],
                        steps=final["step"],
                        converged=data["converged"],
                        reached_limit=data["reached_limit"],
                        issues="|".join(data["issues"]),
                    )
                else:
                    row.update(
                        steps=params["nstlim"],
                        time_ps=params["end_ps"],
                        frames=params["frames"],
                        restraint_wt=params["restraint_wt"],
                    )
            rows.append(row)
    name = {5: "min", 7: "heat", 8: "npt"}[stage] + "_summary" + report_suffix(selected, args) + ".csv"
    columns = (*IDENTITY, "segment", "status", *fields, "endpoint", "error")
    _write_reports(directory, {name: (columns, rows)})
    print(f"第 {stage} 步汇总 {directory / name}")
