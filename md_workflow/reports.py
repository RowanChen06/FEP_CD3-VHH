"""汇总本次选中的端点。定向重试使用独立文件名，跳过项从已核验的结果读取。"""

from fep_common import ERRORS, LABELS, ROOT, STAGES, receipt, verify

from leap_build.report import _write_reports, report_suffix

from .config import FINAL_MIN, ROUNDS, review
from .logs import abnormal_stop, read_metrics, review_issues

IDENTITY = ("design_id", "system", "parent_id", "mutations")


def identity(case):
    return dict(
        design_id=case.name,
        system=case.system,
        parent_id=case.row["parent_id"],
        mutations=case.row["mutations"],
    )


def minimum_status(case):
    """只读显示末轮的停止原因及复核线索，结构检查由第 6 步完成。"""
    history = [read_metrics(case, name) for name in ROUNDS]
    last = history[-1]
    final = last["final"]
    cfg = review()
    issues = review_issues(history, cfg)
    return (
        f"steps={final['step']}/{last['maxcyc']} converged={last['converged']} "
        f"RMS={final['rms_gradient']:g}/{cfg['rms_review']:g} "
        f"GMAX={final['gmax']:g}/{cfg['gmax_review']:g} "
        f"{final['gmax_site']} #{final['gmax_atom_index']} "
        f"review_codes={'|'.join(issues) or '-'}"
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
                if stage == 5 and abnormal_stop(read_metrics(case, label)):
                    stopped = True
                    yield label, "STOPPED", f"{label} 异常停止，保留本轮诊断"
                    continue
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
        cfg = review()
        fields = (
            "start",
            "restart",
            "reference",
            "restraint_wt",
            "ntmin",
            "maxcyc",
            "ncyc",
            "ntpr",
            "ntwr",
            "drms",
            "energy_first",
            "energy_final",
            "rms_final",
            "gmax_final",
            "gmax_site",
            "gmax_atom_index",
            "steps",
            "converged",
            "reached_limit",
            "issues",
            "rms_review",
            "gmax_review",
            "review_codes",
        )
    else:
        fields = ("steps", "time_ps", "frames", "restraint_wt")
    rows = []
    for case in selected:
        result = outcomes[case.name, case.system]
        history = []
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
            if status in {"DONE", "SKIP", "STOPPED"}:
                if stage == 5:
                    data = read_metrics(case, label)
                    history.append(data)
                    first, final = data["first"], data["final"]
                    row.update(
                        start=data["start"],
                        restart=f"{label}.rst7",
                        reference=data["reference"],
                        restraint_wt=data["restraint_wt"],
                        ntmin=params["ntmin"],
                        maxcyc=data["maxcyc"],
                        ncyc=params.get("ncyc", ""),
                        ntpr=params["ntpr"],
                        ntwr=params["ntwr"],
                        drms=data["drms"],
                        energy_first=first["energy_kcal_mol"],
                        energy_final=final["energy_kcal_mol"],
                        rms_final=final["rms_gradient"],
                        gmax_final=final["gmax"],
                        gmax_site=final["gmax_site"],
                        gmax_atom_index=final["gmax_atom_index"],
                        steps=final["step"],
                        converged=data["converged"],
                        reached_limit=data["reached_limit"],
                        issues="|".join(data["issues"]),
                    )
                    if label == FINAL_MIN:
                        row.update(
                            rms_review=cfg["rms_review"],
                            gmax_review=cfg["gmax_review"],
                            review_codes="|".join(review_issues(history, cfg)),
                        )
                else:
                    row.update(
                        steps=params["nstlim"],
                        time_ps=params["end_ps"],
                        frames=params["frames"],
                        restraint_wt=params["restraint_wt"],
                    )
            rows.append(row)
    # 按末轮配置名区分汇总，保留既往批次的其他版本。
    stem = {5: f"min_summary_{FINAL_MIN}", 7: "heat_summary", 8: "npt_summary"}[stage]
    name = stem + report_suffix(selected, args) + ".csv"
    columns = (*IDENTITY, "segment", "status", *fields, "endpoint", "error")
    _write_reports(directory, {name: (columns, rows)})
    print(f"第 {stage} 步汇总 {directory / name}")
