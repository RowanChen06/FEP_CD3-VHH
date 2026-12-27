"""分组确认表的生成、核验和展开。人工只改主表，明细与异常表由原始证据重建。

复用逐 PDB 的计算、缓存和最终读表校验。重新建议时保留依据未变的人工决定，
若新成员改变已复核的共享位点，则停止并保留原表，避免自动扩大确认范围。
"""

import csv
import fcntl
import io
from collections import defaultdict
from pathlib import Path

from . import review as base
from .grouping import COLUMNS, DETAIL_COLUMNS, DETAILS, EXCEPTIONS, summarize
from .tools import digest

FILES = (DETAILS, EXCEPTIONS, base.TABLE)


def _csv(raw, columns, filename):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    try:
        if sorted(reader.fieldnames or []) != sorted(columns):
            raise ValueError(f"{filename} 表头不符")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{filename} 第 {reader.line_num} 行字段不完整")
            yield row
    except csv.Error as exc:
        raise ValueError(f"{filename} 格式有误：{exc}") from exc


def _files(directory):
    return {
        name: (directory / name).read_bytes() if (directory / name).is_file() else None
        for name in FILES
    }


def _records(directory, rows):
    refs = {}
    for row in rows:
        if refs.setdefault(row["sample"], row["review_id"]) != row["review_id"]:
            raise ValueError("同一样本引用了多个批次")
    return {sample: (ref, base.read_record(directory, ref)) for sample, ref in refs.items()}


def _read(directory, policy, files):
    if files[base.TABLE] is None:
        raise ValueError(f"缺少 {directory / base.TABLE}，请先生成建议并人工确认")
    if files[DETAILS] is None or files[EXCEPTIONS] is None:
        raise ValueError("分组明细或异常表缺失，请检查文件或先生成建议")
    records = _records(directory, _csv(files[DETAILS], DETAIL_COLUMNS, DETAILS))
    expected, details, reports = summarize(directory, records, policy)
    for name, content in reports.items():
        if files[name] != content:
            raise ValueError(f"{name} 与原始证据不符，请恢复只读表")
    decisions = {}
    for row in _csv(files[base.TABLE], COLUMNS, base.TABLE):
        label = row["decision_id"]
        if label in decisions:
            raise ValueError(f"确认表存在重复决定：{base.key(row)}")
        decisions[label] = row
    if decisions.keys() != {row["decision_id"] for row in expected}:
        raise ValueError("确认表与明细不符，有缺失、多余或过期的决定")
    for row in expected:
        base.verify_fields(row, decisions[row["decision_id"]], COLUMNS)
    return records, decisions, details


def load_grouped(directory, policy):
    """重建逐样本视图，仅在内存中传播人工选择。后续仍须调用 read_confirmed。"""
    directory = Path(directory)
    files = _files(directory)
    _, decisions, details = _read(directory, policy, files)
    table = defaultdict(dict)
    for row in details:
        if row["chain"]:
            choice = decisions[row["decision_id"]]
            row.update({name: choice[name] for name in base.EDITABLE})
            row["group_suggestion"] = choice["suggested_state"]
        else:
            row.update(confirmed="N/A", manual_state="", note="")
        table[row["sample"]][base.key(row)] = row
    return table, digest(files[base.TABLE])


def _edited(row):
    return (
        row["manual_state"].strip()
        or row["note"].strip()
        or row["confirmed"].strip() != ("PENDING" if row["chain"] else "N/A")
    )


def _previous(directory, policy, files):
    if all(data is None for data in files.values()):
        return {}, {}
    if files[base.TABLE] is not None and files[DETAILS] is None and files[EXCEPTIONS] is None:
        # 可从未人工编辑的旧版逐行表安全转换。禁止猜测多条手工结论该如何合并。
        rows = list(_csv(files[base.TABLE], base.FIELDS, base.TABLE))
        if any(_edited(row) for row in rows):
            raise ValueError("旧版逐行表已有人工填写，请先归档三张表或单独保留原表再重新建议")
        records = _records(directory, rows)
        original = {
            base.key(r): dict(r, review_id=ref)
            for ref, record in records.values()
            for r in record["rows"]
        }
        if len(original) != len(rows) or original.keys() != {base.key(r) for r in rows}:
            raise ValueError("旧版逐行表与证据位点不符")
        for row in rows:
            base.verify_fields(original[base.key(row)], row)
        return records, {}
    records, decisions, _ = _read(directory, policy, files)
    return records, {key: row for key, row in decisions.items() if _edited(row)}


def _publish(directory, previous, updated):
    # 主表最后写入。若其他文件写入失败则回滚，避免三表在正常错误后只更新一部分。
    if _files(directory) != previous:
        raise ValueError("评估期间表格已被编辑，未覆盖，请重新合并")
    written = []
    try:
        for name in FILES:
            if previous[name] != updated[name]:
                base.atomic_write(directory / name, updated[name])
                written.append(name)
    except OSError:
        for name in reversed(written):
            if previous[name] is None:
                (directory / name).unlink(missing_ok=True)
            else:
                base.atomic_write(directory / name, previous[name])
        raise


def suggest_grouped(
    inputs, directory, policy, *, ph=base.DEFAULT_PH, tools=None, jobs=1, replace_all=False
):
    """先独立评估各体系，再汇总共享位点。局部更新保留其余样本，全量更新以当前清单为准。"""
    groups = base.group_inputs(inputs, ph)
    if jobs < 1:
        raise ValueError("jobs 必须为正整数")
    directory = Path(directory)
    evidence = directory / base.EVIDENCE
    evidence.mkdir(parents=True, exist_ok=True)
    with (evidence / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        previous = _files(directory)
        records, edits = _previous(directory, policy, previous)
        if replace_all:
            records = {}
        for sample, ref, record in base.evaluate_groups(groups, evidence, ph, tools, jobs):
            records[sample] = (ref, record)
        decisions, _, reports = summarize(directory, records, policy)
        for row in decisions:
            existing = edits.pop(row["decision_id"], None)
            if existing:
                base.verify_fields(row, existing, COLUMNS)
                row.update({name: existing[name] for name in base.EDITABLE})
        if edits:
            raise ValueError("已复核的成员或证据改变，请先另存并移走三张表，再重新生成确认表")
        reports[base.TABLE] = base.serialize(decisions, COLUMNS)
        _publish(directory, previous, reports)
    return directory / base.TABLE
