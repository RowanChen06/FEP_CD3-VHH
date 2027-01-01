"""第 9 步可选末态确认。原始与各续跑版本各存一份检查报告。
新证据另起 PENDING 行，保留人工历史。第 10 步必须显式选择通过的版本，不按时间猜测。
"""

import argparse
import csv
import json
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from types import MappingProxyType, SimpleNamespace

import fep_common as common
from fep_common import digest, read_csv, require

from . import endpoints
from .segments import (
    BASE,
    PLAN,
    Segment,
    append_rows,
    parse,
    rows,
    segment,
    version,
    versions,
)

FIELDS = ("design_id", "system", "evidence_sha256", "candidates", "selected", "decision", "reason")


@lru_cache(maxsize=256)
def _report(path, sha):
    """仅共享同一份报告的不可变内容，切换版本和批准状态仍逐次检查。"""
    rows = read_csv(path)
    require(len(rows) == 1, f"末态报告应只有一行 {path}")
    require(digest(path) == sha, f"读取期间末态报告有变化 {path}")
    return MappingProxyType(rows[0])


def candidates(case, *, chain=None):
    """每份候选报告与其版本、端点、完成记录一起指纹化，其他端点的审批互不影响。"""
    states, hashes = {}, []
    if chain is None:
        chain = versions(case)
    for name in chain:
        item = segment(case, name)
        require(
            item.record.is_file() and not item.record.is_symlink(), f"续跑尚未完成 {item.record}"
        )
        record = digest(item.record)
        status, report = "MISSING", ""
        if item.report.exists():
            require(item.report.resolve() == item.report, f"报告路径重定向 {item.report}")
            report = digest(item.report)
            row = _report(item.report, report)
            status = row["status"]
            require(
                row["design_id"] == case.name
                and row["system"] == case.system
                and row.get("npt_version", BASE) == name
                and row["restart_path"] == str(item.file("rst7").relative_to(common.ROOT))
                and status in {"FAIL", "REVIEW", "PASS"},
                f"末态报告与目标不符 {item.report}",
            )
            if status != "FAIL":
                key = "npt3_receipt_sha256" if name == BASE else "segment_receipt_sha256"
                require(row[key] == record, f"末态报告已过期 {item.report}")
        states[name] = status
        hashes.append((name, record, report))
    fingerprint = sha256(json.dumps(hashes).encode()).hexdigest()
    return states, fingerprint


def description(states):
    return "|".join(f"{name}={status}" for name, status in states.items())


def proposal(case):
    states, fingerprint = candidates(case)
    require(any(status != "MISSING" for status in states.values()), f"{case.name} 暂无第 9 步报告")
    return dict(
        design_id=case.name,
        system=case.system,
        evidence_sha256=fingerprint,
        candidates=description(states),
        selected="",
        decision="PENDING",
        reason="",
    )


@dataclass(frozen=True)
class Confirmation:
    """固定本端点经核对的版本与证据。其他端点的编辑或补充说明不影响本任务。"""

    case: common.Case
    target: Segment
    evidence: str | None

    def check_unchanged(self):
        current = confirmation(self.case)
        require(
            current.target == self.target and current.evidence == self.evidence,
            f"{self.case.name} {self.case.system} 第 9 步末态选择或证据已改变，请重新核对",
        )


def selected(case, *, explicit=False):
    return confirmation(case, explicit=explicit).target


def confirmation(case, *, explicit=False):
    """无续跑或人工选版记录的旧端点沿用 npt3。已有续跑时禁止静默回退。"""
    key = (getattr(case, "name", None), getattr(case, "system", None))
    choices = rows(9, FIELDS, endpoint=key)
    chain = versions(case)
    for plan in rows(8, PLAN, endpoint=key).values():
        require(plan["decision"] in {"EXTEND", "HOLD", "PENDING"}, f"{key} 续跑决定无效")
        if plan["decision"] == "EXTEND":
            i = parse(plan["source"])[0]
            require(
                i + 1 < len(chain)
                and chain[i] == plan["source"]
                and chain[i + 1] == version(i + 1, int(plan["duration_ps"])),
                f"{key} 有未完成或不匹配的续跑计划，暂停交接",
            )
            require(
                digest(segment(case, chain[i]).record) == plan["source_sha256"],
                f"{key} 计划来源已改变，暂停交接",
            )
    if not explicit and chain == [BASE] and not choices:
        return Confirmation(case, segment(case), None)
    states, fingerprint = candidates(case, chain=chain)
    row = choices.get((*key, fingerprint))
    require(
        row and row["candidates"] == description(states),
        f"{key} 尚未登记或证据变化，请先执行第 9 步 --suggest",
    )
    require(row["decision"] == "APPROVE" and row["reason"].strip(), f"{key} 需要人工确认末态及原因")
    require(
        all(states[label] != "MISSING" for label in chain[1:]),
        f"{key} 仍有未检查的续跑版本，请先补齐第 9 步续跑报告",
    )
    name = row["selected"]
    require(states.get(name) == "PASS", f"{key} 所选末态 {name!r} 没有通过第 9 步")
    return Confirmation(case, segment(case, name), fingerprint)


def verify_report(case, target):
    """用当前坐标重做只读核验。人工确认不能代替 PASS，也不能掩盖过期报告。"""
    require(
        target.report.is_file() and not target.report.is_symlink(),
        f"缺少第 9 步末态报告 {target.report}",
    )
    sha = digest(target.report)
    saved = _report(target.report, sha)
    require(saved["status"] == "PASS", f"第 9 步尚未通过 {target.report}")
    args = SimpleNamespace(status=True, dry_run=False, version=target.version)
    endpoints.prepare(args)
    current = endpoints.check(case, args)
    require(current["status"] == "PASS", f"当前端点检查未通过 {case.name} {current['notes']}")
    for field in endpoints.fields(target.version):
        require(
            str(current.get(field, "")) == saved[field],
            f"第 9 步 {case.name} {case.system} 的 {field} 已失效，请核对末态报告",
        )
    require(digest(target.report) == sha, "复核期间末态报告变化")
    require(selected(case) == target, "复核期间末态选择变化")


def run(args):
    common.STRICT_VERIFY = args.verify_all
    cases = common.cases(args, 9)
    if (args.suggest or args.check_review) and (args.all or args.system == "both"):
        # 批量补表只处理续跑过或已登记选版的端点，不能把未续跑的另一支拉进审批。
        tracked = {key[:2] for key in rows(9, FIELDS)}
        cases = [c for c in cases if len(versions(c)) > 1 or (c.name, c.system) in tracked]
        require(cases, "没有需要确认的续跑末态")
    if args.suggest:
        append_rows(9, FIELDS, [proposal(case) for case in cases])
        return 0
    if args.check_review:
        for case in cases:
            target = selected(case, explicit=True)
            verify_report(case, target)
            print(f"APPROVED {case.name} {case.system} {target.version}")
        return 0
    require(args.version and args.version != BASE, "请用 --extension 指定续跑版本，例如 ext01_2ns")
    parse(args.version)
    endpoints.prepare(args)
    matched = 0
    failed = False
    additions = []
    for case in cases:
        try:
            if args.version not in versions(case):
                require(args.all or args.system == "both", f"无此续跑版本 {case.directory(8)}")
                continue
            matched += 1
            if not args.dry_run:
                require(segment(case, args.version).record.is_file(), "没有已完成的续跑记录")
            print(f"{case.name} {case.system} {args.version}")
            row = endpoints.check(case, args)
            if not args.dry_run:
                failed |= row["status"] != "PASS"
            if args.run:
                additions.append(proposal(case))
        except (*common.ERRORS, csv.Error, TypeError) as exc:
            print(f"FAIL {case.name} {case.system} {exc}")
            failed = True
    if additions:
        append_rows(9, FIELDS, additions)
    require(matched or failed, f"没有匹配的续跑版本 {args.version}")
    return int(failed)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--design", action="append")
    choice.add_argument("--all", action="store_true")
    parser.add_argument("--system", choices=(*common.SYSTEMS, "both"), default="both")
    parser.add_argument("--extension", dest="version", help="独立检查指定续跑，保留原版报告")
    parser.add_argument("--verify-all", action="store_true")
    mode = parser.add_mutually_exclusive_group(required=True)
    for flag in ("suggest", "check-review", "dry-run", "status", "run"):
        mode.add_argument("--" + flag, action="store_true")
    args = parser.parse_args()
    if args.version and (args.suggest or args.check_review):
        parser.error("--suggest / --check-review 按端点汇总全部候选，请勿指定 --extension")
    try:
        return run(args)
    except (*common.ERRORS, csv.Error, TypeError, OverflowError) as exc:
        parser.error(str(exc))
