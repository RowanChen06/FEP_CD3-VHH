"""第 8–10 步共用的 NPT 版本与证据。原始 npt3 保持旧路径和原始校验方式。
续跑版本按序号和时长定位，每次都核对所属端点、来源记录、坐标及实际积分参数。
"""

import csv
import fcntl
import json
import math
import os
import re
import tempfile
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import fep_common as common
from fep_common import digest, require

from .config import dynamics
from .engine import md_input, template

BASE = "npt3"
PLAN = ("design_id", "system", "source", "source_sha256", "duration_ps", "decision", "reason")
EXTENSIONS = "extensions"
OUTPUTS = ("in", "out", "rst7", "nc", "mdinfo", "engine.log")


def table(stage):
    name = {8: "extension_plan.csv", 9: "endpoint_selection.csv"}[stage]
    return common.ROOT / common.STAGES[stage] / name


@contextmanager
def locked(directory):
    handle = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield
    finally:
        os.close(handle)


@lru_cache(maxsize=16)
def _rows(path, sha, fields):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        require(tuple(reader.fieldnames or ()) == fields, f"请保留原始列名及顺序 {path}")
        rows, by_endpoint = {}, {}
        for row in reader:
            require(None not in row and None not in row.values(), f"复核表列数错误 {path}")
            key = tuple(row[k] for k in fields[:3])
            require(all(key) and key not in rows, f"缺少或重复的任务 {key}，请核对 {path}")
            rows[key] = row
            by_endpoint.setdefault(key[:2], {})[key] = row
    require(digest(path) == sha, f"读取期间表格有变化 {path}")
    return rows, by_endpoint


def rows(stage, fields, *, endpoint=None):
    """每版表格只建立一次索引，避免每次检查一个窗口都遍历所有端点的审批。"""
    path = table(stage)
    require(not path.is_symlink(), f"表格不能使用符号链接 {path}")
    if not path.exists():
        return {}
    records, grouped = _rows(path, digest(path), fields)
    return records if endpoint is None else grouped.get(endpoint, {})


def append_rows(stage, fields, additions):
    """仅追加新证据，保留既有决定与其他批次。重复生成同一表时不触碰文件。"""
    path = table(stage)
    with locked(path.parent):
        before = digest(path) if path.exists() else None
        records = rows(stage, fields).copy()
        size = len(records)
        for row in additions:
            key = tuple(row[k] for k in fields[:3])
            existing = records.setdefault(key, row)
            require(
                all(existing[k] == row[k] for k in fields[:-3]),
                f"{key} 原始证据不一致，请核对 {path}",
            )
        if len(records) != size:
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
                tmp = Path(handle.name)
            try:
                common.write_csv(tmp, records.values(), fields)
                require((digest(path) if path.exists() else None) == before, f"表格已变化 {path}")
                os.replace(tmp, path)
            finally:
                tmp.unlink(missing_ok=True)
        print(f"{path} 新增 {len(records) - size} 行")


def version(index, duration):
    require(type(duration) is int and duration > 0, "续跑时长必须为正整数 ps")
    span = f"{duration // 1000}ns" if duration % 1000 == 0 else f"{duration}ps"
    return f"ext{index:02d}_{span}"


def parse(name):
    if name == BASE:
        return 0, 0
    match = re.fullmatch(r"ext([0-9]{2,6})_([1-9][0-9]{0,9})(ns|ps)", name)
    require(match, f"无效的 NPT 版本 {name!r}")
    number = int(match[1])
    duration = int(match[2]) * (1000 if match[3] == "ns" else 1)
    require(number and name == version(number, duration), f"非标准续跑版本 {name!r}")
    return number, duration


def versions(case):
    directory = case.directory(8) / EXTENSIONS
    if not os.path.lexists(directory):
        return [BASE]
    require(directory.is_dir() and not directory.is_symlink(), f"异常续跑目录 {directory}")
    found = {}
    for path in directory.iterdir():
        if not path.name.startswith("ext"):
            continue
        index, _ = parse(path.name)
        require(path.is_dir() and not path.is_symlink(), f"无效续跑目录 {path}")
        require(index not in found, f"同一轮存在多个续跑目录 {path}")
        found[index] = path.name
    require(sorted(found) == list(range(1, len(found) + 1)), f"续跑编号不连续 {directory}")
    return [BASE, *(found[k] for k in sorted(found))]


@dataclass(frozen=True)
class Segment:
    version: str
    directory: Path
    report: Path

    @property
    def stem(self):
        return self.version.split("_", 1)[0]

    @property
    def record(self):
        name = "npt3.complete.json" if self.version == BASE else "manifest.json"
        return self.directory / name

    def file(self, suffix):
        return self.directory / f"{self.stem}.{suffix}"


def segment(case, name=BASE):
    parse(name)
    folder = Path() if name == BASE else Path(EXTENSIONS) / name
    return Segment(
        name, case.directory(8) / folder, case.directory(9) / folder / "endpoint_check.csv"
    )


def parameters(previous, duration):
    """只替换步数、帧数和累计时间。必须在日志与轨迹的输出边界结束。"""
    base = dynamics()["npt3"]
    steps = round(duration / base["dt_ps"])
    require(
        0 < steps < 2**31
        and math.isclose(steps * base["dt_ps"], duration, rel_tol=0, abs_tol=1e-8)
        and steps % base["ntpr"] == 0
        and steps % base["ntwx"] == 0,
        "续跑时长必须对应整数步，且同时满足 ntpr、ntwx 输出间隔",
    )
    return dict(
        base, nstlim=steps, frames=steps // base["ntwx"], end_ps=previous["end_ps"] + duration
    )


def evidence(case, previous, target, params):
    return dict(
        schema=1,
        identity=case.identity,
        version=target.version,
        source=previous.version,
        source_sha256=digest(previous.record),
        restart_sha256=digest(previous.file("rst7")),
        topology_sha256=digest(case.directory(4) / "system.prmtop"),
        parameters=params,
    )


def mdin(case, params):
    return md_input(template(8, BASE), case, None, BASE, params)


def checked(case, name=BASE):
    """验证至指定版本为止的整条重启链。不能由目录修改时间或文件名推定已通过。"""
    index, _ = parse(name)
    previous = segment(case)
    # verify 已逐段核对三段 NPT 的起点和必需产物。
    common.verify(case, 8, BASE)
    params = dynamics()[BASE]
    if not index:
        return previous, params
    chain = versions(case)
    require(index < len(chain) and chain[index] == name, f"找不到指定的续跑 {name}")
    for label in chain[1 : index + 1]:
        target = segment(case, label)
        start = params["end_ps"]
        params = parameters(params, parse(label)[1])
        require(
            target.record.is_file() and not target.record.is_symlink(),
            f"续跑未完成 {target.record}",
        )
        meta = json.loads(target.record.read_text())
        expected = evidence(case, previous, target, params)
        expected.update(
            status="DONE",
            start_ps=start,
            trajectory=target.file("nc").relative_to(common.ROOT).as_posix(),
            trajectory_bytes=target.file("nc").stat().st_size,
        )
        require(
            all(meta.get(k) == v for k, v in expected.items()),
            f"续跑来源或参数不匹配 {target.record}",
        )
        paths = [target.file(k) for k in OUTPUTS]
        require(
            set(meta["outputs"]) == {p.name for p in paths}, f"续跑文件清单不完整 {target.record}"
        )
        for path in paths:
            require(path.is_file() and not path.is_symlink(), f"缺少续跑文件 {path}")
            require(digest(path) == meta["outputs"][path.name], f"续跑文件已改变 {path}")
        require(
            target.file("in").read_text("ascii") == mdin(case, params), f"续跑输入不匹配 {label}"
        )
        previous = target
    return previous, params
