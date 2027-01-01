"""只在第 11 步独立批次中发布输入和完成记录。校验当前支路、程序、掩码和上段重启。
每次计算使用新目录，失败保留日志，已验收的段不再占用 GPU。"""

import csv
import fcntl
import io
import json
import os
import tempfile
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path

import fep_common
from fep_common import digest, stamp

from . import inputs
from .config import check
from .handoff import read
from .restraints import disang


def encoded(data):
    return json.dumps(data, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def fingerprint(data):
    return sha256(encoded(data).encode()).hexdigest()


def safe(path):
    check(path.resolve() == path.absolute(), f"写入或读取路径不得通过符号链接重定向 {path}")
    return path


@contextmanager
def locked(job):
    dest = safe(job.dest)
    dest.mkdir(parents=True, exist_ok=True)
    fd = os.open(dest, os.O_DIRECTORY | os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield
    finally:
        os.close(fd)


def publish(path, text, replace=False):
    """同目录临时文件发布。只有进度表可替换，其余同名内容必须完全一致。"""
    safe(path)
    data = text.encode()
    if not replace and path.exists():
        check(path.read_bytes() == data, f"旧输入或记录与本次不同，请使用新 --label {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
        name = Path(f.name)
    if replace:
        name.replace(path)
    else:
        try:
            os.link(name, path)
        finally:
            name.unlink()


def table(path, rows):
    if not rows:
        return
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    publish(path, buffer.getvalue(), replace=True)


def window(job, rep, label):
    return job.dest / f"rep_{rep:02}" / f"lambda_{label}"


def protocol(job):
    # 无关路径的配置不使当前任务失效。重复数只负责选择，不改变已有种子。
    cfg = job.cfg
    settings = {
        "lambdas": job.grid,
        "seed": cfg["windows"]["seed"],
        "estimator": "MBAR",
        "dynamics": cfg["dynamics"],
        "validation": cfg["validation"],
        "relaxation": cfg["relaxation"],
        "window_minimization": cfg["window_minimization"],
        "softcore": cfg["charged" if job.ions else "neutral"],
    }
    if job.ions:
        settings["restraint"] = cfg["restraint"]
    return {
        "protocol": "RBFE-FEP-v3",
        "task": job.key,
        "source": job.source,
        "settings": settings,
        "natom": job.natom,
        "masks": {m: job.masks[m] for m in inputs.MASKS},
        "restraints_sha256": sha256(disang(job).encode()).hexdigest(),
    }


def confirm_inputs(job, selections, prepare=False):
    def expect(path, content):
        if prepare:
            publish(path, content)
        else:
            check(
                safe(path).is_file() and path.read_bytes() == content.encode(),
                f"请先 --prepare 或核对已修改的输入 {path}",
            )

    manifest = job.dest / "run_manifest.json"
    text = encoded(protocol(job))
    if manifest.exists() or not prepare:
        expect(manifest, text)
    if job.ions:
        expect(job.dest / "ions.RST", disang(job))
    expect(job.dest / "validation/templates/relax.in", inputs.relax(job))
    for lam in (0, 0.5, 1):
        root = job.dest / "validation/templates"
        expect(root / f"lambda{lam}_off.in", inputs.probe(job, lam))
        if job.ions:
            expect(root / f"lambda{lam}_on.in", inputs.probe(job, lam, wall=True))
    for lam in ("0.0000", "1.0000"):
        expect(
            job.dest / f"validation/templates/physical_{lam}.in",
            inputs.probe(job, lam, physical=True),
        )
        expect(
            job.dest / f"validation/templates/matrix_{lam}.in",
            inputs.probe(job, lam, wall=bool(job.ions), matrix=True),
        )
    for rep, label in selections:
        root = window(job, rep, label)
        expect(root / "min.in", inputs.minimize(job, label))
        for phase in inputs.phases(job.cfg):
            expect(root / (phase.name + ".in"), inputs.sample(job, rep, label, phase))
    job.unchanged()
    if prepare:
        expect(manifest, text)


def attempt(root, name):
    path = safe(root / "attempts")
    path.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(dir=path, prefix=name + "-"))


def seal(path, binding, folder, files, metrics, gpu, *, before_publish):
    # 对大轨迹记录同机文件标识，常规续跑无需再通读整批 NetCDF。
    large = {
        str(p.relative_to(path.parent)): list(stamp(p)) for p in files if p.name == "trajectory.nc"
    }
    hashes = {str(p.relative_to(path.parent)): digest(p) for p in files}
    data = {
        "binding": binding,
        "directory": str(folder.relative_to(path.parent)),
        "outputs": hashes,
        "trajectory_stamps": large,
        "metrics": metrics,
        "gpu": gpu,
    }
    content = encoded(dict(data, sha256=fingerprint(data)))
    # 大轨迹计算摘要可能耗时，在登记成功之前再确认本支的人工决定仍有效。
    before_publish()
    publish(path, content)


def unseal(path, binding, required):
    data = read(safe(path))
    saved = data.pop("sha256")
    check(
        saved == fingerprint(data) and data["binding"] == binding,
        f"完成记录、程序版本、参数或重启链不匹配 {path}",
    )
    rel = Path(data["directory"])
    check(
        len(rel.parts) == 2 and rel.parts[0] == "attempts" and rel.name != "..",
        f"异常尝试路径 {rel}",
    )
    folder = safe(path.parent / rel)
    files = data["outputs"]
    check(all(str(rel / name) in files for name in required), f"完成记录缺少文件 {path}")
    for name, sha in files.items():
        item = safe(path.parent / name)
        previous = data["trajectory_stamps"].get(name)
        cached = (
            not fep_common.STRICT_VERIFY
            and item.name == "trajectory.nc"
            and previous is not None
            and list(stamp(item)) == previous
        )
        check(
            item.is_relative_to(folder) and item.is_file() and (cached or digest(item) == sha),
            f"产物缺失或内容改变 {item}",
        )
    return folder, data["metrics"]
