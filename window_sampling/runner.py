"""按支路核验探针，通过后才按窗口派发。每窗独立最小化后依次平衡、分段采样并保存可追踪的重启链。
待计算窗口按本机空闲 GPU 排队，现有合格分段在分配资源前跳过。"""

from dataclasses import dataclass, field

from fep_common import digest

from . import engine, inputs
from .config import check
from .handoff import read
from .logs import check_phase, matrix_error
from .minimization import check_log, check_result
from .storage import (
    attempt,
    encoded,
    fingerprint,
    protocol,
    publish,
    safe,
    seal,
    table,
    unseal,
    window,
)

RUN_ERRORS = (
    OSError,
    ValueError,
    KeyError,
    IndexError,
    TypeError,
    RuntimeError,
    ImportError,
    ArithmeticError,
)


def probe_binding(job, version):
    return {"protocol": fingerprint(protocol(job)), "engine": version, "reviews": job.reviews}


def amber_target(job, rep):
    """第 12 步的 AmberTools 约定。两个环境的方向相同，分段续算属于同一个 trial。"""
    task = job.plan.identity
    environment = {"CD3-VHH": "target", "VHH": "reference"}[task["system"]]
    return {
        "environment": environment,
        "stage": task.get("transformation_id") or "direct",
        "trial": f"rep_{rep:02}",
        "mode": job.cfg["windows"]["estimator"],
        "temp_K": job.cfg["dynamics"]["temperature_K"],
    }


def verified_probe(job, version=None):
    complete = safe(job.dest / "validation/complete.json")
    if not complete.exists():
        return None
    if version is None:
        version = read(complete)["binding"]["engine"]
    required = [
        "report.json",
        "relaxed.rst7",
        "relaxation.json",
        "relax/mdin",
        "relax/mdout",
        "relax/engine.log",
        "relax/restart.rst7",
    ]
    if job.ions:
        required.append("relax/ions.RST")
    folder, metrics = unseal(complete, probe_binding(job, version), required)
    report = read(folder / "report.json")
    check(
        metrics["status"] == "PASS"
        and metrics["endpoints"] == len(report["endpoints"]) == 2
        and metrics["coions"] == len(job.ions) == len(report["ions"])
        and metrics["probes"] == len(report["probes"])
        and inputs.required_probes(job) == report["probes"].keys()
        and report["lambda_states"] == job.grid
        and report["matrix_max_error_kcal_mol"] == matrix_error(job, report["probes"]),
        f"{job.key} 端点验证不完整",
    )
    water = report["water"]
    count = job.source["water_review"]["count"]
    check(
        count == water["water_count"] > 0
        and water.get("relaxed_water_count") == count
        and all(e["water_count"] == count for e in report["endpoints"]),
        "全盒弛豫或端点探针水数与第 10 步不一致",
    )
    nearest = water["nearby_min_oo_A"]
    pair = water["nearest_oxygen_A_1based"]
    check(
        (nearest is None and not pair)
        or (
            nearest is not None
            and nearest >= job.cfg["relaxation"]["oxygen_floor_A"]
            and len(pair) == 2
            and 0 < pair[0] < pair[1] <= job.natom
        ),
        "全盒最近邻水氧记录缺失或间距不足",
    )
    moved = {
        str(d["oxygen"]) for d in job.source["water_review"]["decisions"] if d["action"] == "MOVE"
    }
    for endpoint in report["endpoints"]:
        errors = endpoint["relocated_water_max_force_errors"]
        check(
            errors.keys() == moved
            and all(
                0 <= value <= job.cfg["validation"]["force_tolerance_kcal_mol_A"]
                for value in errors.values()
            ),
            "移水原子力复核缺失或超差",
        )
    check(
        water == read(folder / "relaxation.json")
        and water["status"] == "PASS"
        and not water["residual_contacts"]
        and water["local_residues"] == job.source["local_residues"]
        and water["mobile_protein_atoms"] > 0
        and not water["protein_contacts"]
        and 0 <= water["protein_max_shift_A"] <= job.cfg["relaxation"]["protein_max_shift_A"]
        and (water["local_oxygen_A_1based"] or not job.source["water_review"]["decisions"])
        and 0 <= water["max_shift_A"] <= job.cfg["relaxation"]["max_shift_A"]
        and water["minimization"] == check_log(folder / "relax", job.cfg["relaxation"], job.natom)
        and digest(folder / "relaxed.rst7") == water["start_sha256"]
        and (folder / "relax/mdin").read_text(encoding="ascii") == inputs.relax(job),
        "局部弛豫记录、输入或起点与端点验证不一致",
    )
    for ion, data in zip(job.ions, report["ions"], strict=True):
        check(
            ion["hybrid_atom"] == data["hybrid_atom"]
            and len(data["moves"]) == len(job.cfg["validation"]["move_distances_A"])
            and len(data["wall"]) == 4
            and {(r["clambda"], r["image"]) for r in data["wall"]}
            == {(0, 0), (0.5, 0), (1, 0), (1, 1)},
            f"{job.key} 补偿离子测试不完整",
        )
    return digest(complete)


def validate_selected(jobs, args):
    binary, version = engine.executable()
    pending = []
    for job in jobs:
        if verified_probe(job, version):
            print(f"SKIP 已验证 {job.key}")
            continue
        missing = set(job.reviews) - set(args.accept_review)
        check(
            not missing,
            f"{job.key} 请先复核第 10 步，再显式确认 "
            + " ".join(f"--accept-review {c}" for c in sorted(missing)),
        )
        pending.append(job)

    def work(job, gpu):
        try:
            from .validation import validate

            validate(job, binary, gpu, probe_binding(job, version))
            check(verified_probe(job, version), "探针完成记录缺失")
            print(f"PASS {job.key}", flush=True)
            return True
        except RUN_ERRORS as exc:
            print(f"FAIL {job.key} {type(exc).__name__} {exc}", flush=True)
            return False

    return all(engine.scheduled(pending, args, work))


@dataclass
class Window:
    job: object
    rep: int
    label: str
    proof: str
    min_metrics: dict = field(default_factory=dict, init=False)

    @property
    def path(self):
        return window(self.job, self.rep, self.label)

    def current(self):
        self.job.unchanged()
        check(
            digest(self.job.dest / "validation/complete.json") == self.proof,
            "验证记录改变，请重新检查",
        )
        if self.job.ions:
            from .restraints import disang

            check(
                safe(self.job.dest / "ions.RST").read_text() == disang(self.job), "离子约束输入改变"
            )

    def start_coordinates(self):
        """只用本次通过全部探针的坐标。排队或断点恢复期间也不允许悄悄退回旧起点。"""
        check(self.proof, "缺少有效端点验证，不可选择窗口起点")
        complete = safe(self.job.dest / "validation/complete.json")
        data = read(complete)
        check(digest(complete) == self.proof, "端点验证记录已改变")
        name = data["directory"] + "/relaxed.rst7"
        start = safe(complete.parent / name)
        check(
            start.is_relative_to(complete.parent) and digest(start) == data["outputs"][name],
            "局部弛豫起点已改变",
        )
        return start

    def _phase(self, phase, previous, start, binary, gpu):
        """计算或只读验收一个阶段。只有封存且摘要通过的重启才能成为下一段输入。"""
        minimizing = phase.name == "min"
        record = safe(self.path / (phase.name + ".complete.json"))
        text = (
            inputs.minimize(self.job, self.label)
            if minimizing
            else inputs.sample(self.job, self.rep, self.label, phase)
        )
        planned = safe(self.path / (phase.name + ".in"))
        check(planned.read_text(encoding="ascii") == text, f"已准备的输入改变 {planned}")
        binding = {
            "probe": self.proof,
            "previous": previous,
            "start": digest(start),
            "mdin": digest(planned),
            "replica": self.rep,
            "label": self.label,
            "phase": phase.name,
        }
        required = [
            "mdin",
            "mdout",
            "restart.rst7",
            "engine.log" if minimizing else "trajectory.nc",
        ]
        if self.job.ions:
            required.append("ions.RST")
        if not record.exists():
            if binary is None:
                return None
            self.current()
            folder = attempt(self.path, phase.name)
            print(
                f"  {self.job.key} rep{self.rep} λ={self.label} {phase.name} {folder.name}",
                flush=True,
            )
            engine.execute(
                self.job,
                binary,
                gpu,
                folder,
                text,
                self.job.topology,
                start,
                bool(self.job.ions),
                **({"reference": start} if minimizing else {}),
            )
            if minimizing:
                _, info = check_result(
                    self.job, folder, self.job.cfg["window_minimization"], self.job.source["box"]
                )
            else:
                info = check_phase(self.job, folder, self.label, phase)
            self.current()
            check(
                binding["start"] == digest(start)
                and binding["mdin"] == digest(folder / "mdin") == digest(planned),
                "计算期间输入或重启发生变化",
            )
            check(
                digest(binary)
                == read(self.job.dest / "validation/complete.json")["binding"]["engine"]["sha256"],
                "PMEMD 已改变，请用相同版本重新验证",
            )
            seal(
                record,
                binding,
                folder,
                [folder / f for f in required],
                info,
                gpu,
                before_publish=self.current,
            )
        folder, info = unseal(record, binding, required)
        check(digest(folder / "mdin") == binding["mdin"], f"分段输入与模板不符 {record}")
        return folder, info, digest(record)

    def inspect(self, binary=None, gpu=None):
        """按顺序验收。每一段都绑定到相同的端点验证记录和前一份完成记录。"""
        self.min_metrics.clear()
        index = safe(self.path / "production_segments.json")
        phases = [
            inputs.Phase("min", self.job.cfg["window_minimization"]["maxcyc"], 0, False),
            *inputs.phases(self.job.cfg),
        ]
        # 发布链必须是连续前缀。不能为了缺失的早期段覆盖后面的已有结果。
        present = [safe(self.path / (p.name + ".complete.json")).exists() for p in phases]
        check(
            present == sorted(present, reverse=True) and (not index.exists() or all(present)),
            f"重启链中断，缺少最小化或前序段 {self.path}",
        )
        if not self.proof:
            check(binary is None and not any(present), "缺少端点验证或已存在无来源的窗口")
            return [], False
        previous = self.proof
        start = self.start_coordinates()
        missing = False
        segments = []
        for phase in phases:
            verified = self._phase(phase, previous, start, binary, gpu)
            if verified is None:
                missing = True
                break
            folder, info, previous = verified
            if phase.name == "min":
                params = self.job.cfg["window_minimization"]
                # 重启在发布前已核验并封存，续算核对文件摘要和日志，避免反复解析整盒坐标。
                check(info == check_log(folder, params, self.job.natom), "逐窗最小化记录与输出不符")
                self.min_metrics.update(info, receipt_sha256=previous)
                start = folder / "restart.rst7"
                continue
            start = folder / "restart.rst7"
            check(
                info["steps"] == phase.steps and (not phase.production or info["mbar_blocks"] > 0),
                f"已登记的步数或 MBAR 块无效 {folder}",
            )
            segments.append(
                dict(
                    name=phase.name,
                    directory=str(folder.relative_to(self.path)),
                    mdout=str((folder / "mdout").relative_to(self.path)),
                    trajectory=str((folder / "trajectory.nc").relative_to(self.path)),
                    start_ps=phase.end_ps - phase.steps * self.job.cfg["dynamics"]["dt_ps"],
                    end_ps=phase.end_ps,
                    receipt_sha256=previous,
                    **info,
                )
            )
        if index.exists():
            check(not missing, f"已有分析索引但缺少分段 {index}")
        if not missing:
            data = {
                "method": "FEP",
                "estimator": "MBAR",
                "edgembar": amber_target(self.job, self.rep),
                "energy_unit": "kcal/mol",
                "lambda_states": self.job.grid,
                "temperature_K": self.job.cfg["dynamics"]["temperature_K"],
                "pressure_bar": self.job.cfg["dynamics"]["pressure_bar"],
                "dt_ps": self.job.cfg["dynamics"]["dt_ps"],
                "task": self.job.plan.identity,
                "clambda": self.label,
                "replica": self.rep,
                "source": self.job.key,
                "probe": self.proof,
                "minimization_sha256": self.min_metrics["receipt_sha256"],
                "production": segments[1:],
            }
            if binary is not None:
                self.current()
                publish(index, encoded(data))
            if index.exists():
                check(read(index) == data, f"生产段索引与实际记录不一致 {index}")
        return segments, index.exists()


def neighbor_summary(item, segments):
    """合并分段统计，保留抽样方向。这些量是能量差的描述统计，不作为 ΔG。"""
    grid = item.job.grid
    index = grid.index(item.label)
    fields = {}
    for direction, i in (("lower", index - 1), ("upper", index + 1)):
        state = grid[i] if 0 <= i < len(grid) else ""
        fields[direction + "_lambda"] = state
        values = [
            (s["mbar_blocks"], s["neighbor_delta_kcal_mol"][state])
            for s in segments
            if state and s["mbar_blocks"]
        ]
        n = sum(x for x, _ in values)
        mean = sum(x * v["mean"] for x, v in values) / n if n else None
        sd = (
            (sum(x * (v["sd"] ** 2 + (v["mean"] - mean) ** 2) for x, v in values) / n) ** 0.5
            if n
            else None
        )
        fields[direction + "_dU_mean"] = mean
        fields[direction + "_dU_sd"] = sd
    return fields


def status_row(item, segments, complete, error=""):
    reviews = sorted({s["review"] for s in segments} - {""})
    if complete:
        status = "REVIEW" if reviews else "COMPLETE"
    else:
        status = "PENDING" if item.proof else "NEEDS_VALIDATION"
    if error:
        status = "FAIL"
    ions = [r for s in segments for r in s["ions"]]
    return dict(
        **item.job.plan.identity,
        replica=item.rep,
        clambda=item.label,
        status=status,
        last_phase=segments[-1]["name"] if segments else ("min" if item.min_metrics else ""),
        min_steps=item.min_metrics.get("steps", ""),
        min_rms=item.min_metrics.get("rms", ""),
        min_gmax=item.min_metrics.get("gmax", ""),
        min_converged=item.min_metrics.get("converged", ""),
        mbar_blocks=sum(x["mbar_blocks"] for x in segments),
        **neighbor_summary(item, segments),
        min_solute_A=min((r["min_solute_A"] for r in ions), default=""),
        contact_observations=sum(r["contacts"] for r in ions),
        wall_observations=sum(r["wall_frames"] for r in ions),
        review_codes="|".join(reviews),
        directory=str(item.path.relative_to(item.job.dest)),
        error=error,
    )


def windows(jobs, selections, args):
    running = args.mode == "run"
    binary, version = engine.executable() if running else (None, None)
    rows = {j.key: [] for j in jobs}
    pending = []
    for job in jobs:
        proof = verified_probe(job, version)
        check(not running or proof, f"{job.key} 需先 --validate 通过端点和离子测试")
        for rep, label in selections[job.key]:
            item = Window(job, rep, label, proof)
            segments, complete = item.inspect()
            row = status_row(item, segments, complete)
            rows[job.key].append(row)
            if running and not complete:
                pending.append((item, row))
    if running:

        def work(pair, gpu):
            item, row = pair
            try:
                segments, complete = item.inspect(binary, gpu)
                row.update(status_row(item, segments, complete))
            except RUN_ERRORS as exc:
                error = f"{type(exc).__name__} {exc}"
                print(f"FAIL {item.path} {error}", flush=True)
                try:
                    segments, _ = item.inspect()
                    row.update(status_row(item, segments, False, error))
                except RUN_ERRORS:
                    row.update(status="FAIL", error=error)

        engine.scheduled(pending, args, work)
    ok = True
    for job in jobs:
        batch = rows[job.key]
        if running:
            subset = args.lambdas or args.replica
            suffix = "_" + fingerprint(selections[job.key])[:12] if subset else ""
            table(job.dest / f"window_status{suffix}.csv", batch)
        for row in batch:
            print(
                f"{job.key} {row['directory']} {row['status']} {row['last_phase']} MBAR={row['mbar_blocks']}"
            )
            if row["status"] in ("REVIEW", "FAIL"):
                ok = False
    return ok
