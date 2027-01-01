"""实际调用 Amber 做端点探针，仅在 --validate 时加载。所有新文件都留在第 11 步。
物理投影与独立参考逐原子比较，再在真实 FEP 拓扑上检验溶剂响应、离子去耦和约束。
没有有效的 PASS 记录，任何生产窗口都不得启动。"""

import csv
import tempfile
from pathlib import Path

import numpy as np
from amber_io import SOLVENT, read_restart
from fep_common import digest
from parmed.amber import AmberParm, Rst7

from hybrid_topology import config as hybrid
from hybrid_topology import sidechains, solvent_sites, water_apply
from hybrid_topology.assembly import combine, reference_b, slice_structure
from hybrid_topology.build import load_physical
from hybrid_topology.geometry import Box
from hybrid_topology.plan import metadata
from hybrid_topology.validation import compare_topologies

from . import engine, inputs, relaxation
from .config import check
from .handoff import read
from .logs import matrix_error, probe_values
from .restraints import test_positions, wall_value
from .storage import attempt, encoded, publish, seal


def movement_errors(base, moved, index, v):
    """比较两个未施加 DISANG 的构象，检查两区势能和这个离子的三维受力。"""
    before, f0 = base
    after, f1 = moved
    check(before.shape == after.shape, "移动前后能量项数量不一致")
    delta = float(np.max(np.abs(before - after)))
    force = float(max(np.linalg.norm(f0[index]), np.linalg.norm(f1[index])))
    check(
        delta <= v["energy_tolerance_kcal_mol"] and force <= v["ion_force_tolerance_kcal_mol_A"],
        f"λ=1 离子 {index + 1} 仍有残余作用，ΔU={delta:g}，|F|={force:g}",
    )
    return {"max_abs_delta_kcal_mol": delta, "max_force_kcal_mol_A": force}


def restraint_errors(off, on, index, expected, v):
    """比较同坐标开关约束前后的差，独立验证平底、入墙和周期平移。"""
    energy, force = expected
    check(off[0].shape == on[0].shape, "约束对照能量项数量不一致")
    de = float(np.max(np.abs((on[0] - off[0]) - energy)))
    df = float(np.linalg.norm(on[1][index] - off[1][index] - force))
    check(
        de <= v["energy_tolerance_kcal_mol"] and df <= v["force_tolerance_kcal_mol_A"],
        f"离子 {index + 1} 的约束能或力错误，ΔE={de:g}，ΔF={df:g}，检查 nmropt 和周期像",
    )
    return {"expected_energy": energy, "energy_error": de, "force_error": df}


class Probes:
    def __init__(self, job, binary, gpu, folder, scratch):
        self.job, self.binary, self.gpu = job, binary, gpu
        self.folder, self.scratch = folder, scratch
        initial = read_restart(job.initial)
        self.xyz = np.asarray(initial.coordinates).reshape(-1, 3)
        self.box = Box(initial.box)
        self.v = job.cfg["validation"]
        self.values = {}

    def point(self, name, label, xyz, *, top=None, wall=False, matrix=False):
        work = self.folder / name
        work.mkdir()
        start = self.scratch / (name + ".rst7")
        state = Rst7(natom=len(xyz), title=name, time=0.0)
        state.coordinates, state.box = xyz, self.box.values
        state.write(str(start), netcdf=False)
        mdin = inputs.probe(self.job, label, wall=wall, physical=top is not None, matrix=matrix)
        forces = self.scratch / (name + ".nc")
        engine.execute(
            self.job,
            self.binary,
            self.gpu,
            work,
            mdin,
            top or self.job.topology,
            start,
            wall,
            forces=forces,
            restart=self.scratch / (name + "_out.rst7"),
        )
        energy, force, vector = probe_values(
            work, len(xyz), forces, self.job.grid if matrix else (), label
        )
        self.values[name] = {
            "lambda": label,
            "physical": top is not None,
            "wall": wall,
            "epot": energy.tolist(),
            "input_sha256": digest(start),
        }
        if matrix:
            self.values[name]["mbar_kcal_mol"] = vector
        return energy, force

    def physical(self, k, ref, system, mapping, base, moved=()):
        """去掉非活动原子的投影与独立参考同坐标比较。保留 B 的真实蛋白和 A 的剩余溶剂。"""
        label = f"{k:.4f}"
        prefix = f"lambda{k}"
        q, _ = compare_topologies(system, ref, mapping, hybrid.load()["charge_tolerance_e"])
        indices = np.asarray(sorted(mapping))
        order = np.array([mapping[i] for i in indices])
        proj = combine(
            [slice_structure(system, indices.tolist(), self.xyz[indices])], self.box.values
        )
        projection = self.scratch / (prefix + "_projection.prmtop")
        original = self.scratch / (prefix + "_reference.prmtop")
        proj.write_parm(str(projection))
        ref.write_parm(str(original))
        ordered = np.empty_like(self.xyz[indices])
        ordered[order] = self.xyz[indices]
        pe, pf = self.point(prefix + "_projection", label, self.xyz[indices], top=projection)
        re, rf = self.point(prefix + "_reference", label, ordered, top=original)
        check(len(pe) == len(re) == 1, "物理参考的势能输出不唯一")
        de = float(abs(pe[0] - re[0]))
        df = float(np.max(np.linalg.norm(pf - rf[order], axis=1)))
        etol, ftol = self.v["energy_tolerance_kcal_mol"], self.v["force_tolerance_kcal_mol_A"]
        check(de <= etol and df <= ftol, f"λ={k} 物理投影与独立参考不符，ΔE={de:g}，maxΔF={df:g}")

        # Dummy 仍有内部能和连接项，直接相减总势能会混入它们。验证同一颗邻近水的位移响应。
        waters = [r for r in system.residues if r.name == "WAT"]
        check(
            waters and len(waters) == sum(r.name == "WAT" for r in ref.residues),
            "TIP3P 参考水数量不一致",
        )
        mask = self.job.masks["atom_indices_1_based"]
        # 离子可排在第一颗水之前。按整个浴的起点比较，避免漏掉这部分活动离子。
        solute = next(r.atoms[0].idx for r in system.residues if r.name.upper() in SOLVENT)
        targets = [i - 1 for i in mask[f"scmask{k + 1}"] if i - 1 < solute]
        check(targets, f"λ={k} 缺少用于水响应测试的溶质软核原子")
        target = targets[0]
        oxygen = np.array([r.atoms[0].idx for r in waters])
        nearest = np.linalg.norm(
            self.box.delta(self.xyz[oxygen] - self.xyz[target]), axis=1
        ).argmin()
        water = [a.idx for a in waters[nearest].atoms]
        changed, changed_ref = self.xyz.copy(), ordered.copy()
        changed[water] += [0.13, 0.07, -0.09]
        changed_ref[[mapping[i] for i in water]] = changed[water]
        se, _ = self.point(prefix + "_water", label, changed)
        sr, _ = self.point(prefix + "_water_ref", label, changed_ref, top=original)
        check(se.shape == base[0].shape and len(se) in (1, 2), "炼金端点势能项数量异常")
        region = k if len(se) == 2 else 0
        response = float(abs(se[region] - base[0][region] - (sr[0] - re[0])))
        # 比较溶剂与活动软核原子，避开两端成对复制的公共骨架以及 Dummy 的成键边界。
        active = {i - 1 for i in mask[f"scmask{k + 1}"]}
        watch = np.array([i for i in indices if i >= solute or i in active])
        actual = float(
            np.max(np.linalg.norm(base[1][watch] - rf[[mapping[i] for i in watch]], axis=1))
        )
        check(
            response <= etol and actual <= ftol,
            f"λ={k} FEP 与参考的溶剂能量响应或受力不符，ΔΔE={response:g}，maxΔF={actual:g}",
        )
        # 已有力输出即可单独列出每颗移水的误差，无需再启动 PMEMD。
        relocated = {}
        for move in moved:
            ids = np.asarray(move["hybrid_atoms"]) - 1
            errors = np.linalg.norm(base[1][ids] - rf[[mapping[i] for i in ids]], axis=1)
            relocated[str(move["oxygen"])] = float(errors.max())
        return {
            "relocated_water_max_force_errors": relocated,
            "net_charge_e": float(q),
            "projection_energy_error": de,
            "projection_max_force_error": df,
            "water_count": len(waters),
            "water_atoms": [i + 1 for i in water],
            "water_response_error": response,
            "fep_compared_atoms": len(watch),
            "fep_max_force_error": actual,
        }

    def prepare_coordinates(self):
        """先从 A、B 与已批准决定回放，核对写盘起点，再允许执行任何 Amber 命令。"""
        cfg = hybrid.load()
        p = self.job.plan
        original = load_physical(p.a, metadata(p.a), cfg)
        mutant = load_physical(p.b, metadata(p.b), cfg)
        original, placed = sidechains.replay(
            p, original, mutant, cfg, self.job.source["sidechain_review"], materialize=True
        )
        original, salt_audit = solvent_sites.apply(
            original, mutant, placed, cfg, self.job.source["solvent_ion_review"], materialize=True
        )
        original, audit, _, _ = water_apply.apply(
            original, mutant, placed, cfg, self.job.source["water_review"]
        )
        solvent_sites.check_after_water(original, self.job.source["solvent_ion_review"], cfg)
        maps = [{}, {}]
        with (p.directory / "atom_mapping.csv").open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                index = int(row["hybrid_atom"]) - 1
                for k in (0, 1):
                    if value := row[f"lambda{k}_atom"]:
                        maps[k][index] = int(value) - 1
        inverse = {v: k for k, v in maps[0].items()}
        for move in salt_audit["moves"]:
            move["hybrid_atom"] = inverse[move["atom"] - 1] + 1
        check(
            salt_audit == read(p.directory / "solvent_ion_relocation.json"),
            "普通离子移位记录与独立回放不一致",
        )
        for move in audit["moves"]:
            move["hybrid_atoms"] = [inverse[i - 1] + 1 for i in move["source_atoms"]]
        check(audit == read(p.directory / "water_relocation.json"), "移水记录与独立回放不一致")
        check(
            np.allclose(self.box.values, original.box.values, atol=1e-6, rtol=0)
            and set(inverse) == set(range(len(original.xyz)))
            and np.allclose(
                self.xyz[list(maps[0])], original.xyz[list(maps[0].values())], atol=1e-6, rtol=0
            ),
            "第 10 步坐标与 A 端回放不符",
        )
        # B 的公共浴应来自同一批 A 水和保留离子，因此也核对 λ=1 的浴原子顺序。
        removed = {i["atom"] - 1 for i in self.job.ions}
        bath = [i for i in range(original.solute, len(original.xyz)) if i not in removed]
        target = np.concatenate((placed.xyz, original.xyz[bath]))
        check(
            set(maps[1].values()) == set(range(len(target)))
            and all(maps[1].get(inverse[i]) == j for j, i in enumerate(bath, mutant.solute))
            and np.allclose(
                self.xyz[list(maps[1])], target[list(maps[1].values())], atol=1e-6, rtol=0
            ),
            "第 10 步坐标与 B 投影或共享水盒不符",
        )
        original, report = relaxation.run(self, original, mutant, placed, maps, audit, cfg)
        self.references = original, mutant, placed, removed, maps, audit["moves"]
        return report

    def endpoints(self, base):
        cfg = hybrid.load()
        original, mutant, placed, removed, maps, moved = self.references
        system = AmberParm(str(self.job.topology))
        system.coordinates, system.box = self.xyz, self.box.values
        results = [self.physical(0, original.parm, system, maps[0], base[0], moved)]
        ref = reference_b(original, mutant, placed, removed)
        results.append(self.physical(1, ref, system, maps[1], base[1], moved))
        count = self.job.source["water_review"]["count"]
        check(all(r["water_count"] == count for r in results), "两端物理参考水数不一致")
        for lam in [0.5, *map(float, self.job.grid)]:
            q = (1 - lam) * results[0]["net_charge_e"] + lam * results[1]["net_charge_e"]
            check(abs(q) <= cfg["charge_tolerance_e"], f"λ={lam} 线性电荷插值不电中性")
        return results

    def check_ions(self, base):
        results = []
        for label, reference in base.items():
            flat = self.point(f"flat_{label}", label, self.xyz, wall=True)
            for ion in self.job.ions:
                atom = ion["hybrid_atom"]
                energy, force = wall_value(self.job, self.xyz, self.box, atom)
                check(energy == 0, "初始坐标不在平底区")
                restraint_errors(reference, flat, atom - 1, (energy, force), self.v)
        for ion in self.job.ions:
            atom = ion["hybrid_atom"]
            moved = self.xyz.copy()
            record = {
                "hybrid_atom": atom,
                "species": ion["species"],
                "original": self.xyz[atom - 1].tolist(),
                "moves": [],
                "wall": [],
            }
            for step, (kind, xyz) in enumerate(test_positions(self.job, self.xyz, self.box, atom)):
                moved[atom - 1] = xyz
                if kind == "move":
                    point = self.point(f"ion{atom}_move{step}", 1, moved)
                    row = movement_errors(base[1], point, atom - 1, self.v)
                    record["moves"].append({"position": xyz.tolist(), **row})
                    continue
                # 只移动这一颗离子，平移一个真实晶胞向量后再测，不能只看原盒内的结果。
                expected = wall_value(self.job, moved, self.box, atom)
                for lam in base:
                    for image in [0, 1] if lam == 1 else [0]:
                        moved[atom - 1] = xyz + image * self.box.matrix[0]
                        name = f"ion{atom}_wall{lam}_image{image}"
                        off = self.point(name + "_off", lam, moved)
                        on = self.point(name + "_on", lam, moved, wall=True)
                        if lam == 1:
                            movement_errors(base[1], off, atom - 1, self.v)
                        errors = restraint_errors(off, on, atom - 1, expected, self.v)
                        record["wall"].append(
                            dict(
                                position=moved[atom - 1].tolist(),
                                image=image,
                                clambda=lam,
                                **errors,
                            )
                        )
            check(
                len(record["moves"]) == len(self.v["move_distances_A"])
                and len(record["wall"]) == 4,
                "离子测试缺失",
            )
            results.append(record)
        return results


def validate(job, binary, gpu, binding):
    root = job.dest / "validation"
    work = attempt(root, "probes")
    print(f"  {job.key} 端点检查 {work}", flush=True)
    with tempfile.TemporaryDirectory(dir=work, prefix="scratch-") as temp:
        probes = Probes(job, binary, gpu, work, Path(temp))
        water = probes.prepare_coordinates()
        for label in (job.grid[0], job.grid[-1]):
            probes.point(f"matrix_{label}", label, probes.xyz, wall=bool(job.ions), matrix=True)
        discrepancy = matrix_error(job, probes.values)
        base = {k: probes.point(f"base_{k}", k, probes.xyz) for k in (0, 0.5, 1)}
        endpoints = probes.endpoints(base)
        ions = probes.check_ions(base) if job.ions else []
        check(
            inputs.required_probes(job) == probes.values.keys(),
            "未完成全部 FEP、物理端点和离子探针",
        )
        publish(
            work / "report.json",
            encoded(
                {
                    "endpoints": endpoints,
                    "water": water,
                    "ions": ions,
                    "probes": probes.values,
                    "matrix_max_error_kcal_mol": discrepancy,
                    "lambda_states": job.grid,
                }
            ),
        )
    job.unchanged()
    check(digest(binary) == binding["engine"]["sha256"], "验证时 PMEMD 已改变")
    files = [p for p in work.rglob("*") if p.is_file()]
    seal(
        root / "complete.json",
        binding,
        work,
        files,
        {"status": "PASS", "endpoints": 2, "coions": len(ions), "probes": len(probes.values)},
        gpu,
        before_publish=job.unchanged,
    )
