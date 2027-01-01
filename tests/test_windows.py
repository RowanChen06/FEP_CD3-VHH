"""第 11 步离线回归。临时目录、合成坐标和模拟输出，不调用任何 Amber 程序或 GPU。"""

import json
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "ADI-98218_seed_10086"), str(REPO), str(REPO / "tests")]

from fep_common import digest, write_csv

from window_sampling import (
    cli,
    config,
    handoff,
    inputs,
    logs,
    restraints,
    runner,
    storage,
)

try:
    import numpy as np
    from hybrid_toy import clear_solvent, confirmed_end, fixture
    from netCDF4 import Dataset
    from synthetic_nc import make_trajectory

    from hybrid_topology import assembly, geometry
    from hybrid_topology import config as hconfig
    from hybrid_topology.validation import clean_cross_endpoint_terms
    from window_sampling import relaxation, validation
except ImportError:
    HAVE_NUMERIC = False
else:
    HAVE_NUMERIC = True


def example(root, delta=1):
    cfg = config.load()
    cfg["windows"]["lambdas"] = [0, 0.5, 1]
    cfg["dynamics"].update(
        eq_steps=100, production_steps=200, segment_steps=100, ntwr=100, ntwx=50, ntpr=50
    )
    ions = [
        {
            "hybrid_atom": 8 + i,
            "atom": 4 + i,
            "species": "Na+" if delta > 0 else "Cl-",
            "charge_e": 1 if delta > 0 else -1,
        }
        for i in range(abs(delta))
    ]
    extra = [r["hybrid_atom"] for r in ions]
    group = {"timask1": [3, 4] + extra, "timask2": [5, 6], "scmask1": [4] + extra, "scmask2": [6]}
    masks = {key: "@" + ",".join(map(str, vals)) for key, vals in group.items()}
    masks["timask1"] = masks["timask1"].replace("@3,4", "@3-4")
    masks.update(
        lambda0="a", lambda1="b", matched_pairs_1_based=[[3, 5]], atom_indices_1_based=group
    )
    plan = SimpleNamespace(
        delta=delta, identity={"system": "VHH"}, edge=SimpleNamespace(a="a", b="b")
    )
    start = root / "upstream.rst7"
    start.write_text("immutable")
    return SimpleNamespace(
        plan=plan,
        ions=ions,
        anchors=[(1, 10.0), (2, 16.0)] if ions else [],
        heavy=[1, 2],
        key="toy/VHH",
        dest=root / "stage11",
        source={
            "test": True,
            "box": [50.0, 50.0, 50.0, 90.0, 90.0, 90.0],
            "local_residues": [1, 2],
            "water_review": dict(
                count=1, clearance="confirmed", source_id="synthetic", decisions=[]
            ),
        },
        natom=9,
        initial=start,
        topology=root / "unset",
        cfg=cfg,
        grid=config.labels(cfg, delta),
        unchanged=lambda: None,
        masks=masks,
        reviews=[],
    )


def min_region(number, row):
    # Amber 26 在两区各输出相同的全局梯度，但软核分项各自不同。
    return (
        f"| TI region  {number}\n\n\n\n"
        f"   NSTEP       ENERGY          RMS            GMAX         NAME    NUMBER\n{row}\n"
        f"  SC_EPtot = {number}.50\n"
    )


def min_pair(row):
    return min_region(1, row) + min_region(2, row)


def mock_min(job, folder, text, start):
    (folder / "mdin").write_text(text)
    if job.ions:
        (folder / "ions.RST").write_text(restraints.disang(job))
    (folder / "engine.log").write_text("mock")
    (folder / "mdout").write_text(
        min_pair("1 -10 3 10 O 1") + "FINAL RESULTS\n" + min_pair("10 -11 0.08 3 O 1")
    )
    (folder / "restart.rst7").write_bytes(start.read_bytes())


def sample_log(grid, bad="", probe=False):
    lines = [f"bar_intervall = {1 if probe else 50}"]
    for i in (1,) if probe else (50, 100):
        if i == 100:
            lines.extend(
                [
                    " A V E R A G E S   O V E R   50 S T E P S",
                    " NSTEP = 50",
                    " EPtot = 999",
                    " -----------",
                ]
            )
        if grid:
            lines.extend(
                [
                    "MBAR Energy analysis:",
                    *(f"Energy at {s} = {-25.0 + float(s)}" for s in grid),
                    " ------",
                ]
            )
        lines.extend([f" NSTEP = {i}  TIME(PS) = 0.000", " EPtot = -25.0"])
    lines += [bad, "  5. TIMINGS"]
    return "\n".join(lines)


def probe_records(job):
    probes = {name: {} for name in inputs.required_probes(job)}
    for label in (job.grid[0], job.grid[-1]):
        probes[f"matrix_{label}"] = {
            "lambda": label,
            "wall": bool(job.ions),
            "physical": False,
            "mbar_kcal_mol": [float(x) - float(label) for x in job.grid],
        }
    return probes


class Example(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.job = example(self.root)

    def test_dual_region_minimization(self):
        log = self.root / "mdout"
        (self.root / "engine.log").write_text("")
        for section, n, rms, gmax, atom, index in (
            ("relaxation", 1000, "2.2689E-01", "1.6864E+01", "NE2", 2190),
            ("relaxation", 1000, "4.4255E-01", "2.8181E+01", "CE1", 867),
            ("window_minimization", 500, "9.0D-02", "1.5", "O", 1),
        ):
            with self.subTest(section=section, atom=atom):
                end = min_pair(f"   {n}  -3.0291E+05  {rms}  {gmax}   {atom}  {index}")
                text = (
                    " TI region 1:  71062 atoms\n TI region 2:  71068 atoms\n"
                    + min_pair("1 -2.3504E+05 1.4373E+01 1.1601E+02 C 1")
                    + end
                    + "  FINAL RESULTS\n\n"
                    + end
                    + " 5. TIMINGS\n"
                )
                log.write_text(text)
                info = runner.check_log(self.root, self.job.cfg[section], 71090)
                self.assertEqual(info["steps"], n)
                self.assertEqual(info["rms"], float(rms.replace("D", "E")))
                self.assertEqual(info["converged"], n == 500)
                self.assertEqual(
                    (info["gmax"], info["gmax_name"], info["gmax_atom"]), (float(gmax), atom, index)
                )
                self.assertEqual(log.read_text(), text)

    def test_reject_broken_region_pairs(self):
        log = self.root / "mdout"
        (self.root / "engine.log").write_text("")
        start = min_pair("1 -10 3 10 O 1")
        marker = "FINAL RESULTS\n"
        row = "1000 -11 0.12 3 O 1"
        a, b = min_region(1, row), min_region(2, row)
        plain = a.split("\n", 1)[1]
        invalid = [
            start + marker + a,
            start + marker + b,
            start + marker + a + a,
            start + marker + b + a,
            start + marker + a + b + a + b,
            start + marker + plain + plain,
            start + marker + a + b + plain,
            start + a + marker + b + a + b,
            start + marker + a + b + "FATAL\n",
            start.replace("1 -10", "1 -12", 1) + marker + a + b,
            start + marker + a + b.replace(row, ""),
            start + marker + min_pair("1000 -11 NaN 3 O 1"),
            start + marker + min_pair("1000 -11 0.1 3 O 2"),
            start + marker + min_pair("100 -11 0.2 3 O 1"),
            start + marker + min_pair("1000 -9 0.1 3 O 1"),
        ]
        for column, replacement in enumerate(("999", "-12", "0.1", "4", "C", "2")):
            fields = row.split()
            fields[column] = replacement
            invalid.append(start + marker + a + min_region(2, " ".join(fields)))
        for i, text in enumerate(invalid):
            with self.subTest(case=i), self.assertRaises(ValueError):
                log.write_text(text)
                runner.check_log(self.root, self.job.cfg["relaxation"], 1)

    def test_shared_window_config(self):
        cfg = config.load()
        self.assertEqual(len(config.labels(cfg)), 16)
        self.assertEqual(
            [s.end_ps for s in inputs.phases(cfg)], [1000, 3000, 5000, 7000, 9000, 11000]
        )
        args = cli.parse("test", ["--all", "--prepare", "--lambda", "0.5000"])
        cfg["windows"]["charged_lambdas"] = [0, 0.5, 1]
        self.assertEqual(cli.choose(cfg, -2, args), [(1, "0.5000")])
        with self.assertRaises(ValueError):
            cli.choose(cfg, 0, args)

    def test_bad_config_stops(self):
        for orig, edit in (
            ("0.0667", "0.0000"),
            ("dt_ps = 0.001", "dt_ps = 0.002"),
            ("gti_nmropt = 0", "gti_nmropt = 1"),
            ('"ele,vdw"', '"ele"'),
            ("MBAR", "TI"),
            ("ntpr = 2000", "ntpr = 2222"),
            ("rk2 = 1.0", "rk2 = nan"),
        ):
            bad = self.root / "bad.toml"
            bad.write_text(config.CONFIG.read_text().replace(orig, edit))
            with self.subTest(change=edit), self.assertRaises(ValueError):
                config.load(bad)

    def test_charged_and_neutral_fep(self):
        for delta in (0, 1, -1, -2):
            job = example(self.root, delta)
            handoff.validate_masks(job.plan, job.masks, job.ions, job.natom)
            eq, first, second = list(inputs.phases(job.cfg))
            start = inputs.sample(job, 1, "0.5000", eq)
            production = inputs.sample(job, 1, "0.5000", first)
            self.assertIn("ifmbar=0", start)
            self.assertIn("irest=0, ntx=1", start)
            self.assertIn("irest=1, ntx=5", production)
            self.assertIn("ifmbar=1, mbar_states=3", production)
            self.assertIn("mbar_lambda=0.0000, 0.5000, 1.0000", production)
            for text in [start, production, inputs.probe(job, 1, wall=bool(delta))]:
                self.assertIn("icfe=1, ifsc=1", text)
                self.assertEqual("aces26=1" in text, bool(delta))
                self.assertEqual("gti_add_sc=1" in text, not delta)
                self.assertEqual("gti_bat_sc=1" in text, not delta)
                self.assertEqual("gti_nmropt=0" in text, bool(delta))
                self.assertEqual("DISANG=ions.RST" in text, bool(delta))
            self.assertNotIn("DISANG", inputs.probe(job, 1))
            self.assertEqual(restraints.disang(job).count("rk3=0.0"), abs(delta) * 2)
            if delta:
                self.assertIn("iat=8,2", restraints.disang(job))
                self.assertNotIn("iat=4,2", restraints.disang(job))
            self.assertNotEqual(
                inputs.seed(1, job.key, 1, 0, first.name),
                inputs.seed(1, job.key, 1, 0, second.name),
            )

    def test_minimization_grid_inputs_and_batch(self):
        for delta in (0, -1, 1):
            j = example(self.root, delta)
            for label in j.grid:
                text = inputs.minimize(j, label)
                self.assertIn("imin=1,", text)
                self.assertIn("ntmin=2,", text)
                self.assertIn("clambda=" + label + ",", text)
                self.assertIn("ifmbar=0,", text)
                self.assertIn("maxcyc=500, ncyc=500", text)
                self.assertNotIn("mbar_states=", text)
                self.assertEqual("DISANG=" in text, bool(delta))
                for phase in inputs.phases(j.cfg):
                    self.assertNotIn("restraintmask", inputs.sample(j, 1, label, phase))
            self.assertIn("maxcyc=1000, ncyc=1000", inputs.relax(j))
            self.assertNotIn("restraintmask='!:WAT',", inputs.relax(j))
            with self.assertRaises(ValueError):
                inputs.minimize(j, "0.1234")
        args = cli.parse("test", ["--all", "--batch", "independent", "--dry-run"])
        self.assertEqual(args.batch, "independent")

    def test_do_not_accept_wrong_coion_or_projection(self):
        j = self.job
        for field, bad in [("lambda0", "b"), ("timask1", "@3-4"), ("scmask2", "@4")]:
            with self.assertRaises(ValueError):
                handoff.validate_masks(j.plan, {**j.masks, field: bad}, j.ions, 9)
        j.ions[0]["hybrid_atom"] = 7
        with self.assertRaises(ValueError):
            handoff.validate_masks(j.plan, j.masks, j.ions, 9)

    def test_only_shared_ca_and_vhh_site_neighbors_are_anchors(self):
        j = self.job
        plan = j.plan
        plan.directory = self.root
        plan.a = SimpleNamespace(directory=lambda stage: self.root)
        plan.changes = [SimpleNamespace(position=105)]
        (self.root / "residue_map.csv").write_text(
            "amber_resseq,pdb_resseq,pdb_chain\n1,105,D\n2,104,H\n3,105,H\n4,106,H\n5,107,H\n"
        )
        (self.root / "atom_mapping.csv").write_text(
            "hybrid_residue,hybrid_atom,atom_name,hybrid_resname,role\n"
            "1,1,CA,GLU,shared\n2,2,CA,TYR,shared\n3,3,CA,GLU,a_paired\n"
            "3,4,OE1,GLU,a_softcore\n4,5,CA,SER,shared\n5,6,CA,TYR,shared\n"
            "5,7,1HB,TYR,shared\n6,8,CA,HIE,b_paired\n6,9,ND1,HIE,b_softcore\n"
            "7,10,O,WAT,shared\n8,11,Na+,Na+,a_coion\n"
        )
        masks = {"atom_indices_1_based": {"timask1": [3, 4, 11], "timask2": [8, 9]}}
        refs, heavy = handoff.anchors(plan, masks, j.cfg)
        self.assertEqual(refs, [(1, 10.0), (2, 16.0), (5, 16.0), (6, 10.0)])
        self.assertEqual(heavy, [1, 2, 3, 4, 5, 6, 8, 9])
        masks["atom_indices_1_based"]["timask1"] = [3, 4, 6]
        with self.assertRaisesRegex(ValueError, "共用 Cα"):
            handoff.anchors(plan, masks, j.cfg)

    def test_endpoint_matrix_requires_same_relative_energies(self):
        for delta in (0, 1, -2):
            job = example(self.root, delta)
            data = probe_records(job)
            self.assertEqual(logs.matrix_error(job, data), 0.0)
            self.assertIn(
                "ifmbar=1, mbar_states=3",
                inputs.probe(job, "1.0000", wall=bool(delta), matrix=True),
            )
            for values in ([0, 0, 0], [0, 0.5], [0, 1, 0.5], [0, 0.8, 1], [0, float("inf"), 1]):
                data["matrix_1.0000"]["mbar_kcal_mol"] = values
                with self.assertRaises(ValueError):
                    logs.matrix_error(job, data)

    def test_combined_window_summary_is_weighted_by_frames(self):
        j = self.job
        item = runner.Window(j, 1, "0.0000", "mock")
        stats = [
            {"mbar_blocks": n, "neighbor_delta_kcal_mol": {"0.5000": {"mean": x, "sd": 0.0}}}
            for n, x in ((1, 2.0), (3, 6.0))
        ]
        row = runner.neighbor_summary(item, stats)
        self.assertIsNone(row["lower_dU_mean"])
        self.assertEqual(row["upper_dU_mean"], 5.0)
        self.assertAlmostEqual(row["upper_dU_sd"], 3**0.5)

    def test_review_blocks_validation_before_gpu_work(self):
        self.job.reviews = ["MULTI_SITE"]
        args = cli.parse("test", ["--all", "--validate"])
        with (
            patch.object(runner.engine, "executable", return_value=("binary", {})),
            patch.object(runner.engine, "scheduled", side_effect=AssertionError),
            self.assertRaisesRegex(ValueError, "--accept-review MULTI_SITE"),
        ):
            runner.validate_selected([self.job], args)

    def test_ambertools_environment_direction_and_trial(self):
        j = self.job
        for system, environment in (("CD3-VHH", "target"), ("VHH", "reference")):
            j.plan.identity.update(system=system, transformation_id="step_2")
            self.assertEqual(
                runner.amber_target(j, 3),
                {
                    "environment": environment,
                    "stage": "step_2",
                    "trial": "rep_03",
                    "mode": "MBAR",
                    "temp_K": 300.0,
                },
            )

    def test_full_matrix_mandatory_no_derivatives_required(self):
        grid = self.job.grid
        path = self.root / "mdout"
        text = sample_log(grid)
        path.write_text(text)
        data = logs.log_values(path, 100, 50, grid, "0.5000")
        self.assertEqual(data["mbar_blocks"], 2)
        self.assertEqual(data["neighbor_delta_kcal_mol"]["0.0000"]["mean"], -0.5)
        for bad in [
            sample_log([], bad=" DV/DL = 12.3"),
            "clambda = 0.0000\n" + text,
            "mbar_states = 4\n" + text,
            text.replace("1.0000", "0.5000"),
            text.replace("-25.0", "NaN"),
            text.replace("TIMINGS", ""),
            text.replace("100 ", "95 "),
            text.replace("0.5000", "0.4500"),
            text.replace("intervall = 50", "intervall = 25"),
            text.replace("Energy at 0.5000", "X", 1),
        ]:
            path.write_text(bad)
            with self.assertRaises(ValueError):
                logs.log_values(path, 100, 50, grid, "0.5000")

    def test_mbar_blocks_match_actual_steps_including_repeated_regions(self):
        grid = self.job.grid
        path = self.root / "mdout"
        block = (
            "MBAR Energy analysis:\n"
            + "".join(f"Energy at {state} = {float(state) - 20}\n" for state in grid)
            + " ------\n"
        )
        first = " NSTEP = 50\n EPtot = -20.0\n"
        last = " NSTEP = 100\n EPtot = -20.0\n"

        def parse(text, header="bar_intervall = 50\n"):
            path.write_text(header + text + " 5. TIMINGS\n")
            return logs.log_values(path, 100, 50, grid, "0.0000")

        # 两个区域各打印一次同一 NSTEP，其间无额外能量块。
        for header in ("bar_intervall = 50\n", ""):
            self.assertEqual(parse(block + first * 2 + block + last * 2, header)["mbar_blocks"], 2)
            for bad in (
                block * 2 + first + last,
                first + block * 2 + last,
                block + first + block + first + last,
                block * 2 + last,
            ):
                with (
                    self.subTest(header=header, text=bad),
                    self.assertRaisesRegex(ValueError, "NSTEP"),
                ):
                    parse(bad, header)
        # 间隔不相同时，仍按每个日志步应累计的能量块数校验。
        self.assertEqual(parse(first + block + last, "bar_intervall = 100\n")["mbar_blocks"], 1)
        self.assertEqual(
            parse(block * 2 + first + block * 2 + last, "bar_intervall = 25\n")["mbar_blocks"], 4
        )
        with self.assertRaisesRegex(ValueError, "NSTEP"):
            parse(block + first + block * 3 + last, "bar_intervall = 25\n")

    def test_zero_cross_state_differences_rejected_only_for_whole_segment(self):
        path = self.root / "mdout"
        grid = self.job.grid
        text = sample_log(grid).replace("-24.5", "-25.0").replace("-24.0", "-25.0")
        first, second = text.split(" A V E R A G E S")
        # 两帧的总能量不同，但每个构象内三个 λ 给出的能量都一样。
        bad = first + " A V E R A G E S" + second.replace("-25.0", "-27.0")
        path.write_text(bad)
        with self.assertRaisesRegex(ValueError, "状态势能均相同"):
            logs.log_values(path, 100, 50, grid, "0.0000")
        # 只有中间状态的一帧出现差异也有效，不能仅比较首尾或只看第一帧。
        path.write_text(bad.replace("0.5000 = -27.0", "0.5000 = -26.9"))
        self.assertEqual(logs.log_values(path, 100, 50, grid, "0.0000")["mbar_blocks"], 2)

    def test_no_writes_on_wait_no_implicit_upstream_or_simulation(self):
        args = cli.parse("test", ["--all", "--prepare"])
        job = self.job
        job.plan.directory = self.root / "no_stage10"
        with (
            patch.object(handoff.records, "verify_endpoint", side_effect=AssertionError),
            patch("subprocess.run", side_effect=AssertionError),
            self.assertRaisesRegex(ValueError, "等待第 10 步"),
        ):
            handoff.verified_jobs([job.plan], job.cfg, {}, args)
        self.assertFalse(job.plan.directory.exists())
        self.assertFalse(job.dest.exists())

    def test_generated_input_reuse_and_rejection(self):
        j = self.job
        selected = [(1, "0.5000")]
        with patch("subprocess.run", side_effect=AssertionError):
            storage.confirm_inputs(j, selected, True)
            cfg = j.dest / "run_manifest.json"
            stamp = cfg.stat().st_mtime_ns
            storage.confirm_inputs(j, selected, True)
            self.assertEqual(stamp, cfg.stat().st_mtime_ns)
            storage.confirm_inputs(j, selected)
            self.assertEqual(j.initial.read_text(), "immutable")
            (j.dest / "ions.RST").write_text("tamper")
            with self.assertRaises(ValueError):
                storage.confirm_inputs(j, selected)
            with self.assertRaises(ValueError):
                storage.confirm_inputs(j, selected, True)

    def test_no_run_without_valid_probes(self):
        j = self.job
        args = cli.parse("test", ["--all", "--run"])
        with (
            patch.object(runner.engine, "executable", return_value=("binary", {})),
            patch.object(runner.engine, "scheduled", side_effect=AssertionError),
            self.assertRaisesRegex(ValueError, "--validate"),
        ):
            runner.windows([j], {j.key: [(1, "0.5000")]}, args)

    def test_symlink_to_step10_rejected(self):
        j = self.job
        j.dest.symlink_to(self.root, target_is_directory=True)
        with self.assertRaises(ValueError):
            storage.confirm_inputs(j, [(1, "0.0000")], True)
        self.assertFalse((self.root / "ions.RST").exists())


@unittest.skipUnless(HAVE_NUMERIC, "需要 NumPy、ParmEd 和 netCDF4")
class Synthetic(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.job = example(self.root, -2)
        self.box = geometry.Box([90.0, 90.0, 90.0, 109.471219, 109.471219, 109.471219])
        self.xyz = np.array(
            [
                [1, 2, 3],
                [3, 0, 0],
                [0, 0, 2],
                [0, 3, 0],
                [0, 4, 0],
                [0, 0, 5],
                [0, 0, 3],
                [24, 0, 0],
                [0, 24, 0],
            ],
            float,
        )

    def test_shell_edge_uses_both_relaxed_waters(self):
        # 重现两种跨壳水对的间距。拼回旧的第二颗水会制造碰撞。
        cfg, params = hconfig.load(), self.job.cfg["relaxation"]
        ids = np.arange(6).reshape(2, 3)
        for distance, mixed in [(2.840469, 2.173591), (2.829998, 2.240644)]:
            with self.subTest(initial=distance):
                xyz = np.array([[5.6, 0, 0], [5.6, 1, 0], [5.6, 0, 1]])
                original = np.vstack([xyz, xyz + [distance, 0, 0]])
                a = SimpleNamespace(
                    box=self.box, xyz=original.copy(), parm=SimpleNamespace(atoms=[])
                )
                local = relaxation.shell(
                    a, ids, dict(kept=[], moves=[]), params["shell_A"], [[0, 0, 0]]
                )
                np.testing.assert_array_equal(local, ids[:1])
                trial = original[ids] + [distance - mixed, 0, 0]
                trial[:, 1, 1] += 0.04
                restored, shift = relaxation.restore_rigid(self.box, original[ids], trial)
                self.assertAlmostEqual(shift, distance - mixed)
                a.xyz[local] = restored[:1]
                with self.assertRaisesRegex(ValueError, "水氧 1 与 4"):
                    relaxation.check_solvent(a, ids, cfg, params)
                a.xyz[ids] = restored
                np.testing.assert_allclose(a.xyz, original + [shift, 0, 0], atol=1e-10)
                nearest, pair = relaxation.check_solvent(a, ids, cfg, params)
                self.assertAlmostEqual(nearest, distance)
                self.assertEqual(pair, [1, 4])

    def test_periodic_water_search_matches_minimum_image(self):
        rng = np.random.default_rng(112)
        for box in (self.box, geometry.Box([9, 12, 16, 90, 90, 90])):
            xyz = rng.uniform(-1, 2, (72, 3)) @ box.matrix
            xyz[1] = xyz[0] + box.matrix[1] + [2.1, 0, 0]
            xyz[-1] = xyz[0] - box.matrix[2] + [0, 0, 1.8]
            indices = np.triu_indices(len(xyz), k=1)
            i, j = (x[indices[0] < 50] for x in indices)
            d2 = np.sum(box.delta(xyz[i] - xyz[j]) ** 2, axis=1)
            expected = {(u, v): d for u, v, d in zip(i, j, d2, strict=True) if d <= 3.6**2}
            found = {}
            for a, b, sq in relaxation._water_neighbors(box, xyz, 50, 3.6):
                for u, v, value in zip(a, b, sq, strict=True):
                    self.assertNotIn((u, v), found)
                    found[u, v] = value
            self.assertEqual(expected.keys(), found.keys())
            for key, value in expected.items():
                self.assertAlmostEqual(found[key], value)

    def test_bulk_water_guards_across_box(self):
        ids = np.arange(6).reshape(2, 3)
        first = np.array([[0, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
        cfg, params = hconfig.load(), self.job.cfg["relaxation"]
        self.assertEqual(params["oxygen_floor_A"], 2.3)
        a = SimpleNamespace(box=self.box, parm=SimpleNamespace(atoms=[]))
        a.xyz = np.vstack([first, first + self.box.matrix[1] + [2.299, 0, 0]])
        with self.assertRaisesRegex(ValueError, "水氧"):
            relaxation.check_solvent(a, ids, cfg, params)
        a.xyz[3:, 0] += 0.002
        self.assertAlmostEqual(relaxation.check_solvent(a, ids, cfg, params)[0], 2.301)
        a.xyz[4] = a.xyz[3] - [1.15, 0, 0]
        with self.assertRaisesRegex(ValueError, "氢短接触"):
            relaxation.check_solvent(a, ids, cfg, params)
        a.xyz[4] = a.xyz[3] + first[1]
        a.xyz = np.vstack([a.xyz, self.box.matrix[2] - [1.9, 0, 0]])
        a.parm.atoms = [SimpleNamespace(atomic_number=11)] * 7
        with self.assertRaisesRegex(ValueError, "蛋白或离子"):
            relaxation.check_solvent(a, ids, cfg, params)

    def test_single_ion_moves_and_periodic_restraint(self):
        j = self.job
        for atom in (8, 9):
            positions = list(restraints.test_positions(j, self.xyz, self.box, atom))
            self.assertEqual([x for x, _ in positions], ["move"] * 3 + ["wall"])
            moves = [np.linalg.norm(p - self.xyz[atom - 1]) for _, p in positions[:-1]]
            np.testing.assert_allclose(moves, j.cfg["validation"]["move_distances_A"])
            self.assertEqual(restraints.wall_value(j, self.xyz, self.box, atom)[0], 0)
            point = positions[-1][1]
            e, f = restraints.wall_at(j, self.xyz, self.box, point)
            ep, fp = restraints.wall_at(j, self.xyz, self.box, point + self.box.matrix[1])
            self.assertGreater(e, 0.9)
            self.assertAlmostEqual(e, ep)
            np.testing.assert_allclose(f, fp, atol=1e-8)
            h = 1e-4
            for dim, axis in enumerate(np.eye(3)):
                plus, minus = (
                    restraints.wall_at(j, self.xyz, self.box, point + sign * h * axis)[0]
                    for sign in (1, -1)
                )
                self.assertAlmostEqual(f[dim], -(plus - minus) / (2 * h), places=4)

    def test_probe_rejects_residual_force_or_energy_and_wrong_wall(self):
        v = self.job.cfg["validation"]
        base = (np.array([-55.0, -55.0]), np.zeros((9, 3)))
        validation.movement_errors(base, base, 7, v)
        f = base[1].copy()
        f[7, 0] = 0.02
        for wrong in [(base[0], f), (np.array([-55.0, -54.0]), base[1])]:
            with self.assertRaises(ValueError):
                validation.movement_errors(base, wrong, 7, v)
        with self.assertRaises(ValueError):
            validation.restraint_errors(base, base, 7, (1, np.ones(3)), v)

    def test_force_file_and_two_ions(self):
        (self.root / "mdout").write_text(sample_log([], probe=True))
        forces = self.root / "forces.nc"
        with Dataset(forces, "w") as nc:
            for key, n in (("frame", 1), ("atom", 9), ("spatial", 3)):
                nc.createDimension(key, n)
            nc.createVariable("forces", "f", ("frame", "atom", "spatial"))[:] = 0
        values, f, vector = logs.probe_values(self.root, 9, forces)
        self.assertIsNone(vector)
        self.assertEqual(values.tolist(), [-25.0])
        self.assertEqual(f.shape, (9, 3))
        with self.assertRaises(ValueError):
            logs.probe_values(self.root, 8, forces)
        (self.root / "mdout").write_text(sample_log(self.job.grid, probe=True))
        _, _, vector = logs.probe_values(self.root, 9, forces, self.job.grid, "0.0000")
        self.assertEqual(vector, [-25.0, -24.5, -24.0])
        probes = object.__new__(validation.Probes)
        probes.job, probes.xyz, probes.box = self.job, self.xyz, self.box
        probes.v = self.job.cfg["validation"]

        def model(name, lam, xyz, wall=False):
            f = np.zeros_like(xyz)
            e = 0
            for ion in self.job.ions:
                i = ion["hybrid_atom"]
                if wall:
                    value, force = restraints.wall_value(self.job, xyz, self.box, i)
                    f[i - 1] = force
                    e += value
            return np.array([e, e]), f

        base = {k: model("", k, self.xyz) for k in (0, 0.5, 1)}
        probes.point = model
        self.assertEqual(len(probes.check_ions(base)), 2)

    def test_projected_reference_and_active_force_check(self):
        # 纯内存玩具拓扑，所有“测量值”由测试桩给出，不运行第 10 步或 Amber。
        p, a, b = fixture(["ALA", "ASP", "ALA"], ["ALA", "HIE", "ALA"])
        placement = geometry.graft(a, b, p.changes, hconfig.load())
        ion = next(x.idx + 1 for x in a.parm.atoms if x.residue.name == "Na+")
        system, rows = assembly.assemble(a, b, placement, [{"atom": ion}])
        masks = assembly.make_masks(system, rows, p)
        clean_cross_endpoint_terms(system, masks)
        probes = object.__new__(validation.Probes)
        probes.xyz, probes.box, probes.scratch = system.coordinates, a.box, self.root
        probes.job = SimpleNamespace(masks=masks)
        probes.v = self.job.cfg["validation"]
        probes.point = lambda name, label, xyz, top=None: (np.zeros(1), np.zeros_like(xyz))
        for k, ref in enumerate([a.parm, assembly.reference_b(a, b, placement, {ion - 1})]):
            mapping = {
                r["hybrid_atom"] - 1: r[f"lambda{k}_atom"] - 1 for r in rows if r[f"lambda{k}_atom"]
            }
            base = (np.zeros(1), np.zeros_like(probes.xyz))
            result = probes.physical(k, ref, system, mapping, base)
            self.assertAlmostEqual(result["net_charge_e"], 0)
            self.assertGreater(result["fep_compared_atoms"], 0)

    def test_synthetic_validation_report_and_reuse(self):
        # 仅使用测试目录中的假分子。替代引擎根据解析约束表达式返回能量和力。
        # 此处验证探针调用、文件格式与完整性，不能用来证明 Amber 数值正确。
        j = example(self.root)
        p, a, b = fixture(["ALA", "ASP", "ALA"], ["ALA", "HIE", "ALA"])
        j.plan.a, j.plan.b, j.plan.changes, j.plan.directory = p.a, p.b, p.changes, self.root
        placed = geometry.graft(a, b, p.changes, hconfig.load())
        ion = next(x.idx + 1 for x in a.parm.atoms if x.residue.name == "Na+")
        system, rows = assembly.assemble(a, b, placed, [{"atom": ion}])
        j.masks = assembly.make_masks(system, rows, p)
        clean_cross_endpoint_terms(system, j.masks)
        j.natom = len(rows)
        j.topology = self.root / "toy.prmtop"
        system.write_parm(str(j.topology))
        state = validation.Rst7(natom=j.natom, title="toy", time=0)
        state.coordinates, state.box = system.coordinates, a.box.values
        state.write(str(j.initial), netcdf=False)
        write_csv(self.root / "atom_mapping.csv", rows)
        j.source["sidechain_review"] = confirmed_end(p, a, b, hconfig.load())
        j.source["solvent_ion_review"] = clear_solvent()
        _, salt_audit = validation.solvent_sites.apply(
            a, b, placed, hconfig.load(), j.source["solvent_ion_review"]
        )
        (self.root / "solvent_ion_relocation.json").write_text(json.dumps(salt_audit))
        j.source["local_residues"] = handoff.local_residues(
            self.root / "atom_mapping.csv",
            validation.read_restart(j.initial),
            j.cfg["relaxation"]["shell_A"],
            [],
        )
        self.assertEqual(j.source["local_residues"], [1, 2, 3, 4])
        _, audit, _, _ = validation.water_apply.apply(
            a, b, placed, hconfig.load(), j.source["water_review"]
        )
        (self.root / "water_relocation.json").write_text(json.dumps(audit))
        atom = next(r["hybrid_atom"] for r in rows if r["role"] == "a_coion")
        j.ions = [{"atom": ion, "hybrid_atom": atom, "species": "Na+", "charge_e": 1}]
        j.anchors = [
            (r["hybrid_atom"], 16.0)
            for r in rows
            if r["atom_name"] == "CA" and r["role"] == "shared"
        ]
        binary = self.root / "not-an-executable"
        binary.write_text("mock")
        version = {"sha256": digest(binary)}
        source = digest(j.topology), digest(j.initial)
        # 此水远离突变区，旧版会在写盘时丢弃其平移和旋转。
        oxygen = a.xyz[-3] + [0.25, 0.5, -0.125]
        rigid = oxygen + np.array([[0, 0, 0], [1, 0, 0], [0, -1, 0]])

        def fake_engine(
            job,
            exe,
            gpu,
            folder,
            text,
            top,
            start,
            wall,
            *,
            forces=None,
            restart=None,
            reference=None,
        ):
            if reference:
                self.assertEqual(start, reference)
                self.assertEqual(text, inputs.relax(job))
                mock_min(job, folder, text, start)
                trial = validation.Rst7.open(str(start))
                xyz = trial.coordinates.reshape(-1, 3).copy()
                xyz[-3:] = oxygen + [[0, 0, 0], [1.05, 0, 0], [0, -0.95, 0]]
                trial.coordinates = xyz
                trial.write(str(folder / "restart.rst7"), netcdf=False)
                return
            xyz = validation.Rst7.open(str(start)).coordinates.reshape(-1, 3)
            if folder.name.endswith(("_projection", "_reference")) or folder.name.startswith(
                "base_"
            ):
                np.testing.assert_allclose(xyz[-3:], rigid, atol=1e-7)
            f, e = np.zeros_like(xyz), 0.0
            if wall:
                e, f[atom - 1] = restraints.wall_value(job, xyz, a.box, atom)
            grid = job.grid if "ifmbar=1" in text else []
            output = sample_log(grid, probe=True).replace("EPtot = -25.0", f"EPtot = {e - 25.0}")
            (folder / "mdout").write_text(output)
            (folder / "mdin").write_text(text)
            with Dataset(forces, "w") as nc:
                for key, n in (("frame", 1), ("atom", len(xyz)), ("spatial", 3)):
                    nc.createDimension(key, n)
                nc.createVariable("forces", "f", ("frame", "atom", "spatial"))[:] = f

        with (
            patch("subprocess.run", side_effect=AssertionError),
            patch.object(validation.engine, "execute", side_effect=fake_engine),
            patch.object(validation, "metadata", return_value=None),
            patch.object(validation, "load_physical", side_effect=[a, b]),
            redirect_stdout(StringIO()),
        ):
            validation.validate(j, binary, "mock", runner.probe_binding(j, version))
            self.assertTrue(runner.verified_probe(j, version))
            self.assertEqual((digest(j.topology), digest(j.initial)), source)
            report_path = next((j.dest / "validation/attempts").glob("*/report.json"))
            report = json.loads(report_path.read_text())
            self.assertEqual(report["water"]["local_oxygen_A_1based"], [])
            self.assertEqual(report["water"]["relaxed_water_count"], 1)
            self.assertGreater(report["water"]["max_shift_A"], 0.5)
            self.assertEqual(len(report["probes"]), 27)
            self.assertEqual(report["matrix_max_error_kcal_mol"], 0.0)
            report_path.write_text("{}")
            with self.assertRaises(ValueError):
                runner.verified_probe(j, version)

    def test_fake_segment_chain_resume_and_tamper(self):
        j = self.job
        rep, label = 1, "0.5000"
        storage.confirm_inputs(j, [(rep, label)], True)
        version = {"sha256": digest(j.initial)}
        root = j.dest / "validation"
        work = storage.attempt(root, "probes")
        report = work / "report.json"
        joint = work / "relaxed.rst7"
        zeros = [0.0] * 27 + [50.0, 50.0, 50.0, 90.0, 90.0, 90.0]
        joint.write_text("Toy\n9 0.0\n" + "".join(f"{n:12.7f}" for n in zeros) + "\n")
        relax = work / "relax"
        relax.mkdir()
        mock_min(j, relax, inputs.relax(j), joint)
        water = dict(
            status="PASS",
            water_count=1,
            relaxed_water_count=1,
            nearby_min_oo_A=None,
            nearest_oxygen_A_1based=[],
            start_sha256=digest(joint),
            local_oxygen_A_1based=[7],
            local_residues=j.source["local_residues"],
            mobile_protein_atoms=2,
            protein_max_shift_A=0,
            protein_contacts=[],
            max_shift_A=0.0,
            residual_contacts=[],
        )
        water["minimization"] = runner.check_log(relax, j.cfg["relaxation"], j.natom)
        (work / "relaxation.json").write_text(json.dumps(water))
        probes = probe_records(j)
        wall = [{"clambda": k, "image": i} for k, i in [(0, 0), (0.5, 0), (1, 0), (1, 1)]]
        report.write_text(
            json.dumps(
                {
                    "probes": probes,
                    "matrix_max_error_kcal_mol": 0.0,
                    "lambda_states": j.grid,
                    "water": water,
                    "endpoints": [{"water_count": 1, "relocated_water_max_force_errors": {}}] * 2,
                    "ions": [{"hybrid_atom": k, "moves": [1, 2, 3], "wall": wall} for k in [8, 9]],
                }
            )
        )
        storage.seal(
            root / "complete.json",
            runner.probe_binding(j, version),
            work,
            [p for p in work.rglob("*") if p.is_file()],
            {"status": "PASS", "endpoints": 2, "coions": 2, "probes": len(probes)},
            "mock",
            before_publish=j.unchanged,
        )
        proof = runner.verified_probe(j, version)
        with self.assertRaises(ValueError):
            runner.verified_probe(j, {"sha256": "different"})
        item = runner.Window(j, rep, label, proof)
        phases = list(inputs.phases(j.cfg))
        calls = []

        interrupt = [True]

        def simulate(job, binary, gpu, folder, text, top, start, wall, *, reference=None):
            if reference:
                self.assertEqual(reference, joint)
                self.assertEqual(start, joint)
                self.assertEqual(text, inputs.minimize(job, label))
                self.assertFalse(calls)
                mock_min(job, folder, text, start)
                calls.append(folder)
                return
            if interrupt[0]:
                interrupt[0] = False
                raise RuntimeError("synthetic eq interruption")
            p = phases[len(calls) - 1]
            self.assertEqual(start, calls[-1] / "restart.rst7")
            calls.append(folder)
            (folder / "mdin").write_text(text)
            (folder / "ions.RST").write_text(restraints.disang(j))
            (folder / "mdout").write_text(sample_log(j.grid if p.production else []))
            values = [0.0] * 54 + [50.0, 50.0, 50.0, 90.0, 90.0, 90.0]
            data = "".join(f"{n:12.7f}" for n in values)
            (folder / "restart.rst7").write_text(f"Toy\n9 {p.end_ps}\n" + data + "\n")
            nc = folder / "trajectory.nc"
            make_trajectory(nc, 9, 2, p.end_ps, 0.05)
            with Dataset(nc, "a") as ds:
                ds.variables["coordinates"][:] = np.repeat(self.xyz[None, :, :], 2, axis=0)

        with (
            patch.object(runner.engine, "execute", side_effect=simulate),
            redirect_stdout(StringIO()),
        ):
            with self.assertRaisesRegex(RuntimeError, "eq interruption"):
                item.inspect(j.initial, "mock")
            self.assertEqual(len(calls), 1)
            first = digest(item.path / "min.complete.json")
            self.assertEqual(item.inspect(), ([], False))
            self.assertEqual(runner.status_row(item, [], False)["last_phase"], "min")
            records, complete = item.inspect(j.initial, "mock")
            self.assertEqual(first, digest(item.path / "min.complete.json"))
            self.assertTrue(complete)
            self.assertEqual(len(calls), 4)
            self.assertEqual([s["mbar_blocks"] for s in records], [0, 2, 2])
            self.assertEqual(len(records[1]["ions"]), 2)
            index = json.loads((item.path / "production_segments.json").read_text())
            self.assertEqual(first, index["minimization_sha256"])
            self.assertEqual(index["edgembar"]["environment"], "reference")
            self.assertEqual(index["edgembar"]["stage"], "direct")
            self.assertEqual([s["name"] for s in index["production"]], ["prod_001", "prod_002"])
            item.inspect(j.initial, "mock")
            self.assertEqual(len(calls), 4)
            # 即使其他窗口已有生产段，也不能借用其最小化重启。
            other = runner.Window(j, rep, "1.0000", proof)
            storage.confirm_inputs(j, [(rep, other.label)], True)
            self.assertEqual(other.start_coordinates(), joint)
            self.assertFalse((other.path / "min.complete.json").exists())
            self.assertEqual(other.inspect(), ([], False))
            (other.path / "min.complete.json").write_bytes(
                (item.path / "min.complete.json").read_bytes()
            )
            with self.assertRaises(ValueError):
                other.inspect()
            record = item.path / "min.complete.json"
            content = record.read_bytes()
            record.unlink()
            with self.assertRaisesRegex(ValueError, "重启链中断"):
                item.inspect(j.initial, "mock")
            self.assertEqual(len(calls), 4)
            record.write_bytes(content)
            (calls[0] / "restart.rst7").write_text("changed")
            with self.assertRaises(ValueError):
                item.inspect()
        self.assertEqual(j.initial.read_text(), "immutable")


if __name__ == "__main__":
    unittest.main()
