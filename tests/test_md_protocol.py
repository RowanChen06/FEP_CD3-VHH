"""只用内存中的最小拓扑和临时文件测试第 5–9 步，不启动 Amber、CPPTRAJ 或 GPU。"""

import hashlib
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from synthetic_nc import make_trajectory

REPO = Path(__file__).resolve().parents[1]
ADI = REPO / "ADI-98218_seed_10086"
sys.path[:0] = [str(ADI), str(REPO)]

import fep_common as common
from amber_io import Cell, Topology, load_build

from leap_build.config import CONFIG, load_config, matches_snapshot
from md_workflow import (
    compat,
    config,
    diagnostics,
    endpoints,
    engine,
    geometry,
    logs,
    reports,
    review,
)
from md_workflow.trajectory import check_trajectory


class Temporary(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory(prefix="FEP md fixture ")
        self.addCleanup(scratch.cleanup)
        self.tmp = Path(scratch.name)
        self.toml = self.tmp / "config" / CONFIG.name
        self.toml.parent.mkdir()
        shutil.copyfile(CONFIG, self.toml)

    def change(self, a, b):
        text = self.toml.read_text()
        self.assertIn(a, text)
        self.toml.write_text(text.replace(a, b, 1))


class Settings(Temporary):
    def test_rendering_and_times(self):
        p = config.rounds()
        self.assertEqual(tuple(p), common.LABELS[5])
        self.assertEqual(
            [(v["restraint_wt"], v["maxcyc"], v.get("ncyc"), v["drms"]) for v in p.values()],
            [
                (10.0, 5000, 1000, 0.01),
                (2.0, 5000, 500, 0.001),
                (2.0, 5000, None, 0.001),
                (2.0, 1000, 50, 0.001),
            ],
        )
        self.assertEqual([v["ntmin"] for v in p.values()], [1, 1, 2, 1])
        self.assertEqual(config.MIN_RESTART, "min4.rst7")
        for length in (118, 119, 127):
            for bound in (True, False):
                case = SimpleNamespace(
                    bound=bound, length=length, system="CD3-VHH" if bound else "VHH"
                )
                for name, params in p.items():
                    text = engine.md_input(engine.template(5, name), case, None, name, params)
                    self.assertIn(f"maxcyc = {params['maxcyc']}", text)
                    self.assertIn(f"ntmin = {params['ntmin']}", text)
                    self.assertIn(f"drms = {params['drms']}", text)
                    if name == "min3_sd":
                        self.assertIn("dx0 = 0.001,", text)
                        self.assertNotIn("ncyc", text)
                    elif name == "min4":
                        self.assertIn("ncyc = 50,", text)
                        self.assertIn("dx0 = 0.0001,", text)
                        self.assertIn("ntpr = 10,", text)
                        self.assertIn("ntwr = 1000,", text)
                    else:
                        self.assertIn(f"ncyc = {params['ncyc']}", text)
                        self.assertNotIn("dx0", text)
                    self.assertIn(f"restraint_wt = {params['restraint_wt']}", text)
                    mask = f":1-84,86-189,191-{190 + length}" if bound else f":1-{length}"
                    self.assertIn(mask + "@N,CA,C,O,OXT", text)
        recipes = config.dynamics()
        self.assertEqual([p["end_ps"] for p in recipes.values()], [200, 700, 1200, 2200])
        self.assertEqual([p["frames"] for p in recipes.values()], [40, 100, 100, 200])
        self.change("nstlim = 200000", "nstlim = 250000")
        self.assertEqual(config.dynamics(self.toml)["npt3"]["end_ps"], 2250)

    def test_build_snapshot_scope(self):
        snapshot = load_config()
        for key, new in [
            ("drms = 0.001", "drms = 0.003"),
            ("dx0 = 0.001", "dx0 = 0.002"),
            ("dx0 = 0.0001", "dx0 = 0.0002"),
            ("tail_points = 10", "tail_points = 5"),
            ("rms_review = 0.05", "rms_review = 0.01"),
            ("gmax_review = 5.0", "gmax_review = 2.0"),
            ("temperature_K = 300.0", "temperature_K = 302.0"),
            ("short_contact_angstrom = 2.4", "short_contact_angstrom = 2.1"),
        ]:
            self.change(key, new)
            self.assertTrue(matches_snapshot(CONFIG, snapshot.sha256, load_config(self.toml)))
        self.change("buffer_angstrom = 14.0", "buffer_angstrom = 15.0")
        self.assertFalse(matches_snapshot(CONFIG, snapshot.sha256, load_config(self.toml)))

    def test_saved_build_version_scope(self):
        for path in REPO.glob("*/4_build/**/build.complete.json"):
            with self.subTest(record=path.relative_to(REPO)):
                saved = json.loads(path.read_text())
                self.assertTrue(common.build_matches(saved, path.parent))
                saved["project_inputs"]["leap_build/config.py"] = "0" * 64
                self.assertFalse(common.build_matches(saved, path.parent))

    def test_existing_first_three_rounds_are_reusable_without_rewriting(self):
        """只读核对已存的三轮收据和输入正文，覆盖生产中再次进入 publish 时的指纹比较。"""
        settings = config.rounds()
        for case in common.cases(SimpleNamespace(design=["p246"], system="both"), 5):
            root = case.directory(5)
            source = engine.template(5, "min1")
            build = common.receipt(case, 4, "build")
            start = build.parent / "system.inpcrd"
            previous, coords = build, start
            for label in ("min1", "min", "min3_sd"):
                record = common.receipt(case, 5, label)
                original = common.stamp(record)
                inputs = [source, build.parent / "system.prmtop", build, coords, start, previous]
                hashes = {
                    p.relative_to(ADI).as_posix(): common.digest(p)
                    for p in (*inputs, *common.stage_code(5))
                }
                self.assertEqual(
                    common.verify(
                        case,
                        5,
                        label,
                        expected_inputs=hashes,
                        required_outputs=[f"{label}.rst7", f"{label}_metrics.json"],
                    ),
                    record,
                )
                actual = engine.md_input(source, case, None, label, settings[label])
                self.assertEqual(actual.encode("ascii"), (root / f"{label}.in").read_bytes())
                self.assertEqual(common.stamp(record), original)
                previous, coords = record, root / f"{label}.rst7"
                saved = json.loads(record.read_text())
                current = common.protocol_inputs(5, label)
                self.assertEqual(compat.legacy_inputs(saved, current, ADI), hashes)
                changed = dict(current, parameters={**current["parameters"], "drms": 0.05})
                self.assertIsNone(compat.legacy_inputs(saved, changed, ADI))
                self.assertIsNone(compat.legacy_inputs(dict(saved, label="min3"), current, ADI))
                self.assertIsNone(compat.legacy_inputs(dict(saved, label="min4"), current, ADI))
                if label != "min3_sd":
                    self.assertIsNone(
                        compat.legacy_inputs(dict(saved, label="min3_sd"), current, ADI)
                    )
                saved["inputs"]["5_constrained_minimization/min.in"] = "0" * 64
                self.assertIsNone(compat.legacy_inputs(saved, current, ADI))

    def test_previous_three_round_version_only_accepts_the_same_first_two_inputs(self):
        """用 e34c277 的脚本和模板摘要模拟旧版收据，不依赖某次试算的输出。"""
        case = common.cases(SimpleNamespace(design=["p246"], system="VHH"), 5)[0]
        prior_code = {
            "md_workflow/__init__.py": "7d466b0754dfe239bfb3baa9f1539b975c638a0e1fb5ce5fb447f6d02e5ba1e1",
            "md_workflow/config.py": "201919af52fe154feebca5798d6de2aadfac95cdd29fb070f2d4dc4547c118bb",
            "md_workflow/engine.py": "a8c202c8c85e7e89f6322bffdd3cdac353a8a6fc9defd995f9eb17d4edf60706",
            "md_workflow/logs.py": "41e093c7919184c1caa4437d650c3cd5653ecc5179e46db9c06397ea410fbcce",
        }
        prior_inputs = {
            f"{common.STAGES[5]}/min.in": "e480f36fcdf70bedf1b4235a6edc0f6ffa2dbf7f3cf06f3e7bac330d3cc01177",
            f"{common.STAGES[5]}/minimize.py": "a9bc44483a2135545946d53744d33c72d3022a7b4e7320ccee7900ef9884fd4d",
        }
        for label in ("min1", "min"):
            current = common.protocol_inputs(5, label)
            saved = json.loads(common.receipt(case, 5, label).read_text())
            saved["project_inputs"]["code"] = prior_code
            saved["inputs"].update(prior_inputs)
            self.assertIsNotNone(compat.legacy_inputs(saved, current, ADI))
            current["code"]["md_workflow/engine.py"] = "0" * 64
            self.assertIsNone(compat.legacy_inputs(saved, current, ADI))

    def test_min4_and_review_controls_do_not_change_the_first_three_rounds(self):
        original = config.rounds(self.toml)
        self.change("dx0 = 0.0001", "dx0 = 0.0002")
        self.change("ntpr = 10\n", "ntpr = 5\n")
        changed = config.rounds(self.toml)
        self.assertEqual([k for k in changed if changed[k] != original[k]], ["min4"])
        self.change("tail_points = 10", "tail_points = 4")
        self.assertEqual(config.review(self.toml)["tail_points"], 4)
        self.assertEqual(config.rounds(self.toml), changed)

    def test_archived_min3_logs_keep_their_original_step_limit(self):
        log = self.tmp / "min3.out"
        log.write_text(min_log(7500, "0.025"))
        record = {
            "stage": 5,
            "label": "min3",
            "outputs": {log.name: common.digest(log)},
            "project_inputs": {"parameters": {"maxcyc": 10000, "drms": 0.001}},
        }
        log.with_suffix(".complete.json").write_text(json.dumps(record))
        _, final = logs.minimum_records(log)
        self.assertEqual((int(final[0]), float(final[2]), float(final[3])), (7500, 0.025, 0.3))
        with self.assertRaisesRegex(ValueError, "无效的最小化步数"):
            logs.minimum_records(log, maxcyc=5000)
        log.write_text(min_log(7501, "0.025"))
        with self.assertRaisesRegex(ValueError, "历史最小化日志与完成记录不一致"):
            logs.minimum_records(log)

    def test_reject_bad_controls(self):
        for loader, src, dst in (
            (config.rounds, "maxcyc = 5000", "maxcyc = true"),
            (config.rounds, "ncyc = 1000", "ncyc = 5000"),
            (config.rounds, '"CA"', '"CB"'),
            (config.rounds, "drms = 0.01", "drms = nan"),
            (config.rounds, "restraint_wt = 10.0", "restraint_wt = 1.0"),
            (config.rounds, "dx0 = 0.001", "dx0 = 0"),
            (config.rounds, "ntmin = 1", "ntmin = 2"),
            (config.rounds, "ntmin = 2", "ntmin = 1"),
            (config.rounds, "ntmin = 2", "ntmin = 2\nncyc = 200"),
            (config.rounds, "[minimization.min3]", "[minimization.old]"),
            (config.rounds, "[minimization.min4]", "[minimization.other]"),
            (config.rounds, "dx0 = 0.0001", "dx0 = -0.001"),
            (config.rounds, "ncyc = 50 ", "ncyc = 1000 "),
            (config.rounds, "ntpr = 10\n", "ntpr = 1001\n"),
            (config.rounds, "ntwr = 1000", "ntwr = 0"),
            (
                config.rounds,
                "ntmin = 1\nrestraint_wt = 2.0\nmaxcyc = 1000",
                "ntmin = 2\nrestraint_wt = 2.0\nmaxcyc = 1000",
            ),
            (
                config.rounds,
                "restraint_wt = 2.0\nmaxcyc = 1000",
                "restraint_wt = 1.5\nmaxcyc = 1000",
            ),
            (config.review, "tail_points = 10", "tail_points = 1.5"),
            (config.review, "tail_points = 10", "tail_points = 0"),
            (config.review, "[1.80, 2.30]", "[2.30, 1.80]"),
            (config.review, "gmax_review = 5.0", "gmax_review = -1.0"),
            (config.review, "rms_review = 0.05", "rms_review = nan"),
            (config.dynamics, "dt_ps = 0.002", "dt_ps = 0.004"),
            (config.dynamics, "ramp_steps = 150000", "ramp_steps = 200000"),
            (config.dynamics, "[2.0, 0.5, 0.0]", "[2.0, 0.5, 1.0]"),
            (config.endpoint, "short_contact_angstrom = 2.4", "short_contact_angstrom = 5.0"),
        ):
            with self.subTest(src=src):
                shutil.copyfile(CONFIG, self.toml)
                self.change(src, dst)
                with self.assertRaises(ValueError):
                    loader(self.toml)


HEADER = "  NSTEP ENERGY RMS GMAX NAME NUMBER\n"


def min_log(step=2500, rms="1.0D-04"):
    return (
        HEADER
        + " 1 -110.0 4.1 8.0 N 1\n\n FINAL RESULTS\n\n"
        + HEADER
        + f" {step} -125.0 {rms} 0.3 N 1\n"
    )


class Diagnostics(Temporary):
    def test_p246_archived_logs_match_their_metrics_and_tail_counts(self):
        for case in common.cases(SimpleNamespace(design=["p246"], system="both"), 5):
            top, rows, _ = load_build(case)
            for label in ("min1", "min", "min3_sd"):
                params = config.rounds()[label]
                log = case.directory(5) / (label + ".out")
                points, warnings = logs.gradient_trace(log, params, top, rows)
                saved = logs.read_metrics(case, label)
                for key, value in logs.trace_metrics(points, warnings, params).items():
                    self.assertEqual(saved[key], value)
                self.assertEqual(warnings["linmin_restarts"], int(case.bound and label == "min"))
                self.assertFalse(warnings["repeated_linmin_failure"])
                if label == "min3_sd":
                    tail, freq = diagnostics.gradient_statistics(points, config.review())
                    self.assertEqual((len(points), tail["tail_count"]), (51, 10))
                    self.assertEqual(
                        (tail["tail_first_step"], tail["tail_last_step"]), (4100, 5000)
                    )
                    self.assertEqual(tail["tail_pass_count"], 4 if case.bound else 8)
                    self.assertEqual(sum(a["count"] for a in freq), len(points))
                    self.assertEqual(sum(a["tail_count"] for a in freq), 10)
                    if case.bound:
                        self.assertEqual(
                            (freq[0]["gmax_atom_index"], freq[0]["gmax_site"]), (4503, "H108.CZ3")
                        )
                        self.assertEqual((freq[0]["count"], freq[0]["tail_count"]), (15, 7))
                        self.assertAlmostEqual(tail["tail_rms_median"], 0.0327265)
                        self.assertAlmostEqual(tail["tail_gmax_median"], 5.3496)

    def test_unique_printed_steps_and_atom_identity(self):
        log = self.tmp / "min4.out"
        top = SimpleNamespace(
            atom_names=["O", "O", "O"],
            residue_names=["ALA", "GLY", "WAT"],
            residue_starts=[0, 1, 2, 3],
        )
        rows = [{"pdb_chain": chain, "pdb_resseq": "42"} for chain in ("E", "H")]
        params = config.rounds()["min4"]
        text = (
            HEADER
            + " 1 -10 1 6 O 1\n"
            + HEADER
            + " 10 -11 0.01 1 O 3\n"
            + HEADER
            + " 20 -12 0.02 3 O 2\n"
            + HEADER
            + " 30 -13 0.03 4 O 1\n"
            + "REPEATED LINMIN FAILURE\n FINAL RESULTS\n"
            + HEADER
            + " 30 -13 0.06 7 O 1\n"
        )
        log.write_text(text)
        log.with_suffix(".engine.log").write_text("RESTARTED DUE TO LINMIN FAILURE\n")
        points, warning = logs.gradient_trace(log, params, top, rows)
        self.assertTrue(warning["repeated_linmin_failure"])
        self.assertEqual(warning["linmin_restarts"], 1)
        self.assertEqual([p["step"] for p in points], [1, 10, 20, 30])
        cfg = dict(config.review(), tail_points=2)
        stats, freq = diagnostics.gradient_statistics(points, cfg)
        self.assertEqual([a["gmax_site"] for a in freq], ["E42.O", "H42.O", "WAT:3.O"])
        self.assertEqual([a["count"] for a in freq], [2, 1, 1])
        self.assertEqual([a["tail_count"] for a in freq], [1, 1, 0])
        self.assertEqual(stats["tail_top_ties"], 2)
        self.assertEqual(stats["tail_pass_fraction"], 0.5)
        self.assertAlmostEqual(stats["tail_rms_median"], 0.04)
        self.assertEqual(
            (stats["tail_gmax_min"], stats["tail_gmax_max"], stats["tail_gmax_std"]), (3, 7, 2)
        )
        self.assertEqual(
            logs.review_issues([logs.trace_metrics(points, warning, params)], cfg),
            ["min4_EARLY_STOP", "min4_LINMIN_FAILURE", "min4_RMS_ABOVE_LIMIT", "GMAX"],
        )
        for bad in (" 20 -12 0.02 3 N 2", " 20 -12 0.02 3 O 4", " 9 -12 0.02 3 O 2"):
            log.write_text(text.replace(" 20 -12 0.02 3 O 2", bad))
            with self.assertRaises(ValueError):
                logs.gradient_trace(log, params, top, rows)

    def test_min3_early_convergence_and_ceiling(self):
        log = self.tmp / "min3_sd.out"
        top = SimpleNamespace(atom_names=["N"], residue_names=["ALA"], residue_starts=[0, 1])
        params = config.rounds()["min3_sd"]
        log.write_text("FINAL RESULTS\n" + HEADER + " 1 -110.0 0.0001 0.2 N 1\n")
        data = logs.metrics(log, params, top, [])
        self.assertTrue(data["converged"])
        self.assertFalse(data["reached_limit"])
        self.assertEqual(data["issues"], [])
        self.assertEqual(data["first"], data["final"])
        log.write_text("FINAL RESULTS\n" + HEADER + " 1 -110.0 0.1 0.2 N 1\n")
        with self.assertRaises(ValueError):
            logs.metrics(log, params, top, [])
        log.write_text(min_log(5000, "0.0123"))
        self.assertEqual(int(logs.minimum_records(log)[1][0]), 5000)
        self.assertEqual(logs.metrics(log, params, top, [])["issues"], ["RMS_ABOVE_TARGET"])
        log.write_text(min_log(12, "0.0123"))
        early = logs.metrics(log, params, top, [])
        self.assertEqual(logs.review_issues([early], config.review()), ["min3_EARLY_STOP"])
        log.write_text(min_log(5001))
        with self.assertRaises(ValueError):
            logs.metrics(log, params, top, [])

    def test_final_gradient_limits_and_abnormal_stops_are_independent(self):
        cfg = config.review()
        self.assertEqual((cfg["rms_review"], cfg["gmax_review"]), (0.05, 5.0))
        for rms, gmax, expected in (
            (0.05, 5.0, []),
            (0.05001, 5.0, ["min3_RMS_ABOVE_LIMIT"]),
            (0.001, 5.001, ["GMAX"]),
            (0.051, 5.001, ["min3_RMS_ABOVE_LIMIT", "GMAX"]),
        ):
            with self.subTest(rms=rms, gmax=gmax):
                final = {"rms_gradient": rms, "gmax": gmax}
                data = {"round": "min3", "final": final, "issues": []}
                self.assertEqual(logs.review_issues([data], cfg), expected)
        data = {
            "round": "min3",
            "final": {"rms_gradient": 0.02, "gmax": 1.0},
            "issues": ["EARLY_STOP", "LINMIN_FAILURE", "ENERGY_INCREASE"],
        }
        self.assertEqual(logs.review_issues([data], cfg), ["min3_" + x for x in data["issues"]])

    def test_log_and_stop_reasons(self):
        log = self.tmp / "min.out"
        top = SimpleNamespace(atom_names=["N"], residue_names=["ALA"], residue_starts=[0, 1])
        for label, expected in (("min1", []), ("min", ["RMS_ABOVE_TARGET"])):
            log.write_text(min_log(5000, "2.0D-2"))
            values = logs.metrics(log, config.rounds()[label], top, [])
            self.assertEqual(values["issues"], expected)
            self.assertTrue(values["reached_limit"])
            self.assertFalse(values["converged"])
        for text in (
            min_log(5001),
            min_log(0),
            min_log(200, "NaN"),
            min_log(200, "********"),
            min_log() + "FATAL",
            min_log() + min_log(),
            HEADER + " 1 0 0 0 N 1\n",
            min_log().replace("N 1", "N 2"),
        ):
            log.write_text(text)
            with self.assertRaises(ValueError):
                logs.metrics(log, config.rounds()["min"], top, [])

    def test_distance_mapping_and_pbc(self):
        top = Topology(["N", "H", "O", "N"], ["ALA", "GLY"], [0, 2, 4], 2, [], 0)
        rows = [
            dict(pdb_chain="E", pdb_resseq="31", leap_resseq="115"),
            dict(pdb_chain="H", pdb_resseq="103", leap_resseq="314"),
        ]
        notices = [dict(code="CLOSE_CONTACT", message=".R<ALA 115>.A<H 2> and .R<GLY 314>.A<O 1>")]
        pairs = geometry.leap_pairs(top, rows, notices)
        self.assertEqual(pairs, [(1, 2)])
        cell = Cell((20, 20, 20, 90, 90, 90))
        frames = [
            (SimpleNamespace(coordinates=[0, 0, 0, 19.5, 0, 0, x, 0, 0, 0, 0, 0]), cell)
            for x in (0.5, 0.9, 0.95, 1.0, 1.2)
        ]
        result = geometry.pair_records(
            "LEAP", pairs, geometry.atom_map(top, rows), rows, frames, 1.5
        )[0]
        self.assertEqual((result["atom_1"], result["atom_2"]), ("E31.H", "H103.O"))
        self.assertEqual(result["min2_A"], "1.4500")
        self.assertEqual(result["min3_A"], "1.5000")
        self.assertEqual(
            (result["before_A"], result["after_A"], result["review_after"]), ("1.0000", "1.7000", 0)
        )
        for angle in (90, 109.471219):
            frame = (
                SimpleNamespace(coordinates=[19, 1, 0, 19, 0, 0, 1, 0, 0, 1, 0, 1]),
                Cell((20, 20, 20, angle, angle, angle)),
            )
            angles = geometry.ss_angles(frame, (0, 1, 2, 3))
            for v in angles:
                self.assertAlmostEqual(abs(v), 90)

    def test_cpptraj_evidence(self):
        path = self.tmp / "contacts"
        path.write_text("5\t Warning: Atoms 2139:SER_140@O and 3780:ARG_245@NH2 are close (1.49)\n")
        self.assertEqual(diagnostics.heavy_pairs([path]), [(2138, 3779)])
        path.write_text("6" + path.read_text()[1:])
        with self.assertRaises(ValueError):
            diagnostics.heavy_pairs([path])
        path.write_text("incomplete report")
        with self.assertRaises(ValueError):
            diagnostics.heavy_pairs([path])
        path.write_text("1 0\n2 0.1\n3 0.2\n4 0.25\n5 0.3\n")
        self.assertEqual(diagnostics.frame_values(path)[-1], [0.3])
        for text in (
            "1 0\n2 0.1\n3 0.2\n4 0.3\n",
            "1 0\n2 nan\n3 0.2\n4 0.3\n5 0.4\n",
            "1 0\n2 0\n3 0\n5 0\n6 0\n",
        ):
            path.write_text(text)
            with self.assertRaises(ValueError):
                diagnostics.frame_values(path)

    def test_trajectory_count_time_and_atoms(self):
        p = config.dynamics()["heat"]
        path = self.tmp / "test.nc"
        make_trajectory(path, 2, 40, 200, 5)
        self.assertEqual(check_trajectory(path, p, 2), 40)
        for shape in ((2, 39, 200, 5), (3, 40, 200, 5), (2, 40, 300, 5)):
            make_trajectory(path, *shape)
            with self.assertRaises(ValueError):
                check_trajectory(path, p, 2)


class Handoff(Temporary):
    """极小的内存拓扑与虚构数据。覆盖真实收据、文件交接、重试、校验及复核逻辑。"""

    def setUp(self):
        super().setUp()
        self.root = self.tmp / "new framework"
        self.root.mkdir()
        for name in ("leap_build", "md_workflow"):
            shutil.copytree(REPO / name, self.tmp / name)
        for pattern in ("*.py", "[4-9]_*/*.py", "[4-9]_*/*.in"):
            for source in ADI.glob(pattern):
                dest = self.root / source.relative_to(ADI)
                dest.parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(source, dest)
        (self.root / common.STAGES[3]).mkdir()
        shutil.copyfile(
            ADI / common.STAGES[3] / "review_his.py", self.root / common.STAGES[3] / "review_his.py"
        )
        self.start_patch(patch.object(common.his_review(), "approved_states", return_value={}))
        for module in (common, engine, diagnostics, endpoints, reports, review):
            self.start_patch(patch.object(module, "ROOT", self.root))
        common.stage_code.cache_clear()
        self.addCleanup(common.stage_code.cache_clear)
        seq = hashlib.sha256(b"CC").hexdigest()
        self.case = common.Case(
            dict(
                design_id="toy",
                parent_id="toy",
                h_sequence_sha256=seq,
                h_length="2",
                endpoint_subdir="toy/parent",
                mutations="",
                n_changes="0",
            ),
            {"sha256": seq},
            seq,
            "VHH",
        )
        self.top = Topology(
            ["N", "CA", "C", "O", "CB", "SG"] * 2 + ["O", "H1", "H2"],
            ["CYX", "CYX", "WAT"],
            [0, 6, 12, 15],
            2,
            [(2, 6, 1.33), (5, 11, 2.0)],
            0.0,
        )
        self.start_patch(patch("amber_io.read_topology", return_value=self.top))
        src = self.root / "toy.source"
        src.write_text("synthetic")
        with common.publish(
            self.case,
            4,
            "build",
            [src],
            ["simulation_config.toml", "system.prmtop", "system.inpcrd"],
        ) as work:
            shutil.copyfile(self.toml, work / "simulation_config.toml")
            (work / "system.prmtop").write_text("synthetic")
            (work / "system.inpcrd").write_text(self.coordinates())
            (work / "build_warnings.csv").write_text("code,message\n")
            (work / "initial_ions.csv").write_text("species,at_interface\n")
            common.write_csv(
                work / "residue_map.csv",
                [
                    dict(
                        pdb_chain="H",
                        pdb_resseq=str(k),
                        pdb_icode="",
                        resname="CYS",
                        amber_resname="CYX",
                        amber_resseq=k,
                        leap_resseq=k + 10,
                        disulfide_partner_pdb=f"H{3 - k}",
                    )
                    for k in (1, 2)
                ],
            )
        self.failing = ""
        self.high_gradient = False
        self.log_override = {}
        self.no_snapshot = ""
        self.calls = []
        self.args = SimpleNamespace(
            run=True,
            status=False,
            dry_run=False,
            device="GPU-a0",
            executable="mock",
            all=True,
            system="both",
        )
        self.start_patch(patch("subprocess.run", side_effect=self.fake))

    def start_patch(self, p):
        p.start()
        self.addCleanup(p.stop)

    def coordinates(self, time=None):
        values = [
            0,
            0,
            0,
            1,
            0,
            0,
            2,
            0,
            0,
            2,
            -1,
            0,
            1,
            2,
            0,
            1,
            1,
            0,
            3.33,
            0,
            0,
            4,
            0,
            0,
            5,
            0,
            0,
            5,
            -1,
            0,
            3,
            1,
            1,
            3,
            1,
            0,
            8,
            8,
            8,
            9,
            8,
            8,
            8,
            9,
            8,
        ]
        if time is not None:
            values.extend([0.0] * 45)
        values.extend([40, 40, 40, 90, 90, 90])
        header = f"mock\n15 {time if time is not None else ''}\n"
        return (
            header
            + "".join(
                f"{x:12.7f}" + ("\n" if (i + 1) % 6 == 0 else "") for i, x in enumerate(values)
            )
            + "\n"
        )

    def fake(self, cmd, cwd, stdout, **kwargs):
        self.assertEqual(cmd[0], "mock")
        name = Path(cmd[cmd.index("-i") + 1]).stem
        self.calls.append(name)
        stdout.write("fixture only\n")
        if name == self.failing:
            return SimpleNamespace(returncode=1)
        if name == "check":
            frames = [
                line.split()[1]
                for line in (cwd / "check.in").read_text().splitlines()
                if line.startswith("trajin ")
            ]
            self.assertEqual(
                frames, ["before.inpcrd", "min1.rst7", "min.rst7", "min3_sd.rst7", "min4.rst7"]
            )
            for frame in frames:
                self.assertTrue((cwd / frame).is_file())
            (cwd / "backbone_rmsd.dat").write_text(
                "#Frame Backbone\n1 0\n2 0.1\n3 0.15\n4 0.18\n5 0.2\n"
            )
            (cwd / "solute_short_contacts.txt").write_text("")
            return SimpleNamespace(returncode=0)
        opts = dict(zip(cmd[2::2], cmd[3::2], strict=True))
        self.assertEqual(kwargs["env"]["CUDA_VISIBLE_DEVICES"], "GPU-a0")
        self.assertEqual(
            opts["-c"],
            dict(
                min1="system.inpcrd",
                min="min1.rst7",
                min3_sd="min.rst7",
                min4="min3_sd.rst7",
                heat="min4.rst7",
                npt1="heat.rst7",
                npt2="npt1.rst7",
                npt3="npt2.rst7",
            )[name],
        )
        self.assertTrue((cwd / opts["-c"]).is_file())
        if name != self.no_snapshot:
            (cwd / opts["-inf"]).write_text("fixture")
        if name in config.ROUNDS:
            self.assertEqual(opts["-ref"], "system.inpcrd")
            log = self.log_override.get(name, min_log(500 if name == "min4" else 2500))
            if self.high_gradient and name == "min4":
                log = log.replace("0.3 N 1", "5.1 N 1")
            restart = self.coordinates()
        else:
            self.assertEqual(opts.get("-ref"), "min4.rst7" if name != "npt3" else None)
            p = config.dynamics()[name]
            log = f"NSTEP = {p['nstlim']}\n"
            restart = self.coordinates(p["end_ps"])
            make_trajectory(cwd / opts["-x"], 15, p["frames"], p["end_ps"], p["dt_ps"] * p["ntwx"])
        (cwd / opts["-o"]).write_text(log)
        (cwd / opts["-r"]).write_text(restart)
        return SimpleNamespace(returncode=0)

    def segment(self, stage):
        engine.prepare(stage, self.args)
        ret = engine.run_stage(stage, self.case, self.args)
        reports.simulation_summary(stage, [self.case], {("toy", "VHH"): ret}, self.args)
        self.assertTrue(common.already_done(self.case, stage))

    def inspect(self):
        diagnostics.prepare(self.args)
        ret = diagnostics.check(self.case, self.args)
        review.check_summary([self.case], {("toy", "VHH"): ret}, self.args)
        self.assertTrue(common.already_done(self.case, 6))
        return ret["status"]

    def test_min4_is_required_even_after_early_success_and_can_resume(self):
        old_summary = self.root / common.STAGES[5] / "min_summary.csv"
        old_summary.write_text("old two-round summary\n")
        self.log_override["min3_sd"] = min_log(100, "0.0001")
        self.failing = "min4"
        with self.assertRaisesRegex(ValueError, "Amber"):
            self.segment(5)
        self.assertEqual(self.calls, ["min1", "min", "min3_sd", "min4"])
        self.assertFalse(common.already_done(self.case, 5))
        self.assertTrue(logs.read_metrics(self.case, "min")["converged"])
        with self.assertRaises(FileNotFoundError):
            self.inspect()
        with self.assertRaises(FileNotFoundError):
            self.segment(7)
        stages = [self.case.directory(4), self.case.directory(5)]
        saved = {f: common.stamp(f) for folder in stages for f in folder.iterdir() if f.is_file()}
        self.failing = ""
        self.log_override["min4"] = "FINAL RESULTS\n" + HEADER + " 1 -125.0 0.0001 0.3 N 1\n"
        self.no_snapshot = "min4"
        self.segment(5)
        self.assertEqual(self.calls, ["min1", "min", "min3_sd", "min4", "min4"])
        self.assertIn("steps=1/1000 converged=True", reports.minimum_status(self.case))
        self.assertTrue(all(common.stamp(f) == stamp for f, stamp in saved.items()))
        self.assertEqual(old_summary.read_text(), "old two-round summary\n")
        self.assertTrue(common.already_done(self.case, 5))
        self.assertEqual(self.inspect(), "PASS")
        summary = json.loads((self.case.directory(6) / "check_summary.json").read_text())
        self.assertEqual(summary["min3_steps"], 100)
        self.assertEqual(summary["min4_steps"], 1)
        self.assertEqual(summary["tail_count"], 1)
        self.assertEqual(summary["tail_rms_std"], "")
        self.assertEqual(summary["tail_top_count"], 1)
        self.assertTrue(summary["min4_converged"])
        self.assertEqual(summary["backbone_rmsd_A"], 0.2)
        record = json.loads(common.receipt(self.case, 6, "check").read_text())
        for file in (
            "min4.complete.json",
            "min4.rst7",
            "min3_sd.rst7",
            "min.rst7",
            "min1.rst7",
            "min4.out",
            "min.engine.log",
        ):
            self.assertIn(
                (self.case.directory(5) / file).relative_to(self.root).as_posix(), record["inputs"]
            )
        self.change("dx0 = 0.001", "dx0 = 0.002")
        self.assertTrue(common.already_done(self.case, 4))
        common.verify(self.case, 5, "min")
        with self.assertRaisesRegex(ValueError, "min3"):
            self.segment(7)
        self.assertNotIn("heat", self.calls)

    def test_min2_limit_is_history_but_line_search_warning_needs_review(self):
        self.log_override["min"] = min_log(5000, "0.06085") + "RESTARTED DUE TO LINMIN FAILURE\n"
        self.segment(5)
        self.assertEqual(self.inspect(), "REVIEW")
        summary = common.read_csv(self.root / common.MIN_CHECK_DIR / "min_check_summary.csv")[0]
        self.assertEqual(summary["review_codes"], "min2_LINMIN_FAILURE")
        self.assertEqual(summary["heat_gate"], "REVIEW")
        self.assertEqual(float(summary["min2_rms"]), 0.06085)
        self.assertEqual(float(summary["min3_rms"]), 0.0001)
        self.assertEqual(float(summary["min4_rms"]), 0.0001)
        tails = common.read_csv(self.case.directory(6) / "gradient_tail.csv")
        self.assertEqual([r["prefix"] for r in tails], ["min1", "min", "min3_sd", "min4"])
        self.assertEqual(tails[1]["linmin_restarts"], "1")
        self.assertEqual(tails[1]["repeated_linmin_failure"], "False")
        log = (self.case.directory(6) / "min_log.tsv").read_text()
        self.assertIn("RMS_ABOVE_TARGET", log)
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)

    def test_original_min3_results_and_approvals_are_isolated(self):
        fifth = self.case.directory(5)
        sixth = self.root / common.STAGES[6]
        old = sixth / "VHH/toy/parent"
        old.mkdir(parents=True)
        prior = sixth / "min3_sd/VHH/toy/parent"
        prior.mkdir(parents=True)
        fifth.mkdir(parents=True)
        files = [
            fifth / "min3.complete.json",
            fifth / "min3.rst7",
            fifth / "min3_metrics.json",
            fifth / "min3.out",
            self.root / common.STAGES[5] / "min_summary_min3_sd.csv",
            prior / "check.complete.json",
            prior / "check_summary.json",
            sixth / "min3_sd/min_review.csv",
            sixth / "min3_sd/min_check_summary.csv",
            self.root / common.STAGES[5] / "min_summary_3rounds.csv",
            old / "check.complete.json",
            old / "check_summary.json",
            sixth / "min_review.csv",
            sixth / "min_check_summary.csv",
        ]
        for file in files:
            file.write_text("archived, do not read or replace\n")
        original = {f: common.stamp(f) for f in files}
        self.assertFalse(common.already_done(self.case, 5))
        self.assertFalse(common.already_done(self.case, 6))
        self.high_gradient = True
        self.segment(5)
        with self.assertRaises(FileNotFoundError):
            self.segment(7)
        self.assertEqual(self.inspect(), "REVIEW")
        self.assertEqual(self.calls, ["min1", "min", "min3_sd", "min4", "check"])
        self.assertTrue((sixth / "min4/min_review.csv").is_file())
        self.assertTrue((sixth / "min4/VHH/toy/parent/check.complete.json").is_file())
        self.assertEqual(original, {f: common.stamp(f) for f in files})

    def test_only_last_gradient_controls_review(self):
        self.log_override["min3_sd"] = min_log(5000, "0.055729").replace("0.3 N 1", "8.3049 N 1")
        self.log_override["min"] = min_log(5000, "0.062494").replace("0.3 N 1", "2.46 N 1")
        self.segment(5)
        self.assertEqual(self.inspect(), "PASS")
        self.segment(7)
        heat = json.loads(common.receipt(self.case, 7, "heat").read_text())
        self.assertIn(
            (self.case.directory(5) / "min4.rst7").relative_to(self.root).as_posix(), heat["inputs"]
        )
        (self.case.directory(5) / "min4.rst7").write_text("incomplete\n")
        with self.assertRaisesRegex(ValueError, "Changed outputs"):
            common.already_done(self.case, 7)

    def test_heat_cannot_use_a_stale_final_restart_or_incomplete_diagnostics(self):
        self.segment(5)
        self.assertEqual(self.inspect(), "PASS")
        record = common.receipt(self.case, 6, "check")
        saved = json.loads(record.read_text())
        for group, file, reason in (
            (
                "inputs",
                (self.case.directory(5) / "min4.rst7").relative_to(self.root).as_posix(),
                "前序坐标",
            ),
            ("outputs", "gradient_tail.csv", "梯度复核产物"),
            ("outputs", "gmax_frequency.csv", "梯度复核产物"),
        ):
            altered = {**saved, group: dict(saved[group])}
            del altered[group][file]
            record.write_text(json.dumps(altered))
            with self.assertRaisesRegex(ValueError, reason):
                self.segment(7)
        summary = self.case.directory(6) / "check_summary.json"
        data = json.loads(summary.read_text())
        summary.write_text(json.dumps(dict(data, final_restart="min3_sd.rst7")))
        saved["outputs"][summary.name] = common.digest(summary)
        record.write_text(json.dumps(saved))
        with self.assertRaisesRegex(ValueError, "min4.rst7"):
            self.segment(7)
        self.assertNotIn("heat", self.calls)

    def test_favorable_tail_does_not_hide_failed_last_point_or_line_search(self):
        log = "".join(HEADER + f" {step} -120 0.01 1 N 1\n" for step in (1, 10, 20))
        log += "REPEATED LINMIN FAILURE\nFINAL RESULTS\n" + HEADER + " 20 -120 0.02 5.1 N 1\n"
        self.log_override["min4"] = log
        self.segment(5)
        self.assertEqual(self.inspect(), "REVIEW")
        folder = self.case.directory(6)
        data = json.loads((folder / "check_summary.json").read_text())
        self.assertEqual(data["tail_count"], 3)
        self.assertEqual(data["tail_pass_count"], 2)
        self.assertEqual(data["tail_gmax_median"], 1)
        self.assertEqual(data["review_codes"], "min4_EARLY_STOP|min4_LINMIN_FAILURE|GMAX")
        self.assertEqual(
            common.read_csv(folder / "gradient_tail.csv")[-1]["repeated_linmin_failure"], "True"
        )
        freq = common.read_csv(folder / "gmax_frequency.csv")
        self.assertEqual([r["prefix"] for r in freq], ["min1", "min", "min3_sd", "min4"])
        self.assertEqual((freq[-1]["count"], freq[-1]["tail_count"]), ("3", "3"))
        details = (folder / "min_log.tsv").read_text().splitlines()
        self.assertEqual(sum(line.startswith("min4\t") for line in details), 3)
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)
        self.assertNotIn("heat", self.calls)

    def test_min4_within_review_limits_can_pass_without_drms_convergence(self):
        self.log_override["min4"] = min_log(1000, "0.05").replace("0.3 N 1", "5.0 N 1")
        self.segment(5)
        rows = common.read_csv(self.root / common.STAGES[5] / "min_summary_min4.csv")
        self.assertEqual([r["segment"] for r in rows], ["min1", "min2", "min3", "min4"])
        self.assertEqual(rows[-1]["start"], "min3_sd.rst7")
        self.assertEqual(rows[-1]["reference"], "system.inpcrd")
        self.assertEqual(rows[-1]["restart"], "min4.rst7")
        self.assertEqual(rows[-2]["ntmin"], "2")
        self.assertEqual(rows[-2]["ncyc"], "")
        self.assertEqual(rows[-1]["ntmin"], "1")
        self.assertEqual(rows[-1]["ncyc"], "50")
        self.assertEqual(rows[-1]["dx0"], "0.0001")
        self.assertEqual(rows[-1]["ntpr"], "10")
        self.assertEqual(rows[-1]["converged"], "False")
        self.assertEqual(rows[-1]["reached_limit"], "True")
        self.assertEqual(rows[-1]["issues"], "RMS_ABOVE_TARGET")
        self.assertEqual(rows[-1]["review_codes"], "")
        self.assertIn("review_codes=-", reports.minimum_status(self.case))
        self.assertEqual(self.inspect(), "PASS")
        summary = common.read_csv(self.root / common.MIN_CHECK_DIR / "min_check_summary.csv")[0]
        self.assertEqual(summary["final_restart"], "min4.rst7")
        self.assertEqual(summary["min4_converged"], "False")
        self.assertEqual((summary["rms_review"], summary["gmax_review"]), ("0.05", "5.0"))
        self.assertEqual(summary["heat_gate"], "PASS")
        self.change("rms_review = 0.05", "rms_review = 0.04")
        self.assertTrue(common.already_done(self.case, 5))
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            common.already_done(self.case, 6)

    def test_min4_above_acceptance_limit_needs_review(self):
        self.log_override["min4"] = min_log(1000, "0.051")
        self.segment(5)
        self.assertIn("review_codes=min4_RMS_ABOVE_LIMIT", reports.minimum_status(self.case))
        self.assertEqual(self.inspect(), "REVIEW")
        path = self.root / common.MIN_CHECK_DIR / "min_review.csv"
        self.assertEqual(common.read_csv(path)[0]["review_codes"], "min4_RMS_ABOVE_LIMIT")
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)

    def test_interrupt_resume_and_scoped_invalidation(self):
        self.failing = "min"
        with self.assertRaisesRegex(ValueError, "Amber"):
            self.segment(5)
        self.assertFalse(common.already_done(self.case, 5))
        reports.simulation_summary(
            5, [self.case], {("toy", "VHH"): dict(status="FAIL", error="min failed")}, self.args
        )
        rows = common.read_csv(self.root / common.STAGES[5] / "min_summary_min4.csv")
        self.assertEqual([r["status"] for r in rows], ["DONE", "FAIL", "NOT_RUN", "NOT_RUN"])
        self.assertTrue(rows[0]["energy_final"])
        self.assertEqual([r["error"] for r in rows], ["", "min failed", "", ""])
        first = common.receipt(self.case, 5, "min1")
        stamp = common.stamp(first)
        self.failing = ""
        self.segment(5)
        self.assertEqual(self.calls, ["min1", "min", "min", "min3_sd", "min4"])
        self.assertEqual(stamp, common.stamp(first))
        self.assertEqual(self.inspect(), "PASS")
        self.change("gmax_review = 5.0", "gmax_review = 0.5")
        self.assertTrue(common.already_done(self.case, 5))
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            common.already_done(self.case, 6)
        self.change("drms = 0.001", "drms = 0.002")
        common.verify(self.case, 5, "min1")
        with self.assertRaisesRegex(ValueError, "第 5 步"):
            common.already_done(self.case, 5)
        self.assertTrue(common.already_done(self.case, 4))
        self.change("salt_molarity = 0.154", "salt_molarity = 0.1")
        with self.assertRaisesRegex(ValueError, "第 4 步"):
            common.verify(self.case, 5, "min1")

    def test_failed_middle_npt_reports_each_segment(self):
        self.segment(5)
        self.inspect()
        self.segment(7)
        self.failing = "npt2"
        with self.assertRaisesRegex(ValueError, "Amber"):
            self.segment(8)

        def results(**outcome):
            reports.simulation_summary(8, [self.case], {("toy", "VHH"): outcome}, self.args)
            return common.read_csv(self.root / common.STAGES[8] / "npt_summary.csv")

        rows = results(status="FAIL", error="npt2 failed")
        self.assertEqual([r["status"] for r in rows], ["DONE", "FAIL", "NOT_RUN"])
        self.assertEqual([r["error"] for r in rows], ["", "npt2 failed", ""])
        self.assertEqual(int(rows[0]["frames"]), self.args.settings["npt1"]["frames"])
        self.failing = ""
        self.segment(8)
        self.assertEqual(
            [r["status"] for r in results(status="DONE", existing_segments=("npt1",))],
            ["SKIP", "DONE", "DONE"],
        )
        (self.case.directory(8) / "npt1.nc").write_bytes(b"bad")
        rows = results(status="FAIL", error="damaged")
        self.assertEqual([r["status"] for r in rows], ["FAIL", "NOT_RUN", "NOT_RUN"])

    def test_review_and_heating_chain(self):
        self.high_gradient = True
        self.segment(5)
        self.assertEqual(self.inspect(), "REVIEW")
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)
        self.assertEqual(self.calls, ["min1", "min", "min3_sd", "min4", "check"])
        path = self.root / common.MIN_CHECK_DIR / "min_review.csv"
        rows = common.read_csv(path)
        self.assertEqual(rows[0]["review_codes"], "GMAX")
        rows[0]["decision"] = "APPROVE"
        common.write_csv(path, rows)
        self.assertEqual(review.disposition(self.case), "REVIEW")
        rows[0]["reason"] = "synthetic fixture"
        common.write_csv(path, rows)
        self.assertEqual(self.inspect(), "APPROVED")
        self.assertEqual(common.read_csv(path), rows)
        self.segment(7)
        self.segment(8)
        self.assertEqual(
            self.calls, ["min1", "min", "min3_sd", "min4", "check", "heat", "npt1", "npt2", "npt3"]
        )
        endpoints.prepare(self.args)
        self.assertEqual(endpoints.check(self.case, self.args)["status"], "PASS")
        self.args.status = True
        endpoint = self.case.directory(9) / "endpoint_check.csv"
        stamp = common.stamp(endpoint)
        self.assertEqual(endpoints.check(self.case, self.args)["status"], "PASS")
        self.assertEqual(stamp, common.stamp(endpoint))
        rows[0]["check_sha256"] = "0" * 64
        common.write_csv(path, rows)
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            common.already_done(self.case, 8)
        self.assertEqual(endpoints.check(self.case, self.args)["status"], "FAIL")
        self.assertEqual(stamp, common.stamp(endpoint))

    def test_incomplete_or_stale_receipts(self):
        self.segment(5)
        record = common.receipt(self.case, 5, "min1")
        record.rename(record.with_suffix(".old"))
        with self.assertRaises(FileNotFoundError):
            common.already_done(self.case, 5)
        record.with_suffix(".old").rename(record)
        script = self.tmp / "md_workflow/logs.py"
        script.write_text(script.read_text() + "\n# changed\n")
        with self.assertRaisesRegex(ValueError, "第 5 步"):
            common.already_done(self.case, 5)
        self.assertTrue(common.already_done(self.case, 4))
