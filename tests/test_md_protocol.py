"""用固定回归样本和临时文件测试第 5–9 步，不启动 Amber、CPPTRAJ 或 GPU。"""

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
MIN_SAMPLES = REPO / "tests/fixtures/p246_minimization"
sys.path[:0] = [str(ADI), str(REPO)]

import fep_common as common
from amber_io import Cell, Topology, load_build

from leap_build.config import CONFIG, load_config, matches_snapshot
from md_workflow import (
    bonds,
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
            ],
        )
        self.assertEqual([v["ntmin"] for v in p.values()], [1, 1])
        self.assertEqual(config.MIN_RESTART, "min2.rst7")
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
            ("native_contact_fraction_min = 0.70", "native_contact_fraction_min = 0.80"),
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

    def test_minimization_samples_are_intact_and_match_current_inputs(self):
        """只读原始两轮的输入、日志、指标和完成记录，独立于活动目录中的重算。"""
        entries = (MIN_SAMPLES / "SHA256SUMS").read_text().splitlines()
        expected = {
            f"{system}/{label}{suffix}"
            for system in ("CD3-VHH", "VHH")
            for label in ("min1", "min")
            for suffix in (".in", ".out", ".complete.json", "_metrics.json")
        }
        self.assertCountEqual((line.split("  ")[1] for line in entries), expected)
        for line in entries:
            sha, path = line.split("  ")
            self.assertEqual(common.digest(MIN_SAMPLES / path), sha)
        settings = config.rounds()
        for case in common.cases(SimpleNamespace(design=["p246"], system="both"), 5):
            folder = MIN_SAMPLES / case.system
            for name, archived in (("min1", "min1"), ("min2", "min")):
                actual = engine.md_input(engine.template(5, name), case, None, name, settings[name])
                self.assertEqual(actual.encode("ascii"), (folder / f"{archived}.in").read_bytes())
                saved = json.loads((folder / f"{archived}.complete.json").read_text())
                self.assertEqual(saved["project_inputs"]["parameters"], settings[name])
            self.assertEqual(case.directory(6).relative_to(ADI).parts[:2], ("6_min_check", "min2"))

    def test_reject_legacy_files_and_orphans_in_the_active_directory(self):
        for filename in ("min.rst7", "min3_sd.complete.json", "min4.out", "min1_metrics.json"):
            with self.subTest(filename=filename):
                path = self.tmp / filename
                path.write_text("preserve")
                with self.assertRaisesRegex(ValueError, "归档"):
                    compat.check_layout(self.tmp)
                self.assertEqual(path.read_text(), "preserve")
                path.unlink()
        (self.tmp / "min2.out").write_text("partial")
        with self.assertRaisesRegex(ValueError, "完成记录"):
            compat.check_layout(self.tmp)

    def test_min2_and_review_controls_are_independent(self):
        original = config.rounds(self.toml)
        self.change("ncyc = 500", "ncyc = 200")
        changed = config.rounds(self.toml)
        self.assertEqual([k for k in changed if changed[k] != original[k]], ["min2"])
        self.change("gmax_priority = 10.0", "gmax_priority = 12.0")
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
            (config.rounds, "ntmin = 1", "ntmin = 2"),
            (config.rounds, "[minimization.min2]", "[minimization.min3]"),
            (config.rounds, "[min_check]", "[minimization.min4]\nntmin = 1\n[min_check]"),
            (config.rounds, "ncyc = 500", "ncyc = 5000"),
            (config.rounds, "ntpr = 100 ", "ntpr = 5001 "),
            (config.rounds, "ntwr = 5000", "ntwr = 0"),
            (config.review, "rms_priority = 0.10", "rms_priority = 0.05"),
            (config.review, "gmax_priority = 10.0", "gmax_priority = 4.0"),
            (config.review, "native_contact_fraction_min = 0.70", "native_contact_fraction_min = 1.1"),
            (config.review, "water_contact_min_angstrom = 2.0", "water_contact_min_angstrom = 0"),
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
            folder = MIN_SAMPLES / case.system
            for label, prefix in (("min1", "min1"), ("min2", "min")):
                params = config.rounds()[label]
                log = folder / (prefix + ".out")
                points, warnings = logs.gradient_trace(log, params, top, rows)
                saved = json.loads((folder / (prefix + "_metrics.json")).read_text())
                for key, value in logs.trace_metrics(points, warnings, params).items():
                    self.assertEqual(saved[key], value)
                self.assertEqual(warnings["linmin_restarts"], int(case.bound and label == "min2"))
                self.assertFalse(warnings["repeated_linmin_failure"])
                if label == "min2":
                    tail, freq = diagnostics.gradient_statistics(points, config.review())
                    self.assertEqual((len(points), tail["tail_count"]), (51, 10))
                    self.assertEqual((tail["tail_first_step"], tail["tail_last_step"]), (4100, 5000))
                    self.assertEqual(tail["tail_pass_count"], 4 if case.bound else 5)
                    self.assertEqual(sum(a["count"] for a in freq), len(points))
                    self.assertEqual(sum(a["tail_count"] for a in freq), 10)
                    if case.bound:
                        self.assertEqual(
                            (freq[0]["gmax_atom_index"], freq[0]["gmax_site"]), (1942, "E63.CG")
                        )
                        self.assertEqual(freq[0]["tail_count"], 4)
                        self.assertEqual(tail["tail_gmax_peak_site"], "E23.CG")
                        self.assertAlmostEqual(tail["tail_rms_median"], 0.050522)
                        self.assertAlmostEqual(tail["tail_gmax_median"], 3.8104)

    def test_unique_printed_steps_and_atom_identity(self):
        log = self.tmp / "min2.out"
        top = SimpleNamespace(
            atom_names=["O", "O", "O"],
            residue_names=["ALA", "GLY", "WAT"],
            residue_starts=[0, 1, 2, 3],
        )
        rows = [{"pdb_chain": chain, "pdb_resseq": "42"} for chain in ("E", "H")]
        params = config.rounds()["min2"]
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
            ["min2_EARLY_STOP", "min2_REPEATED_LINMIN_FAILURE", "min2_RMS_ABOVE_LIMIT", "GMAX"],
        )
        for bad in (" 20 -12 0.02 3 N 2", " 20 -12 0.02 3 O 4", " 9 -12 0.02 3 O 2"):
            log.write_text(text.replace(" 20 -12 0.02 3 O 2", bad))
            with self.assertRaises(ValueError):
                logs.gradient_trace(log, params, top, rows)

    def test_min2_early_convergence_and_ceiling(self):
        log = self.tmp / "min2.out"
        top = SimpleNamespace(atom_names=["N"], residue_names=["ALA"], residue_starts=[0, 1])
        params = config.rounds()["min2"]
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
        self.assertEqual(logs.review_issues([early], config.review()), ["min2_EARLY_STOP"])
        log.write_text(min_log(5001))
        with self.assertRaises(ValueError):
            logs.metrics(log, params, top, [])

    def test_final_gradient_limits_and_abnormal_stops_are_independent(self):
        cfg = config.review()
        self.assertEqual((cfg["rms_review"], cfg["gmax_review"]), (0.05, 5.0))
        for rms, gmax, expected in (
            (0.05, 5.0, []),
            (0.05001, 5.0, ["min2_RMS_ABOVE_LIMIT"]),
            (0.001, 5.001, ["GMAX"]),
            (0.051, 5.001, ["min2_RMS_ABOVE_LIMIT", "GMAX"]),
        ):
            with self.subTest(rms=rms, gmax=gmax):
                final = {"rms_gradient": rms, "gmax": gmax}
                data = {"round": "min2", "final": final, "issues": []}
                self.assertEqual(logs.review_issues([data], cfg), expected)
        data = {
            "round": "min2",
            "final": {"rms_gradient": 0.02, "gmax": 1.0},
            "issues": ["EARLY_STOP", "LINMIN_FAILURE", "ENERGY_INCREASE"],
        }
        self.assertEqual(logs.review_issues([data], cfg), ["min2_" + x for x in data["issues"]])

    def test_log_and_stop_reasons(self):
        log = self.tmp / "min2.out"
        top = SimpleNamespace(atom_names=["N"], residue_names=["ALA"], residue_starts=[0, 1])
        for label, expected in (("min1", []), ("min2", ["RMS_ABOVE_TARGET"])):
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
                logs.metrics(log, config.rounds()["min2"], top, [])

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
            for x in (0.5, 0.95, 1.2)
        ]
        result = geometry.pair_records(
            "LEAP", pairs, geometry.atom_map(top, rows), rows, frames, 1.5
        )[0]
        self.assertEqual((result["atom_1"], result["atom_2"]), ("E31.H", "H103.O"))
        self.assertEqual(result["min1_A"], "1.4500")
        self.assertEqual(
            (result["build_A"], result["min2_A"], result["review_min2"]), ("1.0000", "1.7000", 0)
        )
        for angle in (90, 109.471219):
            frame = (
                SimpleNamespace(coordinates=[19, 1, 0, 19, 0, 0, 1, 0, 0, 1, 0, 1]),
                Cell((20, 20, 20, angle, angle, angle)),
            )
            angles = geometry.ss_angles(frame, (0, 1, 2, 3))
            for v in angles:
                self.assertAlmostEqual(abs(v), 90)

    def test_interface_contacts_use_initial_pairs_and_validate_numbers(self):
        (self.tmp / "interface_ca_rmsd.dat").write_text("1 0\n2 0.1\n3 1.5\n")
        pairs = self.tmp / "interface_contacts.dat"
        for final, codes in [(7, []), (6, ["NATIVE_CONTACT_LOSS"])]:
            pairs.write_text(f"1 10 0 2.6\n2 9 3 2.7\n3 {final} 100 2.8\n")
            issues = []
            info = diagnostics.interface_metrics(self.tmp, config.review(), issues)
            self.assertEqual(issues, codes)
            self.assertEqual(info["interface_native_fraction"], final / 10)
            self.assertEqual(info["interface_contacts"], final + 100)
        pairs.write_text("1 0 0 6\n2 0 0 6\n3 0 0 6\n")
        (self.tmp / "interface_ca_rmsd.dat").write_text("1 0\n2 0.1\n3 1.6\n")
        issues = []
        data = diagnostics.interface_metrics(self.tmp, config.review(), issues)
        self.assertEqual(data["interface_native_fraction"], "")
        self.assertEqual(issues, ["INTERFACE_RMSD", "NO_INITIAL_INTERFACE", "NO_INTERFACE"])
        for final in ("11", "1.5"):
            pairs.write_text(f"1 10 0 3\n2 5 1 3\n3 {final} 1 3\n")
            with self.assertRaisesRegex(ValueError, "接触数"):
                diagnostics.interface_metrics(self.tmp, config.review(), [])

    def test_new_interface_ion_in_periodic_box_and_missing_inventory(self):
        cell = Cell((40, 40, 40, 90, 90, 90))
        top = Topology(["CA", "O", "Na+"], ["ALA", "GLY", "Na+"], [0, 1, 2, 3], 2, [], 0)
        rows = [dict(pdb_chain=c, pdb_resseq="9", resname="ALA") for c in ("E", "H")]
        frames = [
            (SimpleNamespace(coordinates=[39, 0, 0, 5, 0, 0, x, 0, 0]), cell) for x in (19, 14, 2)
        ]
        ion = dict(atom_index="3", species="Na+", at_interface="0")
        args = top, rows, geometry.atom_map(top, rows), frames
        with self.assertRaisesRegex(ValueError, "离子清单"):
            geometry.interface_ions(*args, [], config.review())
        result = geometry.interface_ions(*args, [ion], config.review())[0]
        self.assertEqual((result["at_interface_build"], result["at_interface_min2"]), (0, 1))
        self.assertEqual((result["min2_cd3_A"], result["min2_vhh_A"]), ("3.0000", "3.0000"))
        self.assertEqual((result["min2_cd3_site"], result["min2_vhh_site"]), ("E9.CA", "H9.O"))
        self.assertEqual(result["review_min2"], 1)
        self.assertEqual(result["solute_short_min2"], 0)

    def test_free_vhh_ion_and_water_collisions_across_boundary(self):
        cell = Cell((40, 40, 40, 90, 90, 90))
        top = Topology(
            ["CA", "Na+", "Cl-", "O", "H1", "H2"],
            ["ALA", "Na+", "Cl-", "WAT"],
            [0, 1, 2, 3, 6],
            1,
            [],
            0,
        )
        rows = [dict(pdb_chain="H", pdb_resseq="9", resname="ALA")]
        atoms = geometry.atom_map(top, rows)
        xyz = [0, 0, 0, 39, 0, 0, 37, 0, 0, 0, 39, 0, 0, 38, 0, 1, 39, 0]
        frame = SimpleNamespace(coordinates=xyz), cell
        ions = [
            dict(atom_index=str(i), species=label, at_interface="")
            for i, label in ((2, "Na+"), (3, "Cl-"))
        ]
        data = geometry.interface_ions(top, rows, atoms, [frame] * 3, ions, config.review())
        self.assertTrue(all(not r["at_interface_min2"] and not r["min2_cd3_A"] for r in data))
        self.assertEqual([r["solute_short_min2"] for r in data], [1, 0])
        self.assertEqual([r["ion_short_min2"] for r in data], [1, 1])
        self.assertEqual(geometry.water_contacts(top, atoms, frame, 2)[0]["solute_site"], "H9.CA")

    def test_cpptraj_evidence(self):
        path = self.tmp / "contacts"
        path.write_text("3\t Warning: Atoms 2139:SER_140@O and 3780:ARG_245@NH2 are close (1.49)\n")
        self.assertEqual(diagnostics.heavy_pairs([path]), [(2138, 3779)])
        path.write_text("4" + path.read_text()[1:])
        with self.assertRaises(ValueError):
            diagnostics.heavy_pairs([path])
        path.write_text("incomplete report")
        with self.assertRaises(ValueError):
            diagnostics.heavy_pairs([path])
        path.write_text("1 0\n2 0.1\n3 0.3\n")
        self.assertEqual(diagnostics.frame_values(path)[-1], [0.3])
        for text in (
            "1 0\n2 0.1\n3 0.2\n4 0.3\n",
            "1 0\n2 nan\n3 0.2\n",
            "1 0\n2 0\n4 0\n",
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
            (work / "system.prmtop").write_text(
                "%FLAG POINTERS\n%FORMAT(10I8)\n"
                + f"{15:8}{1:8}{3:8}\n"
                + "%FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n"
                + f"{1.0:16.8E}{2**0.5:16.8E}\n"
                + "%FLAG BONDS_INC_HYDROGEN\n%FORMAT(10I8)\n"
                + "".join(f"{x:8}" for x in (36, 39, 1, 36, 42, 1, 39, 42, 2))
                + "\n"
            )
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
            self.assertEqual(frames, ["system.inpcrd", "min1.rst7", "min2.rst7"])
            for frame in frames:
                self.assertTrue((cwd / frame).is_file())
            (cwd / "backbone_rmsd.dat").write_text("#Frame Backbone\n1 0\n2 0.1\n3 0.2\n")
            (cwd / "solute_short_contacts.txt").write_text("")
            return SimpleNamespace(returncode=0)
        opts = dict(zip(cmd[2::2], cmd[3::2], strict=True))
        self.assertEqual(kwargs["env"]["CUDA_VISIBLE_DEVICES"], "GPU-a0")
        self.assertEqual(
            opts["-c"],
            dict(
                min1="system.inpcrd",
                min2="min1.rst7",
                heat="min2.rst7",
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
            log = self.log_override.get(name, min_log(2500))
            if self.high_gradient and name == "min2":
                log = log.replace("0.3 N 1", "5.1 N 1")
            restart = self.coordinates()
        else:
            self.assertEqual(opts.get("-ref"), "min2.rst7" if name != "npt3" else None)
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

    def test_screen_includes_hydrogens_water_and_heavy_bonds(self):
        folder = self.case.directory(4)
        path = folder / "system.prmtop"
        state = engine.check_restart(folder / "system.inpcrd", self.top)
        state[0].coordinates[3 * 13] += 0.3
        state[0].coordinates[3 * 6] += 0.25
        atoms = geometry.atom_map(self.top, common.read_csv(folder / "residue_map.csv"))
        results = bonds.check_bonds(path, self.top, atoms, state, config.review())
        issues = {r["kind"] for r in results if r["review_min2"]}
        self.assertEqual(issues, {"solute_heavy", "water_OH", "water_HH"})
        invalid = self.tmp / "invalid.prmtop"
        invalid.write_text(path.read_text().replace("      36", "      37", 1))
        with self.assertRaisesRegex(ValueError, "偏移"):
            list(bonds.bonds_with_hydrogen(invalid, self.top))

    def test_min1_abnormal_stop_prevents_min2_including_resume(self):
        self.log_override["min1"] = min_log(20, "0.09") + "REPEATED LINMIN FAILURE\n"
        with self.assertRaisesRegex(ValueError, "min1 异常中止"):
            self.segment(5)
        with self.assertRaisesRegex(ValueError, "min1 异常中止"):
            common.already_done(self.case, 5)
        self.assertEqual(self.calls, ["min1"])
        self.assertTrue((self.case.directory(5) / "min1.out").is_file())
        reports.simulation_summary(
            5, [self.case], {("toy", "VHH"): dict(status="FAIL", error="min1 stopped")}, self.args
        )
        rows = common.read_csv(self.root / common.STAGES[5] / "min_summary_min2.csv")
        self.assertEqual([r["status"] for r in rows], ["STOPPED", "NOT_RUN"])
        self.assertEqual(rows[0]["steps"], "20")
        self.assertFalse(rows[1]["error"])

    def test_priority_gradients_require_review_and_never_pass_by_median(self):
        self.log_override["min2"] = min_log(5000, "0.101").replace("0.3 N 1", "10.01 N 1")
        self.segment(5)
        self.assertEqual(self.inspect(), "REVIEW")
        data = json.loads((self.case.directory(6) / "check_summary.json").read_text())
        self.assertEqual(data["gradient_band"], "PRIORITY")
        self.assertEqual(data["review_codes"], "min2_RMS_ABOVE_LIMIT|GMAX")
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)

    def test_min2_is_required_even_after_early_success_and_can_resume(self):
        old_summary = self.root / common.STAGES[5] / "min_summary.csv"
        old_summary.write_text("old two-round summary\n")
        self.log_override["min1"] = min_log(100, "0.0001")
        self.failing = "min2"
        with self.assertRaisesRegex(ValueError, "Amber"):
            self.segment(5)
        self.assertEqual(self.calls, ["min1", "min2"])
        self.assertFalse(common.already_done(self.case, 5))
        self.assertTrue(logs.read_metrics(self.case, "min1")["converged"])
        with self.assertRaises(FileNotFoundError):
            self.inspect()
        with self.assertRaises(FileNotFoundError):
            self.segment(7)
        stages = [self.case.directory(4), self.case.directory(5)]
        saved = {f: common.stamp(f) for folder in stages for f in folder.iterdir() if f.is_file()}
        self.failing = ""
        self.log_override["min2"] = "FINAL RESULTS\n" + HEADER + " 1 -125.0 0.0001 0.3 N 1\n"
        self.no_snapshot = "min2"
        self.segment(5)
        self.assertEqual(self.calls, ["min1", "min2", "min2"])
        self.assertIn("steps=1/5000 converged=True", reports.minimum_status(self.case))
        self.assertTrue(all(common.stamp(f) == stamp for f, stamp in saved.items()))
        self.assertEqual(old_summary.read_text(), "old two-round summary\n")
        self.assertTrue(common.already_done(self.case, 5))
        self.assertEqual(self.inspect(), "PASS")
        summary = json.loads((self.case.directory(6) / "check_summary.json").read_text())
        self.assertEqual(summary["min1_steps"], 100)
        self.assertEqual(summary["min2_steps"], 1)
        self.assertEqual(summary["tail_count"], 1)
        self.assertEqual(summary["tail_rms_std"], "")
        self.assertEqual(summary["tail_top_count"], 1)
        self.assertTrue(summary["min2_converged"])
        self.assertEqual(summary["backbone_rmsd_A"], 0.2)
        record = json.loads(common.receipt(self.case, 6, "check").read_text())
        for file in (
            "min2.complete.json",
            "min2.rst7",
            "min1.rst7",
            "min2.out",
            "min2.engine.log",
            "min2.metrics.json",
        ):
            self.assertIn(
                (self.case.directory(5) / file).relative_to(self.root).as_posix(), record["inputs"]
            )
        self.change("ncyc = 500", "ncyc = 250")
        self.assertTrue(common.already_done(self.case, 4))
        common.verify(self.case, 5, "min1")
        with self.assertRaisesRegex(ValueError, "min2"):
            self.segment(7)
        self.assertNotIn("heat", self.calls)

    def test_min2_recovered_line_search_still_needs_review(self):
        self.log_override["min2"] = min_log(5000, "0.06085") + "RESTARTED DUE TO LINMIN FAILURE\n"
        self.segment(5)
        self.assertEqual(self.inspect(), "REVIEW")
        summary = common.read_csv(self.root / common.MIN_CHECK_DIR / "min_check_summary.csv")[0]
        self.assertEqual(summary["review_codes"], "min2_LINMIN_FAILURE|min2_RMS_ABOVE_LIMIT")
        self.assertEqual(summary["heat_gate"], "REVIEW")
        self.assertEqual(float(summary["min2_rms"]), 0.06085)
        self.assertEqual(summary["gradient_band"], "REVIEW")
        self.assertEqual(summary["min2_linmin_restarts"], "1")
        tails = common.read_csv(self.case.directory(6) / "gradient_tail.csv")
        self.assertEqual([r["round"] for r in tails], ["min1", "min2"])
        self.assertEqual(tails[1]["linmin_restarts"], "1")
        self.assertEqual(tails[1]["repeated_linmin_failure"], "False")
        log = (self.case.directory(6) / "min_log.tsv").read_text()
        self.assertIn("RMS_ABOVE_TARGET", log)
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)

    def test_rechecking_without_new_results_keeps_summary_and_manual_decisions(self):
        self.high_gradient = True
        self.segment(5)
        self.assertEqual(self.inspect(), "REVIEW")
        base = self.root / common.MIN_CHECK_DIR
        table = base / "min_review.csv"
        rows = common.read_csv(table)
        rows[0]["decision"] = "HOLD"
        rows[0]["reason"] = "awaiting verification"
        common.write_csv(table, rows)
        previous = {p: common.digest(p) for p in base.rglob("*") if p.is_file()}
        review.check_summary([self.case], {("toy", "VHH"): dict(status="SKIP")}, self.args)
        self.assertEqual(previous, {p: common.digest(p) for p in base.rglob("*") if p.is_file()})
        self.assertEqual(review.disposition(self.case), "REVIEW")

    def test_archive_and_old_review_do_not_supply_current_results_or_approval(self):
        archive = self.root / "archive/toy/previous"
        fifth = archive / common.STAGES[5] / "VHH/toy/parent"
        sixth = self.root / common.STAGES[6]
        files = [
            fifth / file for file in ("min1.complete.json", "min.rst7", "min3_sd.rst7", "min4.rst7")
        ] + [
            sixth / "min3_sd/min_review.csv",
            sixth / "min_review.csv",
            sixth / "min4/VHH/toy/parent/check.complete.json",
            archive / common.MIN_CHECK_DIR / "min_review.csv",
        ]
        for file in files:
            file.parent.mkdir(exist_ok=True, parents=True)
            file.write_text("archived, do not read or replace\n")
        original = {f: common.stamp(f) for f in files}
        self.assertFalse(common.already_done(self.case, 5))
        self.assertFalse(common.already_done(self.case, 6))
        self.high_gradient = True
        self.segment(5)
        with self.assertRaises(FileNotFoundError):
            self.segment(7)
        self.assertEqual(self.inspect(), "REVIEW")
        self.assertEqual(self.calls, ["min1", "min2", "check"])
        self.assertTrue((sixth / "min2/min_review.csv").is_file())
        self.assertTrue((sixth / "min2/VHH/toy/parent/check.complete.json").is_file())
        self.assertEqual(original, {f: common.stamp(f) for f in files})

    def test_only_last_gradient_controls_review(self):
        self.log_override["min1"] = min_log(5000, "0.085729").replace("0.3 N 1", "8.3049 N 1")
        self.log_override["min2"] = min_log(5000, "0.042494").replace("0.3 N 1", "2.46 N 1")
        self.segment(5)
        self.assertEqual(self.inspect(), "PASS")
        self.segment(7)
        heat = json.loads(common.receipt(self.case, 7, "heat").read_text())
        self.assertIn(
            (self.case.directory(5) / "min2.rst7").relative_to(self.root).as_posix(), heat["inputs"]
        )
        (self.case.directory(5) / "min2.rst7").write_text("incomplete\n")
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
                (self.case.directory(5) / "min2.rst7").relative_to(self.root).as_posix(),
                "前序坐标",
            ),
            ("outputs", "gradient_tail.csv", "复核产物"),
            ("outputs", "bond_checks.csv", "复核产物"),
            ("outputs", "water_contacts.csv", "复核产物"),
            ("outputs", "gmax_frequency.csv", "复核产物"),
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
        with self.assertRaisesRegex(ValueError, "min2.rst7"):
            self.segment(7)
        self.assertNotIn("heat", self.calls)

    def test_favorable_tail_does_not_hide_failed_last_point_or_line_search(self):
        log = "".join(HEADER + f" {step} -120 0.01 1 N 1\n" for step in (1, 10, 20))
        log += "REPEATED LINMIN FAILURE\nFINAL RESULTS\n" + HEADER + " 20 -120 0.02 5.1 N 1\n"
        self.log_override["min2"] = log
        self.segment(5)
        self.assertEqual(self.inspect(), "FAIL")
        folder = self.case.directory(6)
        data = json.loads((folder / "check_summary.json").read_text())
        self.assertEqual(data["tail_count"], 3)
        self.assertEqual(data["tail_pass_count"], 2)
        self.assertEqual(data["tail_gmax_median"], 1)
        self.assertEqual(data["review_codes"], "min2_EARLY_STOP|min2_REPEATED_LINMIN_FAILURE|GMAX")
        self.assertEqual(
            common.read_csv(folder / "gradient_tail.csv")[-1]["repeated_linmin_failure"], "True"
        )
        freq = common.read_csv(folder / "gmax_frequency.csv")
        self.assertEqual([r["round"] for r in freq], ["min1", "min2"])
        self.assertEqual((freq[-1]["count"], freq[-1]["tail_count"]), ("3", "3"))
        details = (folder / "min_log.tsv").read_text().splitlines()
        self.assertEqual(sum(line.startswith("min2\t") for line in details), 3)
        self.assertFalse((self.root / common.MIN_CHECK_DIR / "min_review.csv").exists())
        self.assertEqual(
            review.disposition(
                self.case, {review.key(self.case): {"decision": "APPROVE", "reason": "x"}}
            ),
            "FAIL",
        )
        summary = common.read_csv(self.root / common.MIN_CHECK_DIR / "min_check_summary.csv")[0]
        self.assertEqual(summary["heat_gate"], "FAIL")
        self.assertEqual(summary["review_codes"], data["review_codes"])
        with self.assertRaisesRegex(ValueError, "不能手工放行"):
            self.segment(7)
        self.assertNotIn("heat", self.calls)

    def test_min2_within_review_limits_can_pass_without_drms_convergence(self):
        self.log_override["min2"] = min_log(5000, "0.05").replace("0.3 N 1", "5.0 N 1")
        self.segment(5)
        rows = common.read_csv(self.root / common.STAGES[5] / "min_summary_min2.csv")
        self.assertEqual([r["segment"] for r in rows], ["min1", "min2"])
        self.assertEqual(rows[-1]["start"], "min1.rst7")
        self.assertEqual(rows[-1]["reference"], "system.inpcrd")
        self.assertEqual(rows[-1]["restart"], "min2.rst7")
        self.assertEqual(rows[0]["ntmin"], "1")
        self.assertEqual(rows[0]["ncyc"], "1000")
        self.assertEqual(rows[-1]["ntmin"], "1")
        self.assertEqual(rows[-1]["ncyc"], "500")
        self.assertEqual(rows[-1]["ntpr"], "100")
        self.assertEqual(rows[-1]["converged"], "False")
        self.assertEqual(rows[-1]["reached_limit"], "True")
        self.assertEqual(rows[-1]["issues"], "RMS_ABOVE_TARGET")
        self.assertEqual(rows[-1]["review_codes"], "")
        self.assertIn("review_codes=-", reports.minimum_status(self.case))
        self.assertEqual(self.inspect(), "PASS")
        summary = common.read_csv(self.root / common.MIN_CHECK_DIR / "min_check_summary.csv")[0]
        self.assertEqual(summary["final_restart"], "min2.rst7")
        self.assertEqual(summary["min2_converged"], "False")
        self.assertEqual((summary["rms_review"], summary["gmax_review"]), ("0.05", "5.0"))
        self.assertEqual(summary["heat_gate"], "PASS")
        self.change("rms_review = 0.05", "rms_review = 0.04")
        self.assertTrue(common.already_done(self.case, 5))
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            common.already_done(self.case, 6)

    def test_min2_above_acceptance_limit_needs_review(self):
        self.log_override["min2"] = min_log(5000, "0.051")
        self.segment(5)
        self.assertIn("review_codes=min2_RMS_ABOVE_LIMIT", reports.minimum_status(self.case))
        self.assertEqual(self.inspect(), "REVIEW")
        path = self.root / common.MIN_CHECK_DIR / "min_review.csv"
        self.assertEqual(common.read_csv(path)[0]["review_codes"], "min2_RMS_ABOVE_LIMIT")
        with self.assertRaisesRegex(ValueError, "第 6 步"):
            self.segment(7)

    def test_interrupt_resume_and_scoped_invalidation(self):
        self.failing = "min2"
        with self.assertRaisesRegex(ValueError, "Amber"):
            self.segment(5)
        self.assertFalse(common.already_done(self.case, 5))
        reports.simulation_summary(
            5, [self.case], {("toy", "VHH"): dict(status="FAIL", error="min failed")}, self.args
        )
        rows = common.read_csv(self.root / common.STAGES[5] / "min_summary_min2.csv")
        self.assertEqual([r["status"] for r in rows], ["DONE", "FAIL"])
        self.assertTrue(rows[0]["energy_final"])
        self.assertEqual([r["error"] for r in rows], ["", "min failed"])
        first = common.receipt(self.case, 5, "min1")
        stamp = common.stamp(first)
        self.failing = ""
        self.segment(5)
        self.assertEqual(self.calls, ["min1", "min2", "min2"])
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
        self.assertEqual(self.calls, ["min1", "min2", "check"])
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
        self.assertEqual(self.calls, ["min1", "min2", "check", "heat", "npt1", "npt2", "npt3"])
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

    def test_dynamics_requires_each_restart_topology_and_trajectory(self):
        self.segment(5)
        self.assertEqual(self.inspect(), "PASS")
        self.segment(7)
        self.segment(8)
        self.assertTrue(common.already_done(self.case, 8))
        for stage, label, previous, source in (
            (7, "heat", 5, "min2.rst7"),
            (8, "npt1", 7, "heat.rst7"),
            (8, "npt2", 8, "npt1.rst7"),
            (8, "npt3", 8, "npt2.rst7"),
        ):
            path = common.receipt(self.case, stage, label)
            raw = path.read_bytes()
            for kind, file, message in (
                ("inputs", self.case.directory(previous) / source, "前序坐标"),
                ("inputs", self.case.directory(4) / "system.prmtop", "建模拓扑"),
                ("outputs", f"{label}.nc", "必要产物"),
                ("outputs", f"{label}.engine.log", "必要产物"),
            ):
                with self.subTest(label=label, file=file):
                    info = json.loads(raw)
                    key = file.relative_to(self.root).as_posix() if kind == "inputs" else file
                    del info[kind][key]
                    path.write_text(json.dumps(info))
                    with self.assertRaisesRegex(ValueError, message):
                        common.verify(self.case, stage, label)
                    path.write_bytes(raw)
                    common.verify(self.case, stage, label)

    def test_orphan_logs_and_check_products_block_before_launch(self):
        self.segment(5)
        for stage, name in ((6, "gradient_tail.csv"), (7, "heat.engine.log")):
            orphan = self.case.directory(stage) / name
            orphan.parent.mkdir(parents=True, exist_ok=True)
            orphan.write_text("preserved")
            before = list(self.calls)
            with (
                patch.object(sys, "argv", ["test", "--all", "--status"]),
                patch.object(common, "cases", return_value=[self.case]),
                patch.object(common, "engine", side_effect=AssertionError),
            ):
                self.assertEqual(common.main(stage, self.fail, "test"), 1)
            with self.assertRaisesRegex(ValueError, "Untracked output"):
                if stage == 6:
                    self.inspect()
                else:
                    self.segment(7)
            self.assertEqual(self.calls, before)
            self.assertEqual(orphan.read_text(), "preserved")
            if stage == 6:
                orphan.unlink()
                self.assertEqual(self.inspect(), "PASS")

    def test_incomplete_or_stale_receipts(self):
        self.segment(5)
        record = common.receipt(self.case, 5, "min1")
        record.rename(record.with_suffix(".old"))
        with self.assertRaisesRegex(ValueError, "完成记录"):
            common.already_done(self.case, 5)
        record.with_suffix(".old").rename(record)
        script = self.tmp / "md_workflow/logs.py"
        script.write_text(script.read_text() + "\n# changed\n")
        with self.assertRaisesRegex(ValueError, "第 5 步"):
            common.already_done(self.case, 5)
        self.assertTrue(common.already_done(self.case, 4))
