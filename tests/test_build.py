"""第 4 步离线测试。只使用临时目录、合成数据与模拟日志，不执行 Amber 或读取研究结构。"""

import hashlib
import json
import math
import os
import random
import shutil
import sys
import tempfile
import unittest
from dataclasses import replace
from itertools import product
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
ADI = ROOT / "ADI-98218_seed_10086"
sys.path[:0] = [str(ROOT), str(ADI), str(ADI / "4_build")]

import fep_common as common
import run_leap_build as driver
from amber_io import Cell, Topology
from fep_common import digest, read_csv, write_csv
from local_runtime import workers

from leap_build.config import CONFIG, final_commands, load_config, salt_pairs
from leap_build.leap import LeapResidue
from leap_build.provenance import Trace, parse_log
from leap_build.quality import (
    expected_charge,
    image_gap,
    inspect_bath,
    ion_distances,
    protein_geometry,
    warning,
)
from leap_build.report import METRICS, report_suffix, save_metrics, summarize


class Temporary(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="leap check ")
        self.addCleanup(temp.cleanup)
        self.tmp = Path(temp.name)
        self.cfg = load_config()


class ConfigTests(Temporary):
    def test_shared_settings_and_rendering(self):
        self.assertEqual(CONFIG, ROOT / "config/simulation_config.toml")
        self.assertEqual(self.cfg.solvation, "solvateOct mol TIP3PBOX 14.0")
        self.assertEqual(self.cfg.salt_molarity, 0.154)
        self.assertEqual(salt_pairs(1e6, self.cfg), 93)
        path = self.tmp / CONFIG.name
        path.write_text(
            CONFIG.read_text()
            .replace('"TIP3P"', '"OPC"')
            .replace('"truncated_octahedron"', '"rectangular"')
            .replace("14.0", "16.5")
            .replace("0.154", "0")
        )
        cfg = load_config(path)
        self.assertNotEqual(cfg.sha256, self.cfg.sha256)
        self.assertEqual(salt_pairs(1e6, cfg), 0)
        self.assertNotIn("addIonsRand", final_commands(0, 0, cfg))
        self.assertIn("Na+ 0", final_commands(-2, 0, cfg))
        self.assertEqual(
            final_commands(3, 1, cfg).splitlines()[:2],
            ["addIonsRand mol Cl- 0", "addIonsRand mol Na+ 1 Cl- 1"],
        )
        for fw in (ADI, ROOT / "h-NbBCII10"):
            base = common.input_template(fw / "4_build/build.leap.in")
            text = driver.render(
                base,
                **cfg.markers,
                INPUT_PDB='"leap.pdb"',
                DISULFIDE_COMMANDS="",
                FINAL_COMMANDS=final_commands(0, 0, cfg),
            )
            self.assertIn("source leaprc.water.opc", text)
            self.assertIn("solvateBox mol OPCBOX 16.5", text)
            self.assertIn("savePdb mol solvated.pdb", text)
            self.assertNotIn("@", text)
            self.assertNotIn("TIP3P", text)

    def test_invalid_input_fails_closed(self):
        path = self.tmp / CONFIG.name
        for before, after in [
            ("14.0", "true"),
            ("14.0", "-1"),
            ("14.0", "inf"),
            ("0.154", "nan"),
            ("0.154", "-0.05"),
            ("neutralize = true", "neutralize = false"),
            ("buffer_angstrom", "buffer"),
            ("TIP3P", "unrecognized"),
            ("ff14SB", "ff14SB; quit"),
            ("NaCl", "KCl"),
            ("addIonsRand", "addIons"),
            ("[checks]", "[other]"),
            ("2.5", "0"),
        ]:
            with self.subTest(after=after), self.assertRaises(ValueError):
                path.write_text(CONFIG.read_text().replace(before, after))
                load_config(path)
        for text in ("", "Volume: 0 A^3", "Volume: 3 A^3\nVolume: 3 A^3"):
            with self.assertRaises(ValueError):
                driver.box_volume(text)
        self.assertEqual(driver.box_volume("  Volume: 3D+2 A^3 (oct)\n"), 300)

    def test_selection_uses_active_transformations_once(self):
        keep = ["p246", "p246_f025_rep11"]
        rows = [
            dict(status="cancelled", endpoint_a="p246", endpoint_b="skip_me"),
            dict(status="planned", endpoint_a=keep[0], endpoint_b=keep[1]),
            dict(status="planned", endpoint_a=keep[1], endpoint_b=keep[0]),
        ]
        manifest = common.ROOT / "transformation_manifest.csv"
        with patch.object(
            common, "read_csv", side_effect=lambda path: rows if path == manifest else read_csv(path)
        ) as reader:
            cases = common.cases(SimpleNamespace(all=True, design=None, system="both"), 4)
        self.assertEqual(sum(call.args == (manifest,) for call in reader.call_args_list), 1)
        self.assertEqual(
            [(c.name, c.system) for c in cases], [(k, s) for k in keep for s in common.SYSTEMS]
        )

    def test_cpu_allocation(self):
        args = SimpleNamespace(jobs=None)
        with patch.dict(os.environ, {"FEP_CPU_JOBS": "3"}):
            with workers(4, args, 5) as slots:
                self.assertEqual(len(slots), 3)
            with workers(4, SimpleNamespace(jobs=2), 5) as slots:
                self.assertEqual(len(slots), 2)
            os.environ.pop("FEP_CPU_JOBS")
            with workers(4, args, 5) as slots:
                self.assertEqual(len(slots), 1)

    def test_charge_and_templates(self):
        pdb = {
            (ch, i, " "): driver.PdbResidue(name)
            for ch, seq in [
                ("D", ("GLU", "NME")),
                ("E", ("LYS", "NME")),
                ("H", ("HID", "HIE", "HIP", "ARG", "ASP")),
            ]
            for i, name in enumerate(seq)
        }
        self.assertEqual(expected_charge(pdb), 3)
        self.assertEqual(expected_charge({k: v for k, v in pdb.items() if k[0] == "H"}), 1)
        site = ("H", 1, " ")
        original = {site: driver.PdbResidue("SER", {"C": (0, 0, 0)})}
        leap = LeapResidue("CSER", 10, {"C": (1, (0, 0, 0)), "OXT": (2, (1, 0, 0))})
        self.assertEqual(driver.verify_numbering(original, [leap])[site].number, 10)
        leap.atoms["CB"] = (3, (2, 0, 0))
        with self.assertRaisesRegex(ValueError, "重原子"):
            driver.verify_numbering(original, [leap])


class GeometryTests(Temporary):
    def setUp(self):
        super().setUp()
        self.top = Topology(
            ["CA", "H", "CA", "Na+", "Cl-", "O", "H1", "H2"],
            ["GLY", "ALA", "Na+", "Cl-", "WAT"],
            [0, 2, 3, 4, 5, 8],
            2,
            [],
            0.0,
        )
        self.rows = [
            dict(pdb_chain=c, pdb_resseq="1", resname=n, disulfide_partner_pdb="")
            for c, n in (("D", "GLY"), ("H", "ALA"))
        ]
        self.xyz = [v for x in (1, 19.4, 18, 19.5, 0.5, 11, 11, 11) for v in (x, 0, 0)]

    def test_periodic_contacts_count_each_pair_once(self):
        for shape, angle in [("rectangular", 90), ("truncated_octahedron", 109.471219)]:
            cfg = replace(self.cfg, box_shape=shape)
            state = SimpleNamespace(box=(20, 20, 20, angle, angle, angle), coordinates=self.xyz)
            cell = Cell(state.box)
            ions, bath = inspect_bath(self.top, state, cell, cfg, 0, 1, cell.volume)
            self.assertEqual((bath["water_count"], bath["counterions"]), (1, 0))
            records, metrics, issues = ion_distances(self.top, self.rows, ions, state, cell, cfg)
            self.assertEqual(records[0]["ion_min_A"], "1.0000")
            self.assertEqual(records[0]["solute_min_A"], "1.5000")
            self.assertEqual(records[1]["x_A"], "0.5000000")
            self.assertEqual(metrics["short_ion_pairs"], 1)
            self.assertEqual((metrics["interface_na"], metrics["interface_cl"]), (1, 1))
            self.assertEqual(sum(i["code"] == "ION_ION_SHORT" for i in issues), 1)
            self.assertEqual(metrics["short_ion_solute"], 2)
            free = [dict(r, pdb_chain="H") for r in self.rows]
            records, metrics, _ = ion_distances(self.top, free, ions, state, cell, cfg)
            self.assertEqual(records[0]["at_interface"], "")
            self.assertEqual(metrics["interface_na"], "")

    def test_neutralization_and_consistency_checks(self):
        state = SimpleNamespace(box=(20, 20, 20, 90, 90, 90), coordinates=self.xyz)
        cell = Cell(state.box)
        cfg = replace(self.cfg, box_shape="rectangular")
        top = replace(self.top, residue_names=["GLY", "ALA", "Na+", "Na+", "WAT"])
        ions, metrics = inspect_bath(top, state, cell, cfg, -2, 0, cell.volume)
        self.assertEqual((metrics["counterion"], metrics["counterions"]), ("Na+", 2))
        self.assertEqual(metrics["realized_salt_M"], 0)
        self.assertGreater(metrics["mobile_ion_strength_M"], 0)
        for bad, setting, charge, volume in [
            (top, cfg, 2, cell.volume),
            (top, cfg, -2, 100),
            (top, self.cfg, -2, cell.volume),
            (replace(top, total_charge=1), cfg, -2, cell.volume),
            (top, replace(cfg, water_model="OPC"), -2, cell.volume),
        ]:
            with self.assertRaises(ValueError):
                inspect_bath(bad, state, cell, setting, charge, 0, volume)
        for subset in ([], ions[:1]):
            records, metrics, _ = ion_distances(top, self.rows, subset, state, cell, cfg)
            self.assertEqual(metrics["min_ion_ion_A"], "")
            self.assertEqual(len(records), len(subset))

    def test_image_gap_matches_brute_force(self):
        rng = random.Random(457)
        # 水和氢的位置不应参与溶质重原子的镜像距离。测试盒包含跨边界原子。
        for box in ((18, 24, 21, 90, 90, 90), (20, 20, 20, 109.471219, 109.471219, 109.471219)):
            cell = Cell(box)
            for _ in range(4):
                coords = [tuple(rng.uniform(-12, 12) for _ in range(3)) for _ in range(6)]
                state = SimpleNamespace(coordinates=[v for xyz in coords for v in xyz])
                top = Topology(["C", "H", "N", "O", "SG", "O"], ["GLY", "WAT"], [0, 5, 6], 1, [], 0)
                keep = (0, 2, 3, 4)
                brute = min(
                    math.dist(
                        coords[a],
                        (
                            coords[b][0] + i * cell.ax + j * cell.bx + k * cell.cx,
                            coords[b][1] + j * cell.by + k * cell.cy,
                            coords[b][2] + k * cell.cz,
                        ),
                    )
                    for i, j, k in product(range(-3, 4), repeat=3)
                    if (i, j, k) != (0, 0, 0)
                    for a, b in product(keep, repeat=2)
                )
                gap, first, second = image_gap(top, state, cell)
                self.assertAlmostEqual(gap, brute, places=9)
                self.assertIn(first - 1, keep)
                self.assertIn(second - 1, keep)

    def test_his_contact_ss_and_cn(self):
        rows = [
            dict(pdb_chain="D", pdb_resseq="89", resname="HIS", disulfide_partner_pdb=""),
            dict(pdb_chain="E", pdb_resseq="38", resname="CYS", disulfide_partner_pdb="E39"),
            dict(pdb_chain="E", pdb_resseq="39", resname="CYS", disulfide_partner_pdb="E38"),
        ]
        top = Topology(
            ["CG", "ND1", "CD2", "CE1", "NE2", "SG", "C", "SG", "N"],
            ["HIE", "CYX", "CYX"],
            [0, 5, 7, 9],
            3,
            [],
            0,
        )
        state = SimpleNamespace(
            coordinates=[v for x in (0, 0, 0, 0, 0, 2.6, 7, 4.2, 10) for v in (x, 0, 0)]
        )
        issues = protein_geometry(top, rows, state, Cell((30, 30, 30, 90, 90, 90)), self.cfg)
        self.assertCountEqual(
            [i["code"] for i in issues], ["SS_LENGTH", "PEPTIDE_LENGTH", "HIS_SHORT_CONTACT"]
        )


class AuditTests(Temporary):
    def test_log_issues_and_source_changes(self):
        log = (
            "Added missing heavy atom: .R<CALA 4>.A<OXT 11>\n"
            "/env/bin/teLeap: Warning!\nClose contact of 1.312 angstroms\n"
            "-------  .R<NALA 1>.A<HA 6> and .R<NALA 1>.A<H2 3>\n"
            "Exiting LEaP: Errors = 0; Warnings = 1; Notes = 0."
        )
        warnings, count = parse_log(log, "build.log")
        self.assertEqual(count, 1)
        self.assertEqual(warnings[0]["severity"], "INFO")
        self.assertEqual(warnings[1]["code"], "CLOSE_CONTACT")
        self.assertEqual(warnings[1]["line"], 2)
        self.assertIn("NALA 1", warnings[1]["message"])
        self.assertEqual(parse_log("Warnings = 2", "test")[0][0]["code"], "UNPARSED_WARNING")
        for message in (
            "FATAL: failed",
            "teLeap: Fatal Error!",
            "Errors = 1",
            "Unknown residue: XX",
        ):
            with self.assertRaises(RuntimeError):
                parse_log(message, "test")
        engine = self.tmp / "tleap"
        engine.write_text("not executable")
        inputs = ""
        for file in [*self.cfg.sources, "frcmod.ionsjc_tip3p"]:
            path = self.tmp / file
            path.write_text("input")
            inputs += (
                ("----- Source: " if file.startswith("leaprc.") else "Loading parameters: ")
                + str(path)
                + "\n"
            )
        trace = Trace(engine, self.cfg, digest)
        trace.collect(inputs + log, "inspect", self.tmp)
        trace.collect(inputs + log, "probe", self.tmp)
        trace.collect(inputs + log, "build", self.tmp)
        trace.save(self.tmp, 7.35)
        info = json.loads((self.tmp / "build_provenance.json").read_text())
        self.assertEqual(len(info["loaded_files_sha256"]["inspect"]), 3)
        self.assertIsNone(info["ion_placement"]["seed"])
        path.write_text("changed")
        with self.assertRaisesRegex(ValueError, "力场"):
            trace.collect(inputs + log, "build", self.tmp)
        with self.assertRaisesRegex(ValueError, "力场"):
            trace.save(self.tmp, 7.35)

    def test_batch_review_and_subset_isolation(self):
        selected = common.cases(
            SimpleNamespace(all=False, design=["p246", "p246_f025_rep11"], system="both"), 4
        )
        args = SimpleNamespace(cfg=self.cfg, all=True, system="both")
        with patch.object(common, "ROOT", self.tmp):
            outcomes = {}
            directory = self.tmp / "4_build"
            for case, q in zip(selected, [3, 0, 4, 0], strict=True):
                dest = case.directory(4)
                dest.mkdir(parents=True)
                metrics = dict.fromkeys(METRICS, 0)
                metrics.update(config_sha256=self.cfg.sha256, solute_charge_e=q)
                notices = [warning("SS_LENGTH", "bond")] if case.bound else []
                save_metrics(dest, metrics, notices, write_csv)
                outcomes[case.name, case.system] = dict(status="SKIP" if case.bound else "BUILT")
            summarize(directory, selected, outcomes, args)
            summary = directory / "build_summary.csv"
            rows = read_csv(summary)
            self.assertEqual([r["delta_charge_vs_parent_e"] for r in rows], ["0", "0", "1", "0"])
            self.assertIn("CHARGE_DELTA_MISMATCH", rows[-1]["review_codes"])
            self.assertEqual([r["quality"] for r in rows], ["REVIEW", "PASS", "REVIEW", "REVIEW"])
            self.assertEqual(len(read_csv(directory / "build_warnings.csv")), 4)
            alternate = selected[-1].directory(4) / "build_metrics.json"
            metrics = json.loads(alternate.read_text())
            metrics.update(amber_inputs_sha256="another", solute_charge_e=1)
            alternate.write_text(json.dumps(metrics))
            summarize(directory, selected, outcomes, args)
            self.assertTrue(
                all("MIXED_AMBER_INPUTS" in r["review_codes"] for r in read_csv(summary))
            )
            self.assertIn("CHARGE_CHANGE", read_csv(summary)[-1]["review_codes"])
            prior = summary.read_bytes()
            args.all = False
            subset = selected[2:]
            case = subset[0]
            outcomes[case.name, case.system] = dict(status="FAIL", error="stale")
            summarize(directory, subset, outcomes, args)
            self.assertEqual(summary.read_bytes(), prior)
            suffix = report_suffix(subset, args)
            rows = read_csv(directory / f"build_summary{suffix}.csv")
            self.assertEqual(
                (rows[0]["error"], rows[0]["quality"], rows[0]["solute_charge_e"]),
                ("stale", "FAIL", ""),
            )
            self.assertEqual(rows[1]["delta_charge_vs_parent_e"], "")
            self.assertEqual(
                read_csv(directory / f"build_warnings{suffix}.csv")[0]["code"], "BUILD_FAILED"
            )
            args.system = "VHH"
            args.all = True
            self.assertEqual(report_suffix(subset, args), "_VHH")

    def test_resume_uses_configuration_and_shared_code(self):
        repo = self.tmp
        config = repo / "config" / CONFIG.name
        config.parent.mkdir()
        shutil.copyfile(CONFIG, config)
        code = repo / "leap_build"
        code.mkdir()
        module = code / "quality.py"
        module.write_text("# version 1")
        case = common.cases(SimpleNamespace(all=False, design=["p246"], system="VHH"), 4)[0]
        framework = repo / "test"
        framework.mkdir()
        dependency = framework / "mock.py"
        dependency.write_text("input")
        with (
            patch.object(common, "ROOT", framework),
            patch.object(common, "stage_code", return_value=()),
            patch.object(common, "his_review"),
        ):
            args = (case, 4, "build", [dependency], [CONFIG.name])
            with common.publish(*args) as work:
                shutil.copyfile(config, work / CONFIG.name)
            saved = json.loads(common.receipt(case, 4, "build").read_text())
            key = "config/simulation_config.toml"
            self.assertEqual(saved["project_inputs"][key], saved["outputs"][CONFIG.name])
            self.assertNotIn(CONFIG.name, saved["project_inputs"])
            (repo / CONFIG.name).write_text("invalid old file")
            self.assertTrue(common.already_done(case, 4))
            saved["project_inputs"][CONFIG.name] = saved["project_inputs"][key]
            self.assertFalse(common.build_matches(saved, case.directory(4)))
            del saved["project_inputs"][key]
            self.assertTrue(common.build_matches(saved, case.directory(4)))
            self.assertIn(CONFIG.name, saved["project_inputs"])
            config.write_text(config.read_text().replace("14.0", "16.0"))
            with self.assertRaisesRegex(ValueError, "共享参数"):
                common.already_done(case, 4)
            self.assertEqual((case.directory(4) / CONFIG.name).read_bytes(), CONFIG.read_bytes())
            shutil.copyfile(CONFIG, config)
            module.write_text("# version 2")
            with self.assertRaisesRegex(ValueError, "共享参数"):
                common.already_done(case, 4)
            module.write_text("# version 1")
            self.assertTrue(common.already_done(case, 4))
            (case.directory(4) / CONFIG.name).write_text("modified")
            with self.assertRaisesRegex(ValueError, "Changed outputs"):
                common.already_done(case, 4)


class MockDriverTests(Temporary):
    def test_controller_without_external_programs(self):
        """两残基内存夹具检查三次模板渲染与结果发布。外部程序入口被完全替代。"""
        fw = self.tmp / "mock"
        (self.tmp / "config").mkdir()
        shutil.copyfile(CONFIG, self.tmp / "config" / CONFIG.name)
        engine = self.tmp / "not_executable"
        engine.write_text("mock")
        seq = hashlib.sha256(b"CC").hexdigest()
        case = common.Case(
            dict(
                design_id="mock",
                parent_id="mock",
                h_length="2",
                mutations="",
                n_changes="0",
                endpoint_subdir="mock/parent",
                h_sequence_sha256=seq,
            ),
            {"sha256": seq},
            seq,
            "VHH",
        )
        pdb = {
            ("H", i, " "): driver.PdbResidue("CYX", {"CA": (i, 0, 0), "SG": (2 * i, 0, 0)})
            for i in (1, 2)
        }
        pdb["H", 1, " "].atoms["C"] = (0, 0, 0)
        pdb["H", 2, " "].atoms.update(C=(5, 0, 0), N=(1.3, 0, 0))
        pairs = [tuple(pdb)]
        atoms = ["CA", "SG", "C", "N", "CA", "SG", "C", "OXT", "Na+", "Cl-", "O", "H1", "H2"]
        xyz = [v for x in (1, 2, 0, 1.3, 2, 4, 5, 6, 9, 13, 15, 16, 17) for v in (x, 0, 0)]
        top = Topology(
            atoms,
            ["CYX", "CYX", "Na+", "Cl-", "WAT"],
            [0, 3, 8, 9, 10, 13],
            2,
            [(2, 3, 1.3), (1, 5, 2.0), (6, 7, 1.2)],
            0.0,
        )
        state = SimpleNamespace(
            box=(20, 20, 20, 109.471219, 109.471219, 109.471219), coordinates=xyz, natom=len(atoms)
        )
        cell = Cell(state.box)
        unit = [
            LeapResidue(
                "CYX",
                i + 1,
                {
                    atoms[j]: (j + 1, tuple(xyz[3 * j : 3 * j + 3]))
                    for j in range(top.residue_starts[i], top.residue_starts[i + 1])
                },
            )
            for i in (0, 1)
        ]
        commands = []

        def stub(exe, script, log, work):
            commands.append((work / script).read_text())
            if script == "build.leap.in":
                for name in ["system.inpcrd", "system.prmtop"]:
                    (work / name).write_text("mock")
                (work / "solvated.pdb").write_text("ATOM  ....\n" * len(atoms))
            text = f"Volume: {cell.volume:.6f} A^3 (oct)\nExiting LEaP: Errors = 0; Warnings = 0; Notes = 0."
            log.write_text(text)
            return text

        with (
            # 先导入真实模块再替换根目录，避免缓存的 HIS 表路径指向删除后的夹具。
            patch.object(common.his_review(), "approved_states", return_value={}),
            patch.object(common, "ROOT", fw),
            patch.object(common, "stage_code", return_value=()),
            patch.object(driver, "verify", return_value=fw / "receipt"),
            patch.object(driver, "INSPECT", fw / "inspect.leap.in"),
            patch.object(driver, "BUILD", fw / "build.leap.in"),
            patch.object(driver, "run_leap", side_effect=stub),
            patch.object(driver, "read_prepared_pdb", return_value=(pdb, pairs)),
            patch.object(driver, "read_leap_unit", return_value=(unit, 0, set())),
            patch.object(driver, "read_topology", return_value=top),
            patch.object(driver, "check_restart", return_value=(state, cell)),
        ):
            for i in (2, 3):
                case.directory(i).mkdir(parents=True)
            for path in (driver.INSPECT, driver.BUILD):
                shutil.copyfile(ADI / "4_build" / path.name, path)
            (fw / "receipt").write_text("mock")
            (case.directory(3) / "leap.pdb").write_text("mock")
            write_csv(
                case.directory(2) / "residue_map.csv",
                [
                    dict(
                        pdb_chain="H",
                        pdb_resseq=i,
                        pdb_icode="",
                        resname="CYS",
                        disulfide_partner_pdb=f"H{3 - i}",
                    )
                    for i in (1, 2)
                ],
            )
            args = SimpleNamespace(dry_run=False, executable=str(engine))
            driver.prepare_batch(args)
            self.assertEqual(driver.build(case, args)["status"], "BUILT")
            self.assertEqual(driver.build(case, args)["status"], "SKIP")
            self.assertEqual(len(commands), 3)
            self.assertNotIn("solvateOct", commands[0])
            self.assertIn("solvateOct mol TIP3PBOX 14.0", commands[1])
            self.assertNotIn("addIonsRand", commands[1])
            self.assertIn("addIonsRand mol Na+ 1 Cl- 1", commands[2])
            self.assertIn("bond mol.1.SG mol.2.SG", commands[2])
            self.assertNotIn("@", "".join(commands))
            self.assertEqual(len(read_csv(case.directory(4) / "initial_ions.csv")), 2)
            metrics = json.loads((case.directory(4) / "build_metrics.json").read_text())
            self.assertEqual(metrics["disulfides"], 1)
            self.assertEqual(metrics["config_sha256"], self.cfg.sha256)
            self.assertEqual(metrics["review_codes"], "IMAGE_GAP|INCOMPLETE_SOURCE_TRACE")


if __name__ == "__main__":
    unittest.main()
