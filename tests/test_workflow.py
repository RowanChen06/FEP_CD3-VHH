"""回归测试，覆盖清单、结构转换、本机调度和失败保护。所有写入只在临时目录内进行。"""

import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

from toy import CHECK_TEMPLATES, LAUNCH, entry, make_project

ROOT = Path(__file__).resolve().parents[1]
ADI, NB = ROOT / "ADI-98218_seed_10086", ROOT / "h-NbBCII10"
sys.path[:0] = [str(ADI), str(ADI / "4_build"), str(ADI / "9_endpoint_check")]
from amber_io import Cell, Topology, check_restart
from check_endpoint import interface
from fep_common import Case, cases, his_review, read_csv, write_csv
from md_protocol import last_step, minimum_records
from residues import check_sequence, masks
from run_leap_build import final_commands, salt_pairs

from environment.prepare_environment import framework_dirs


def invoke(*cmd, expected=0, **kw):
    run = subprocess.run(cmd, text=True, capture_output=True, **kw)
    if run.returncode != expected:
        raise AssertionError(f"{cmd}\n{run.stdout}\n{run.stderr}")
    return run


class ManifestTests(unittest.TestCase):
    def test_his_planning_and_mutation_labels_without_coordinates(self):
        selected = cases(SimpleNamespace(all=True, design=None, system="both"), 3)
        pairs = his_review().selection(selected)
        self.assertEqual(len(pairs), 28)
        self.assertEqual(len({x.directory(2) for x in pairs}), 28)
        branch = [his_review().pdb_input(x) for x in pairs if x.name == "p246_f025_rep11"]
        self.assertEqual([x.role for x in branch], ["bound", "free"])
        for item in branch:
            self.assertEqual(item.labels, {("H", 105): "S105H"})
            self.assertEqual(item.path.name, "system.pdb")

    def test_framework_scripts_identical(self):
        def sources(root):
            return {
                p.relative_to(root): p.read_bytes()
                for pattern in ("*.py", "[0-9]*_*/*.py", "[0-9]*_*/*.in")
                for p in root.glob(pattern)
            }

        # 同时覆盖第 10、11 步，不限制框架数量，也不要求新目录已有计算结果。
        projects = [fw for fw in framework_dirs(ROOT) if (fw / "local_runtime.py").is_file()]
        self.assertTrue(projects)
        template = sources(projects[0])
        for stage in range(12):
            self.assertIn(entry(projects[0], stage).relative_to(projects[0]), template)
        for fw in projects[1:]:
            with self.subTest(framework=fw.name):
                self.assertEqual(sources(fw), template)

    def test_archived_endpoint_counts_and_launchers(self):
        for fw, count, h in ((ADI, 14, 118), (NB, 10, 119)):
            with self.subTest(framework=fw.name):
                for i in range(10):
                    plan = invoke(sys.executable, "-B", entry(fw, i), "--all", "--dry-run").stdout
                    self.assertIn(f"{count if not i else count * 2} selected, 0 unsuccessful", plan)
                    self.assertNotRegex(plan, r"@[A-Z0-9_]+@|OKT3|C105S|6_HIE|af3_")
                    if i in (5, 6, 7, 8):
                        self.assertIn(f":1-84,86-189,191-{190 + h}@N,CA,C,O,OXT", plan)
                        self.assertIn(f":1-{h}@N,CA,C,O,OXT", plan)
                        self.assertIn("min4.rst7", plan)
                        self.assertNotIn("min3.rst7", plan)
                    if i == 5:
                        self.assertIn("ntmin = 2, maxcyc = 5000, drms = 0.001, dx0 = 0.001,", plan)
                        self.assertIn("-c min.rst7 -ref system.inpcrd -> min3_sd.rst7", plan)
                        self.assertIn("-c min3_sd.rst7 -ref system.inpcrd -> min4.rst7", plan)
                        self.assertIn(
                            "ntmin = 1, maxcyc = 1000, ncyc = 50, drms = 0.001, dx0 = 0.0001,", plan
                        )
                    if i == 6:
                        self.assertIn("6_min_check/min4/", plan)
                        self.assertIn("trajin min3_sd.rst7\ntrajin min4.rst7", plan)
                    if i in (7, 8):
                        self.assertNotIn("min3_sd.rst7", plan)
                        self.assertIn("-ref min4.rst7", plan)
                    if i == 7:
                        self.assertIn("-c min4.rst7 -ref min4.rst7", plan)
                    env = dict(
                        os.environ,
                        FEP_PYTHON=sys.executable,
                        AMBER_ENV="",
                        PMEMD="pmemd.cuda",
                        PMEMD_MIN="pmemd.cuda",
                        FEP_CONFIG=str(ROOT / "environment/server.env"),
                    )
                    launched = invoke(
                        "bash",
                        ROOT / "run_fep.sh",
                        fw.name,
                        str(i),
                        "--all",
                        "--dry-run",
                        env=env,
                        cwd="/tmp",
                    )
                    self.assertEqual(launched.stdout.splitlines()[-1], plan.splitlines()[-1])

    def test_kept_and_aliases(self):
        for fw in framework_dirs(ROOT):
            if not (fw / "0_initial_CIF/structure_sources.csv").is_file():
                continue
            rows = read_csv(fw / "design_manifest.csv")
            n = sum(r["role"] == "parent" or r["keep"] == "1" for r in rows)
            plan = invoke(sys.executable, entry(fw, 0), "--kept", "--dry-run").stdout
            self.assertIn(f"{n} selected", plan)
            self.assertNotIn("af3_", plan)
            for role in {r["role"] for r in rows} - {"parent", "representative"}:
                name = next(r["design_id"] for r in rows if r["role"] == role)
                output = invoke(sys.executable, entry(fw, 1), "--design", name, "--dry-run", expected=2)
                self.assertIn("no independent endpoint", output.stderr)
            invoke(sys.executable, entry(fw, 5), "--design", rows[0]["design_id"], expected=2)

    @unittest.skipUnless(os.environ.get("RFD4_CHECKOUT"), "optional read-only input audit")
    def test_external_archive_read_only(self):
        for fw in (ADI, NB):
            invoke(
                sys.executable,
                entry(fw, 0),
                "--kept",
                "--rfd4-root",
                os.environ["RFD4_CHECKOUT"],
                "--check-only",
            )


class FormatTests(unittest.TestCase):
    def test_multi_edit_sequence(self):
        import hashlib

        def hashed(seq):
            return hashlib.sha256(seq.encode()).hexdigest()

        case = Case(
            dict(
                design_id="example",
                h_length=4,
                h_sequence_sha256=hashed("TCCH"),
                mutations="A1T L4H",
                n_changes=2,
            ),
            {},
            hashed("ACCL"),
            "VHH",
        )
        self.assertEqual(check_sequence(case, "TCCH"), {1: "A1T", 4: "L4H"})
        self.assertEqual(masks(case)["SOLUTE"], ":1-4")
        with self.assertRaises(ValueError):
            check_sequence(replace(case, parent_hash=hashed("ACCG")), "TCCH")

    def test_salt_and_neutralization(self):
        self.assertEqual(salt_pairs(100000), 9)
        self.assertIn("Na+ 0", final_commands(-2, 9))
        self.assertIn("Cl- 0", final_commands(2, 9))
        self.assertNotIn(" 0\n", final_commands(0, 9))

    def test_log_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "test.out"
            log.write_text("NSTEP = 500000\nNSTEP = 100\n")
            with self.assertRaises(ValueError):
                last_step(log, 500000)
            log.write_text("NSTEP = 500000\nTEMP(K) = NaN\n")
            with self.assertRaises(ValueError):
                last_step(log, 500000)
            with self.assertRaises(ValueError):
                minimum_records(log)

    def test_periodic_cell_and_neighbor_list(self):
        rng = random.Random(9)
        for angle in (90, 109.471219):
            cell = Cell((40, 40, 40, angle, angle, angle))
            xyz = [0.1, 0.0, 0.0, *[rng.uniform(-40, 40) for _ in range(90)], 39.9, 0.0, 0.0]
            self.assertAlmostEqual(cell.distance(xyz, 0, 31), 0.2)
            top = Topology(["CA"] * 32, ["ALA", "ALA"], [0, 16, 32], 2, [], 0)
            rows = [dict(resname="ALA", pdb_chain=ch, pdb_resseq=1) for ch in ("E", "H")]
            distances = [cell.distance(xyz, i, j) for i in range(16) for j in range(16, 32)]
            n, d, _ = interface(top, rows, cell, xyz)
            self.assertEqual(n, sum(x <= 4 for x in distances))
            self.assertAlmostEqual(d, min(distances))
        with self.assertRaises(ValueError):
            Cell((5, 5, 5, 0, 0, 0))

    def test_incomplete_restart_and_wrong_time(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "toy.rst7"
            top = Topology(["N", "C"], [], [], 0, [], 0)

            def write(n, time):
                fields = [0.0] * n + [20.0, 20.0, 20.0, 90.0, 90.0, 90.0]
                path.write_text(f"toy\n2 {time}\n" + "".join(f"{x:12.7f}" for x in fields) + "\n")

            for n, t in ((5, 2200), (6, 2200), (12, 1200)):
                write(n, t)
                with self.assertRaises(ValueError):
                    check_restart(path, top, 2200)
            write(12, 2200)
            self.assertTrue(check_restart(path, top, 2200)[0].velocities)


class ToyTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="VHH script test ")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve() / "test_project"
        make_project(ADI, self.root)
        self.review = self.root / "3_leap_pdb/his_review.csv"
        mock = self.root / "his_stub"
        shutil.copyfile(Path(__file__).with_name("mock_his.py"), mock)
        mock.chmod(0o700)
        stub = self.root / "engine_stub"
        shutil.copyfile(Path(__file__).with_name("mock_engine.py"), stub)
        stub.chmod(0o700)
        shutil.copyfile(Path(__file__).with_name("synthetic_nc.py"), self.root / "synthetic_nc.py")
        smi = self.root / "fake_gpu_query"
        smi.write_text("#!/bin/sh\necho '0, GPU-a0, 0, 0'\necho '1, GPU-a1, 0, 0'\n")
        smi.chmod(0o700)
        self.env = dict(
            os.environ,
            PROPKA=str(mock),
            REDUCE=str(mock),
            REDUCE_HET_DICT="",
            FEP_HIS_PH="7.35",
            HIS_TEST_DIR=str(self.root),
            PMEMD=str(stub),
            PMEMD_MIN=str(stub),
            VHH_TEMPORARY_TEST=str(self.root),
            FEP_NVIDIA_SMI=str(smi),
            FEP_GPU_IDS="0,1",
            CUDA_VISIBLE_DEVICES="0,1",
            FEP_GPU_LOCK_DIR=str(self.root / "locks"),
            FEP_CPU_JOBS="2",
        )

    def stage(self, stage, expected=0, mode="--run", extra=()):
        opts = ["--rfd4-root", str(self.root)] if stage == 0 else []
        return invoke(
            sys.executable,
            "-B",
            "-c",
            LAUNCH,
            entry(self.root, stage),
            "--all",
            mode,
            *opts,
            *extra,
            cwd=self.root,
            env=self.env,
            expected=expected,
        )

    def output(self, stage, bound=True):
        directory = entry(self.root, stage).parent
        if stage == 6:
            directory /= "min4"
        return directory / ("CD3-VHH" if bound else "VHH") / "toy/parent"

    def test_source_integrity_and_no_fallback(self):
        text = (self.root / "toy_generated.cif").read_bytes()
        self.stage(0)
        folder = self.root / "0_initial_CIF/toy/parent"
        (folder / "af3_apo_refolded.cif").write_bytes(text)
        (folder / "generated.cif").write_bytes(text + b"\n")
        self.assertIn("Wrong SHA-256", self.stage(1, expected=1).stderr)
        self.assertFalse((self.output(1) / "structure.cif").exists())

    def test_modified_script_is_detected_without_overwrite(self):
        self.stage(0)
        self.stage(1)
        old = (self.output(1) / "structure.cif").read_bytes()
        with entry(self.root, 1).open("a") as stream:
            stream.write("\n# changed script\n")
        self.assertIn("Changed inputs", self.stage(1, expected=1).stderr)
        self.assertEqual(old, (self.output(1) / "structure.cif").read_bytes())

    def test_missing_build_does_not_allocate_gpu(self):
        self.env["FEP_NVIDIA_SMI"] = "/gpu-query-must-not-run"
        result = self.stage(5, expected=1)
        self.assertIn("缺少第 4 步", result.stderr)
        self.assertNotIn("gpu-query-must-not-run", result.stderr)
        self.assertFalse((self.root / "locks").exists())

    def approve_disulfides(self):
        self.stage(2, mode="--suggest")
        table = self.root / "2_pdb/disulfide_review.csv"
        rows = read_csv(table)
        for row in rows:
            row["confirmed"] = "YES"
        write_csv(table, rows)
        return table, rows

    def prepare_initial_pair(self):
        self.stage(0)
        self.stage(1)
        self.approve_disulfides()
        self.stage(2)

    def test_disulfide_gate_before_pdb_and_his(self):
        self.stage(0)
        self.stage(1)
        self.assertIn("先执行第 2 步", self.stage(2, expected=2).stderr)
        self.stage(2, mode="--suggest", extra=["--system", "VHH"])
        base = self.root / "2_pdb"
        review = base / "disulfide_review.csv"
        self.assertEqual([r["pair"] for r in read_csv(review)], ["D23-D24", "E24-E25", "H2-H3"])
        self.assertEqual(len(read_csv(base / "disulfide_details.csv")), 4)
        self.assertFalse(list(base.rglob("system.pdb")))
        self.assertIn("尚未确认", self.stage(2, mode="--check-review", expected=2).stderr)
        self.assertIn("尚未确认", self.stage(2, expected=2).stderr)
        table, rows = self.approve_disulfides()
        rows[-1]["manual_decision"] = "HOLD"
        write_csv(table, rows)
        self.assertIn("HOLD", self.stage(2, expected=2).stderr)
        self.assertFalse(list(base.rglob("system.pdb")))
        rows[-1].update(manual_decision="KEEP", note="仅限测试")
        write_csv(table, rows)
        self.stage(2, mode="--check-review", extra=["--verify-all"])
        self.assertFalse(list(base.rglob("system.pdb")))
        self.stage(2)
        pdbs = list(base.rglob("system.pdb"))
        self.assertEqual(len(pdbs), 2)
        originals = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in pdbs}
        self.assertIn("2 verified and skipped", self.stage(2).stdout)
        rows[0]["confirmed"] = "PENDING"
        write_csv(table, rows)
        self.stage(2, mode="--suggest")
        self.assertEqual(read_csv(table), rows)
        self.assertIn("尚未确认", self.stage(2, expected=2).stderr)
        self.assertIn("尚未确认", self.stage(3, mode="--suggest", expected=2).stderr)
        self.assertIn("尚未确认", self.stage(3, expected=2).stderr)
        self.assertIn("尚未确认", self.stage(4, expected=2).stderr)
        self.assertFalse((self.root / "calls.log").exists())
        self.assertFalse(self.review.exists())
        self.assertFalse(list(self.root.rglob("leap.pdb")))
        self.assertEqual(originals, {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in pdbs})
        pdbs[0].write_bytes(b"changed")
        self.assertIn("Changed outputs", self.stage(2, mode="--suggest", expected=2).stderr)
        self.assertEqual(read_csv(table), rows)

    def approve(self):
        self.stage(3, mode="--suggest")
        rows = read_csv(self.review)
        for row in rows:
            row["confirmed"] = "YES"
        write_csv(self.review, rows)
        return rows

    def test_check_review_never_writes_pdb(self):
        self.prepare_initial_pair()
        self.stage(3, mode="--suggest")
        self.assertIn("尚未确认", self.stage(3, mode="--check-review", expected=2).stderr)
        rows = self.approve()
        self.env["PROPKA"] = self.env["REDUCE"] = "/must-not-be-used"
        self.assertEqual([r["scope"] for r in rows], ["SHARED"] * 2 + ["INDIVIDUAL"] * 2)
        self.assertIn("未生成 LEaP PDB", self.stage(3, mode="--check-review").stdout)
        rows[-1]["manual_state"] = "HID"
        write_csv(self.review, rows)
        check = self.stage(3, mode="--check-review", extra=["--system", "VHH"], expected=2)
        self.assertIn("两支最终状态不一致", check.stderr)
        for bound in (True, False):
            for filename in (
                "leap.pdb",
                "templates.csv",
                "his_decisions.json",
                "leap_pdb.complete.json",
            ):
                self.assertFalse((self.output(3, bound) / filename).exists())

    def test_approval_gate_and_template_selection(self):
        self.prepare_initial_pair()
        self.assertIn("先生成建议", self.stage(3, expected=2).stderr)
        self.stage(3, mode="--suggest")
        self.assertEqual(len(read_csv(self.review)), 4)
        self.assertFalse((self.output(3) / "leap.pdb").exists())
        self.assertIn("尚未确认", self.stage(3, expected=2).stderr)
        rows = self.approve()
        self.assertEqual(len((self.root / "calls.log").read_text().splitlines()), 4)
        # 每支独立评估。最后一个位点未确认时，第一支也不能留下 LEaP 文件。
        rows[-1]["confirmed"] = "PENDING"
        write_csv(self.review, rows)
        self.stage(3, expected=2)
        self.assertFalse((self.output(3) / "leap.pdb").exists())
        rows[-1].update(confirmed="YES", manual_state="HID")
        write_csv(self.review, rows)
        self.assertIn("两支最终状态不一致", self.stage(3, expected=2, extra=["--system", "VHH"]).stderr)
        for row in rows:
            row["manual_state"] = {"D": "HIP", "H": "HID"}.get(row["chain"], "")
        write_csv(self.review, rows)
        self.stage(3, mode="--suggest")
        self.assertEqual(rows, read_csv(self.review))
        self.env["PROPKA"] = self.env["REDUCE"] = "/must-not-be-used"
        self.stage(3)
        expected = {"D": "HIP", "E": "HIE", "H": "HID"}
        for bound in (True, False):
            folder = self.output(3, bound)
            mapping = {
                r["chain"]: r["template"]
                for r in read_csv(folder / "templates.csv")
                if r["resname"] == "HIS"
            }
            self.assertEqual(mapping, expected if bound else {"H": "HID"})
            for line in (folder / "leap.pdb").read_text().splitlines():
                if line.startswith("ATOM") and line[12:16].strip() == "NE2":
                    self.assertEqual(line[17:20], expected[line[21]])
        invoke(
            sys.executable,
            "-B",
            "-c",
            CHECK_TEMPLATES,
            entry(self.root, 4),
            cwd=self.root,
            env=self.env,
        )
        rows[0]["manual_state"] = "HIE"
        write_csv(self.review, rows)
        self.assertIn("不符", self.stage(3, expected=2).stderr)
        self.assertIn("不符", self.stage(3, mode="--status", expected=1).stderr)

    def test_coordinates_mapping_and_stale_output(self):
        self.prepare_initial_pair()
        self.approve()
        self.stage(3)
        self.assertIn("SKIP verified", self.stage(3).stdout)
        self.assertEqual(
            json.loads((self.output(1) / "source.json").read_text())["source_qc"]["zero_occupancy"],
            ["H1.CB"],
        )
        for stage, filename in ((2, "system.pdb"), (3, "leap.pdb")):

            def h_lines(bound, stage=stage, filename=filename):
                lines = (self.output(stage, bound) / filename).read_text().splitlines()
                return [line[12:] for line in lines if line.startswith("ATOM") and line[21] == "H"]

            self.assertTrue(h_lines(False))
            self.assertEqual(h_lines(True), h_lines(False))
        rows = read_csv(self.output(2) / "residue_map.csv")
        self.assertEqual([r["resname"] for r in rows].count("NME"), 2)
        self.assertTrue(all(not r["amber_resseq"] for r in rows))
        self.assertEqual(rows[0]["rfd4_resseq"], "1")
        self.assertEqual(rows[0]["pdb_resseq"], "22")
        self.assertIn("HIE", (self.output(3) / "leap.pdb").read_text())
        (self.output(3) / "leap.pdb").write_text("modified")
        self.assertIn("Changed outputs", self.stage(3, expected=2).stderr)
        self.assertEqual((self.output(3) / "leap.pdb").read_text(), "modified")

    @unittest.skipUnless(
        os.environ.get("VHH_TEST_AMBERTOOLS") == "1", "optional tleap/cpptraj smoke test"
    )
    def test_toy_handoff_without_md(self):
        for stage in range(10):
            if stage == 2:
                self.approve_disulfides()
            if stage == 3:
                self.approve()
            if stage == 6:
                # 临时夹具保留原坐标，故意存在短接触，显式验证复核后才能继续。
                self.stage(6, expected=1)
                path = self.root / "6_min_check/min4/min_review.csv"
                rows = read_csv(path)
                self.assertTrue(rows)
                for row in rows:
                    row.update(decision="APPROVE", reason="synthetic fixture")
                write_csv(path, rows)
            else:
                self.stage(stage)
        for bound in (True, False):
            report = read_csv(self.output(9, bound) / "endpoint_check.csv")[0]
            self.assertEqual(report["status"], "PASS")
            self.assertEqual(int(report["disulfides"]), 3 if bound else 1)
            self.assertEqual((self.output(6, bound) / "interface_ca_rmsd.dat").exists(), bound)
            self.assertTrue((self.output(6, bound) / "link_geometry.csv").is_file())
        self.env["FEP_NVIDIA_SMI"] = "/no-gpu-query-for-completed-tasks"
        self.assertIn("SKIP verified npt3", self.stage(8).stdout)
        (self.output(8) / "npt3.rst7").write_text("incomplete")
        self.stage(9, expected=1)
        self.assertEqual(read_csv(self.output(9) / "endpoint_check.csv")[0]["status"], "FAIL")
        self.assertEqual(read_csv(self.output(9, False) / "endpoint_check.csv")[0]["status"], "PASS")


if __name__ == "__main__":
    unittest.main()
