"""续跑、选版与第 10 步交接。模拟文件只在临时目录中生成，不启动任何外部程序。"""

import json
import sys
import unittest
from contextlib import nullcontext
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "ADI-98218_seed_10086"), str(REPO), str(REPO / "tests")]

import fep_common as common
import numpy as np
import test_md_protocol as fixtures
from amber_io import read_restart
from synthetic_nc import make_trajectory

from hybrid_topology import cli as hybrid_cli
from hybrid_topology import records
from md_workflow import endpoints, extension, extension_export, segments, selection

try:
    from netCDF4 import Dataset
except ImportError:
    from scipy.io import netcdf_file as Dataset


class Extension(unittest.TestCase):
    def setUp(self):
        self.addCleanup(setattr, common, "STRICT_VERIFY", common.STRICT_VERIFY)
        f = self.f = fixtures.Handoff("test_review_and_heating_chain")
        self.addCleanup(f.doCleanups)
        f.setUp()
        f.segment(5)
        self.assertEqual(f.inspect(), "PASS")
        f.segment(7)
        f.segment(8)
        self.case = f.case
        endpoints.prepare(f.args)
        self.assertEqual(endpoints.check(f.case, f.args)["status"], "PASS")
        self.base = segments.segment(f.case)
        self.target = segments.segment(f.case, "ext01_2ns")
        self.history = {
            path: (common.stamp(path), common.digest(path))
            for path in [*self.base.directory.glob("*.*"), self.base.report]
        }
        self.calls = []
        for mock in (
            patch.object(common, "cases", return_value=[f.case]),
            patch.object(common, "disulfide_review"),
            patch.object(extension, "workers", return_value=nullcontext(["GPU-a0"])),
            patch.object(extension, "engine", return_value="fake"),
            patch("subprocess.run", side_effect=self.fake),
        ):
            f.start_patch(mock)

    def tearDown(self):
        for path, stamp in self.history.items():
            self.assertEqual((common.stamp(path), common.digest(path)), stamp)

    def fake(self, cmd, cwd, **kwargs):
        if cmd[0] == "git":
            return SimpleNamespace(returncode=0, stdout="a" * 40)
        self.assertEqual(cmd[0], "fake")
        opts = dict(zip(cmd[1::2], cmd[2::2], strict=True))
        self.assertNotIn("-ref", opts)
        self.assertTrue((cwd / opts["-c"]).is_file())
        self.assertTrue((cwd / opts["-p"]).is_file())
        params = {"ext01.in": ("npt3.rst7", 4200, 400), "ext02.in": ("ext01.rst7", 4700, 100)}
        source, end, frames = params[opts["-i"]]
        self.assertEqual(opts["-c"], source)
        self.calls.append(opts["-i"])
        steps = frames * 2500
        mdin = (cwd / opts["-i"]).read_text()
        for item in ("irest = 1", "ntx = 5", "ntr = 0", f"nstlim = {steps}", "dt = 0.002"):
            self.assertIn(item, mdin)
        (cwd / opts["-o"]).write_text(f"NSTEP = {steps}\n")
        (cwd / opts["-inf"]).write_text("synthetic")
        restart = cwd / opts["-r"]
        restart.write_text(self.f.coordinates(end))
        xyz = np.asarray(read_restart(restart).coordinates).reshape(15, 3)
        self.trajectory(cwd / opts["-x"], xyz, end, frames)
        return SimpleNamespace(returncode=0)

    @staticmethod
    def trajectory(path, xyz, end=4200, frames=400):
        make_trajectory(path, len(xyz), frames, end, 5)
        with Dataset(str(path), "a") as data:
            data.variables["coordinates"][:] = np.tile(xyz, (frames, 1, 1))
            data.variables["cell_lengths"][:] = np.full((frames, 3), 40)

    def cli(self, stage, *flags):
        argv = ["test", "--design", self.case.name, "--system", self.case.system, "--verify-all"]
        if stage == 8:
            argv.append("--extend")
        with patch.object(sys, "argv", argv + list(flags)):
            return common.main(stage, self.fail, "test")

    def edit(self, stage, **values):
        path = segments.table(stage)
        rows = common.read_csv(path)
        rows[-1].update(values)
        common.write_csv(path, rows)

    def extend(self):
        self.assertEqual(self.cli(8, "--suggest"), 0)
        self.edit(8, decision="EXTEND", reason="fixture")
        self.assertEqual(self.cli(8, "--run"), 0)

    def test_plan_and_reruns_preserve_npt3_and_protect_incomplete_work(self):
        self.assertEqual(selection.selected(self.case), self.base)
        self.assertEqual(self.cli(8, "--suggest", "--duration-ps", "2000"), 0)
        self.assertEqual(self.cli(8, "--dry-run"), 0)
        with self.assertRaises(SystemExit):
            self.cli(8, "--run")
        self.assertFalse(self.target.directory.exists())
        self.edit(8, decision="EXTEND", reason="test")
        with self.assertRaisesRegex(ValueError, "未完成"):
            records.endpoint_paths(self.case)
        self.assertEqual(selection.selected(replace(self.case, system="CD3-VHH")).version, "npt3")
        plan = segments.table(8)
        stamp = common.stamp(plan)
        self.assertEqual(self.cli(8, "--suggest"), 0)
        self.assertEqual(common.stamp(plan), stamp)
        self.assertEqual(self.cli(8, "--run", "--jobs", "2"), 0)
        meta = json.loads(self.target.record.read_text())
        self.assertEqual(meta["blocks_1based"], [[1, 100], [101, 200], [201, 300], [301, 400]])
        self.assertEqual(meta["start_ps"], 2200)
        self.assertEqual(meta["parameters"]["end_ps"], 4200)
        self.assertEqual(meta["restart_sha256"], common.digest(self.base.file("rst7")))
        self.assertEqual(meta["source_sha256"], common.digest(self.base.record))
        self.assertFalse(self.target.report.exists())
        with patch.object(extension, "workers", side_effect=AssertionError):
            self.assertEqual(self.cli(8, "--status"), 0)
            self.assertEqual(self.cli(8, "--run"), 0)
        self.edit(8, duration_ps="500")
        with self.assertRaises(SystemExit):
            self.cli(8, "--run")
        self.edit(8, duration_ps="2000")
        self.target.record.unlink()
        with self.assertRaises(SystemExit):
            self.cli(8, "--run")
        self.assertTrue(self.target.file("rst7").exists())
        self.assertEqual(self.calls, ["ext01.in"])

    def test_confirmation_selects_report_restart_and_full_trajectory_together(self):
        self.extend()
        with self.assertRaises(ValueError):
            records.endpoint_paths(self.case)
        self.assertEqual(self.cli(9, "--extension", self.target.version, "--status"), 0)
        self.assertFalse(self.target.report.exists())
        self.assertEqual(self.cli(9, "--extension", self.target.version, "--run"), 0)
        proposal = common.read_csv(segments.table(9))[0]
        self.assertEqual(proposal["decision"], "PENDING")
        self.assertEqual(proposal["candidates"], "npt3=PASS|ext01_2ns=PASS")
        with self.assertRaisesRegex(ValueError, "人工确认"):
            records.verify_endpoint(self.case, Mock())
        self.edit(9, decision="APPROVE", selected="npt3", reason="prefer original")
        records.verify_endpoint(self.case, Mock())
        self.assertEqual(records.endpoint_paths(self.case)[-1], self.base.report)
        self.edit(9, selected=self.target.version, reason="verified")
        self.assertEqual(self.cli(9, "--check-review"), 0)
        self.assertEqual(
            records.endpoint_paths(self.case)[-3:],
            (self.target.record, self.target.file("rst7"), self.target.report),
        )
        self.assertEqual(
            records.trajectory_digest(self.case), common.digest(self.target.file("nc"))
        )
        saved = [common.stamp(p) for p in (self.target.report, segments.table(9))]
        self.assertEqual(self.cli(9, "--extension", self.target.version, "--run"), 0)
        self.assertEqual(saved, [common.stamp(p) for p in (self.target.report, segments.table(9))])
        self.edit(9, selected="ext99_2ns")
        with self.assertRaisesRegex(ValueError, "没有通过"):
            selection.selected(self.case)
        self.edit(9, selected=self.target.version)
        self.edit(8, source_sha256="a" * 64)
        with self.assertRaisesRegex(ValueError, "来源"):
            records.endpoint_paths(self.case)

    def test_batch_selection_skips_unextended_legs_and_waits_for_actual_report(self):
        self.extend()
        other = replace(self.case, system="CD3-VHH")
        with patch.object(common, "cases", return_value=[other, self.case]):
            with patch.object(sys, "argv", ["test", "--all", "--suggest"]):
                self.assertEqual(selection.main(), 0)
        rows = common.read_csv(segments.table(9))
        self.assertEqual([r["system"] for r in rows], ["VHH"])
        self.assertIn("ext01_2ns=MISSING", rows[0]["candidates"])
        self.edit(9, selected="npt3", decision="APPROVE", reason="temporary")
        with self.assertRaisesRegex(ValueError, "未检查"):
            records.endpoint_paths(self.case)
        self.assertEqual(selection.selected(other).version, "npt3")

    def test_queued_selection_rechecks_decisions_but_parses_each_report_once(self):
        self.extend()
        self.cli(9, "--extension", self.target.version, "--run")
        self.edit(9, decision="APPROVE", selected=self.target.version, reason="verified")
        selection._report.cache_clear()
        with patch.object(selection, "read_csv", wraps=common.read_csv) as read:
            choice = records.verify_endpoint(self.case, Mock())
            self.assertEqual(choice.target, self.target)
            choice.check_unchanged()
            self.edit(9, reason="updated explanation")
            choice.check_unchanged()
            self.edit(9, selected="npt3")
            with self.assertRaisesRegex(ValueError, "末态选择"):
                choice.check_unchanged()
            self.edit(9, decision="HOLD", selected=self.target.version)
            with self.assertRaisesRegex(ValueError, "人工确认"):
                choice.check_unchanged()
            self.assertEqual(read.call_count, 2)
            self.edit(9, decision="APPROVE")
            self.target.report.write_bytes(self.target.report.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "证据变化"):
                choice.check_unchanged()
            self.assertEqual(read.call_count, 3)

    def test_withdrawn_choice_blocks_water_suggestions_during_scan(self):
        self.extend()
        self.cli(9, "--extension", self.target.version, "--run")
        self.edit(9, decision="APPROVE", selected=self.target.version, reason="ready")
        choice = selection.confirmation(self.case)
        plan = SimpleNamespace(
            a=self.case,
            b=self.case,
            identity={},
            directory=self.f.tmp / "hybrid",
            flags=[],
            workspace=self.f.tmp,
        )
        for endpoint in (0, 1):
            approvals = [Mock(), Mock()]
            approvals[endpoint] = choice
            self.edit(9, decision="APPROVE")
            with (
                self.subTest(endpoint=endpoint),
                patch.object(hybrid_cli, "HERE", self.f.tmp),
                patch.object(hybrid_cli, "endpoint_paths", return_value=(self.target.report,)),
                patch.object(hybrid_cli, "verify_endpoint", side_effect=approvals),
                patch.object(hybrid_cli, "identity", return_value={}),
                patch.object(hybrid_cli, "approve_sidechain"),
                patch.object(hybrid_cli.Source, "collect", return_value={}),
                patch.object(
                    hybrid_cli.Source, "scan", side_effect=lambda _: self.edit(9, decision="HOLD")
                ),
                patch.object(hybrid_cli.Source, "finish", side_effect=AssertionError),
            ):
                row = hybrid_cli.group([plan], {}, "suggest", False, waters=Mock())[0]
                self.assertEqual(row["status"], "FAIL")
                self.assertIn("人工确认", row["error"])
                self.assertNotIn("water_proposal", row)
                self.assertFalse(plan.directory.exists())

    def test_new_extension_or_removed_explicit_choice_blocks_waiting_work(self):
        self.cli(9, "--suggest")
        self.edit(9, decision="APPROVE", selected="npt3", reason="verified")
        choice = selection.confirmation(self.case)
        segments.table(9).unlink()
        with self.assertRaisesRegex(ValueError, "末态选择"):
            choice.check_unchanged()
        automatic = selection.confirmation(self.case)
        self.cli(8, "--suggest")
        self.edit(8, decision="EXTEND", reason="continue")
        with self.assertRaisesRegex(ValueError, "未完成"):
            automatic.check_unchanged()

    def test_repeat_extension_blocks_previous_approval_and_remembers_history(self):
        self.extend()
        self.cli(9, "--extension", self.target.version, "--run")
        self.edit(9, selected="npt3", decision="APPROVE", reason="first")
        flag = ("--source", self.target.version)
        self.cli(8, "--suggest", *flag, "--duration-ps", "500")
        self.edit(8, decision="EXTEND", reason="second")
        with self.assertRaisesRegex(ValueError, "未完成"):
            selection.selected(self.case)
        self.assertEqual(self.cli(8, "--run", *flag), 0)
        name = "ext02_500ps"
        self.assertEqual(self.calls, ["ext01.in", "ext02.in"])
        self.assertEqual(segments.checked(self.case, name)[1]["end_ps"], 4700)
        self.assertEqual(self.cli(9, "--extension", name, "--run"), 0)
        saved = common.read_csv(segments.table(9))
        self.assertEqual([r["decision"] for r in saved], ["APPROVE", "PENDING"])
        with self.assertRaisesRegex(ValueError, "人工确认"):
            records.endpoint_paths(self.case)
        self.edit(9, selected=name, decision="APPROVE", reason="latest")
        self.target.file("out").write_text("changed")
        with self.assertRaisesRegex(ValueError, "未通过"):
            records.verify_endpoint(self.case, Mock())

    def test_only_passing_verified_evidence_can_be_selected(self):
        self.extend()
        self.cli(9, "--extension", self.target.version, "--run")
        self.edit(9, selected=self.target.version, decision="APPROVE", reason="synthetic")
        rows = common.read_csv(self.target.report)
        rows[0]["status"] = "REVIEW"
        common.write_csv(self.target.report, rows)
        with self.assertRaisesRegex(ValueError, "证据变化"):
            records.endpoint_paths(self.case)
        self.assertEqual(self.cli(9, "--suggest"), 0)
        self.edit(9, selected=self.target.version, decision="APPROVE", reason="test")
        with self.assertRaisesRegex(ValueError, "没有通过"):
            records.endpoint_paths(self.case)
        before = common.stamp(self.target.report)
        self.assertEqual(self.cli(9, "--extension", self.target.version, "--run"), 1)
        self.assertEqual(common.stamp(self.target.report), before)

    def test_partial_export_only_rolls_back_its_own_link(self):
        directory = self.f.tmp / "copies"
        work = directory / "work"
        work.mkdir(parents=True)
        parm, nc = directory / "copy.prmtop", directory / "copy.nc"
        for path in (parm, nc):
            (work / path.name).write_text("new")
        nc.write_text("keep trajectory")
        with self.assertRaises(FileExistsError):
            extension_export._publish_pair(work, parm, nc)
        self.assertFalse(parm.exists())
        self.assertEqual(nc.read_text(), "keep trajectory")
        parm.write_text("keep topology")
        with self.assertRaises(FileExistsError):
            extension_export._publish_pair(work, parm, nc)
        self.assertEqual(parm.read_text(), "keep topology")
        self.assertEqual(nc.read_text(), "keep trajectory")

    def test_export_reuses_complete_copies_and_rejects_damage(self):
        self.extend()
        target = self.target
        stripped = replace(
            self.f.top,
            atom_names=self.f.top.atom_names[:12],
            residue_names=["CYX", "CYX"],
            residue_starts=[0, 6, 12],
        )
        xyz = np.asarray(read_restart(target.file("rst7")).coordinates).reshape(15, 3)

        def strip(cmd, cwd, input, **kwargs):
            self.assertIn("trajin ext01.nc", input)
            self.assertIn("strip :WAT,HOH,TIP3,TIP3P", input)
            (cwd / "ext01_solute_ions.prmtop").write_text("synthetic")
            self.trajectory(cwd / "ext01_solute_ions.nc", xyz[:12])
            return SimpleNamespace(returncode=0, stdout="", stderr="")

        def read(path):
            return stripped if path.name.startswith("ext01") else self.f.top

        with (
            patch.object(extension_export, "read_topology", side_effect=read),
            patch.object(extension_export, "engine", return_value="mock"),
            patch("subprocess.run", side_effect=strip) as external,
        ):
            self.assertEqual(self.cli(8, "--export"), 0)
            self.assertEqual(self.cli(8, "--export"), 0)
            nc = target.directory / "ext01_solute_ions.nc"
            with Dataset(str(nc), "a") as data:
                data.variables["coordinates"][4, 2, 0] = -1
            with self.assertRaises(SystemExit):
                self.cli(8, "--export")
            external.assert_called_once()
        self.assertEqual(self.calls, ["ext01.in"])
        with Dataset(str(target.file("nc")), "a") as data:
            data.variables["coordinates"][0, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "异常值"):
            extension.verify_frames(
                target.file("nc"),
                self.f.top,
                read_restart(target.file("rst7")),
                json.loads(target.record.read_text())["parameters"],
            )
        with self.assertRaisesRegex(ValueError, "已改变"):
            segments.checked(self.case, target.version)

    def test_reject_invalid_spans_paths_and_duplicate_decisions(self):
        for name in ("ext01_2000ps", "../npt3", "ext00_1ns", "ext01_0ns", "newest"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                segments.parse(name)
        for span in ("0", "11"):
            with self.assertRaises(SystemExit):
                self.cli(8, "--suggest", "--duration-ps", span)
        self.assertFalse(segments.table(8).exists())
        self.cli(8, "--suggest")
        path = segments.table(8)
        common.write_csv(path, common.read_csv(path) * 2)
        with self.assertRaisesRegex(ValueError, "重复"):
            selection.selected(self.case)
