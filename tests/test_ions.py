"""第 10 步离子复核测试。只在临时目录使用合成的轨迹、端点和人工决定。"""

import json
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "ADI-98218_seed_10086"), str(REPO)]

import fep_common as common

from hybrid_topology import cli, config, plan, records, water_review
from hybrid_topology import ion_review as review

try:
    from hybrid_toy import (
        clear_solvent,
        confirm_clear,
        confirmed_end,
        fixture,
        write_bath,
    )
except ImportError:
    HAVE_PARMED = False
else:
    HAVE_PARMED = True
    from hybrid_topology import build, geometry, ion_pairs


def task_for(system="VHH", delta=-1, step=""):
    edge = plan.Edge(
        "A__to__B", "parent_vs_parent", "A", "B", "parent_vs_parent/A__to__B", step, "A", "B"
    )
    a, b = (SimpleNamespace(name=name, system=system) for name in ("A", "B"))
    return plan.Plan(edge, a, b, (plan.Change(1, 1, "S", "D", "SER", "ASP"),), delta, ("COION",))


def details(task, source="source"):
    """前三个离子中，1 与 2、3 都冲突。4 形成稳定离子对，5 靠近溶质。"""
    pool = []
    for i, conflict in enumerate(("2 3", "1", "1", "", ""), 1):
        pool.append(
            dict(
                atom=i,
                species="Na+" if task.delta > 0 else "Cl-",
                solute_A=40.0 - i if i != 5 else 9.0,
                site_A=45.0 - i,
                incompatible=conflict,
                exclusion={4: "STABLE_PAIR", 5: "NEAR_SOLUTE"}.get(i, ""),
                stable_partners="17" if i == 4 else "",
                max_fraction=0.4 if i == 4 else 0.01,
                fraction_partner=17,
                span_partner=21,
                max_span_ps=5.0,
                max_contact_frames=80 if i == 4 else 2,
                frames=200,
                first_ps=1205.0,
                last_ps=2200.0,
            )
        )
    return review.evidence(task, source, pool)


class Decisions(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / review.TABLE
        self.task = task_for(delta=-2)
        self.batch = details(self.task)
        review.Review(self.root).save([self.batch])
        self.rows = common.read_csv(self.path)

    def write(self, rows):
        common.write_csv(self.path, rows, review.FIELDS)

    def test_manual_choices_and_pair_constraints(self):
        self.assertEqual([r["suggested_atom"] for r in self.rows], ["2", "3"])
        self.assertEqual(review.FIELDS[10:13], review.EDITABLE)
        for atom, confirmed, message in (
            ("1", "YES", "间距"),
            ("3", "YES", "重复"),
            ("4", "YES", "STABLE_PAIR"),
            ("5", "YES", "NEAR_SOLUTE"),
            ("17", "YES", "不在"),
            ("2", "HOLD", "未确认"),
            ("", "PENDING", "未确认"),
            ("", "", "未确认"),
        ):
            with (
                self.subTest(atom=atom, confirmed=confirmed),
                self.assertRaisesRegex(ValueError, message),
            ):
                self.write(
                    [
                        dict(self.rows[0], manual_atom=atom, confirmed=confirmed),
                        dict(self.rows[1], confirmed="YES"),
                    ]
                )
                review.Review(self.root).approved(self.task, "source")
        # 手动交换两行的离子，保持表头、前后支路及原拓扑编号。
        self.write(
            [
                dict(r, confirmed="yes", manual_atom=x, note="已人工核对")
                for r, x in zip(self.rows, ["3", "2"], strict=True)
            ]
        )
        book = review.Review(self.root)
        self.assertEqual([r["atom"] for r in book.approved(self.task, "source")], [3, 2])
        with self.assertRaisesRegex(ValueError, "过期"):
            book.approved(self.task, "changed")
        with self.assertRaisesRegex(ValueError, "证据变化"):
            book.save([details(self.task, "changed")])

    def test_partial_update_and_cache_preserve_review(self):
        self.write(
            [
                dict(r, confirmed="YES", note="测试,备注", max_span_ps="5")
                for r in reversed(self.rows)
            ]
        )
        before = (self.path.read_bytes(), self.path.stat().st_mtime_ns)
        review.Review(self.root).save([self.batch])
        self.assertEqual(before, (self.path.read_bytes(), self.path.stat().st_mtime_ns))
        bound = task_for("CD3-VHH", 1)
        step = task_for(step="step2")
        review.Review(self.root).save([details(bound), details(step)])
        book = review.Review(self.root)
        self.assertEqual(len(book.rows), 3)
        self.assertEqual(book.rows[review.key(self.task)][0]["note"], "测试,备注")
        self.assertEqual(book.rows[review.key(bound)][0]["species"], "Na+")
        self.assertEqual(len(book.approved(self.task, "source")), 2)
        with self.assertRaisesRegex(ValueError, "未确认"):
            book.approved(bound, "source")
        book.save([details(bound, "updated")])
        after = review.Review(self.root)
        self.assertEqual(book.approved(self.task, "source"), after.approved(self.task, "source"))
        self.assertIsNone(after.existing(bound, "source"))
        self.assertEqual(after.existing(bound, "updated"), details(bound, "updated"))

    def test_incomplete_or_modified_tables_block(self):
        first, second = self.rows
        for rows in (
            [first],
            [first, first],
            [first, dict(second, suggested_atom="1")],
            [first, dict(second, system="CD3-VHH")],
            [first, dict(second, max_fraction="0.4")],
        ):
            with self.subTest(n=len(rows)), self.assertRaises(ValueError):
                self.write(rows)
                review.Review(self.root)
        self.write(self.rows)
        book = review.Review(self.root)
        altered = common.read_csv(self.root / review.DETAILS)
        altered[3].update(exclusion="", stable_partners="")
        common.write_csv(self.root / review.DETAILS, altered)
        with self.assertRaisesRegex(ValueError, "操作期间"):
            book.save([details(task_for("CD3-VHH"))])
        with self.assertRaisesRegex(ValueError, "明细被修改"):
            review.Review(self.root)
        (self.root / review.DETAILS).unlink()
        with self.assertRaisesRegex(ValueError, "不完整"):
            review.Review(self.root)

    def test_no_eligible_set_keeps_exclusions_and_blocks(self):
        bad = [dict(r, exclusion="NEAR_SITE") for r in self.batch]
        review.Review(self.root).save([bad])
        rows = common.read_csv(self.path)
        self.assertEqual([r["hint"] for r in rows], ["NO_VALID_SET"] * 2)
        self.assertFalse(any(r["suggested_atom"] for r in rows))
        self.write([dict(r, confirmed="YES", manual_atom=r["slot"]) for r in rows])
        with self.assertRaisesRegex(ValueError, "没有满足条件"):
            review.Review(self.root).approved(self.task, "source")

    def test_atomic_save_recovers_after_second_file_failure(self):
        original = review.Review(self.root)
        write = review._atomic

        def interrupted(path, data):
            if path.name == review.TABLE:
                raise OSError("模拟写表失败")
            write(path, data)

        with patch.object(review, "_atomic", side_effect=interrupted), self.assertRaises(OSError):
            original.save([details(task_for("CD3-VHH"))])
        original.check_unchanged()

    def test_trajectory_receipt_and_selection_fingerprint(self):
        case = SimpleNamespace(directory=lambda stage: self.root)
        path = self.root / "npt3.nc"
        path.write_bytes(b"synthetic")
        (self.root / "npt3.complete.json").write_text(
            json.dumps(dict(outputs={path.name: common.digest(path)}))
        )
        self.assertEqual(records.trajectory_digest(case), common.digest(path))
        path.write_bytes(b"different")
        with self.assertRaisesRegex(ValueError, "轨迹与完成记录"):
            records.trajectory_digest(case)
        cfg = config.load()
        with patch.object(records, "fingerprints", return_value={"a.nc": "initial"}):
            current = records.identity(self.task, cfg)
        current["sidechain_review"] = {"candidate": "C000"}
        original = review.source_id(current)
        self.assertNotEqual(
            original, review.source_id(dict(current, sidechain_review={"candidate": "C001"}))
        )
        self.assertNotEqual(original, review.source_id(dict(current, inputs={"a.nc": "changed"})))
        self.assertNotEqual(
            original, review.source_id(dict(current, settings=dict(cfg, stable_fraction=0.5)))
        )
        self.assertEqual(
            original, review.source_id(dict(current, settings=dict(cfg, single_point="openmm")))
        )


@unittest.skipUnless(HAVE_PARMED, "需要 ParmEd 与 NumPy")
class Trajectory(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.cfg = config.load()
        self.path = self.root / "npt3.nc"
        self.task, self.a, self.b = fixture(["ALA", "SER", "ALA"], ["ALA", "ASP", "ALA"])
        self.na, self.cl = ion_pairs.ions(self.a, self.cfg)

    def scan(self, **settings):
        return ion_pairs.scan_pairs(self.a, self.path, dict(self.cfg, **settings))

    def test_selected_extension_supplies_its_own_trajectory_and_times(self):
        from md_workflow import config as md

        params = cli.segments.parameters(md.dynamics()["npt3"], 2000)
        target = cli.segments.Segment("ext01_2ns", self.root, self.root / "report.csv")

        # 前 1000 ps 的离子接触全部排除在尾窗之外，不得继续读原 npt3.nc。
        def contact(data):
            data["coordinates"][:200, self.cl[0]] = self.a.xyz[self.na[0]] + [3.4, 0, 0]

        with patch.object(md, "dynamics", return_value={"npt3": params}):
            write_bath(target.file("nc"), self.a, contact)
        source = cli.Source(self.task.a, self.cfg, None)
        source.original = self.a
        with (
            patch.object(cli.selection, "selected", return_value=target),
            patch.object(cli.segments, "checked", return_value=(target, params)) as check,
            patch.object(cli, "metadata"),
            patch.object(build, "load_physical", return_value=self.b),
        ):
            source.scan([{"pool": []}])
            check.assert_called_once_with(self.task.a, "ext01_2ns")
        row = source.stats[self.na[0] + 1]
        self.assertEqual((row["frames"], row["first_ps"], row["last_ps"]), (200, 3205, 4200))
        self.assertEqual(row["stable_partners"], "")
        short = cli.segments.parameters(params, 500)
        with self.assertRaisesRegex(ValueError, "时长不足"):
            ion_pairs.scan_pairs(self.a, target.file("nc"), self.cfg, params=short)

    def test_fraction_span_and_separate_partners(self):
        # 同一 Na 的第一个伙伴在不连续的 60 帧接触，第二个伙伴接触 11 帧。另一个 Na 只有短暂接触。
        na, cl = self.na, self.cl

        def contact(v):
            xyz = v["coordinates"]
            xyz[:120:2, cl[0]] = self.a.xyz[na[0]] + [3.4, 0, 0]
            xyz[120:131, cl[1]] = self.a.xyz[na[0]] + [3.4, 0, 0]
            xyz[140:150, cl[2]] = self.a.xyz[na[1]] + [3.4, 0, 0]

        write_bath(self.path, self.a, contact)
        stats = self.scan()
        row = stats[na[0] + 1]
        self.assertEqual((row["frames"], row["first_ps"], row["last_ps"]), (200, 1205, 2200))
        self.assertEqual((row["fraction_partner"], row["max_fraction"]), (cl[0] + 1, 0.30))
        self.assertEqual((row["span_partner"], row["max_span_ps"]), (cl[1] + 1, 50.0))
        self.assertEqual(row["stable_partners"], f"{cl[0] + 1} {cl[1] + 1}")
        self.assertEqual(stats[cl[0] + 1]["stable_partners"], str(na[0] + 1))
        self.assertEqual(stats[cl[2] + 1]["max_span_ps"], 45)
        self.assertEqual(stats[cl[2] + 1]["stable_partners"], "")
        placed = geometry.graft(self.a, self.b, self.task.changes, self.cfg)
        pool = ion_pairs.candidates(self.a, self.b, placed, -1, self.cfg, stats)
        self.assertEqual(
            {r["atom"] for r in pool if "STABLE_PAIR" in r["exclusion"]}, {cl[0] + 1, cl[1] + 1}
        )
        proposed = review.suggestions(review.evidence(self.task, "pass", pool))
        self.assertEqual(proposed[0]["suggested_atom"], str(cl[2] + 1))
        short = self.scan(tail_ps=250.0)[na[0] + 1]
        self.assertEqual(
            (short["frames"], short["first_ps"], short["max_fraction"]), (50, 1955.0, 0.0)
        )

    def test_rotating_contacts_are_not_a_single_pair(self):
        def rotating(v):
            for k, c in enumerate(self.cl):
                v["coordinates"][k:90:3, c] = self.a.xyz[self.na[0]] + [3, 0, 0]

        write_bath(self.path, self.a, rotating)
        row = self.scan()[self.na[0] + 1]
        self.assertEqual(
            (row["max_contact_frames"], row["max_span_ps"], row["stable_partners"]), (30, 0.0, "")
        )

    def test_per_frame_periodic_triclinic_lengths(self):
        def periodic(v):
            box = geometry.Box([78.0, 78.0, 78.0, 109.471219, 109.471219, 109.471219])
            v["cell_lengths"][:11] = box.values[:3]
            v["cell_angles"][:11] = box.values[3:]
            v["coordinates"][:11, self.cl[0]] = self.a.xyz[self.na[1]] + box.matrix[1] + [3.1, 0, 0]
            # 同一位置的末帧采用不同平移像，离子身份必须保留。
            v["coordinates"][-1, self.na[0]] = self.a.xyz[self.na[0]] + self.a.box.matrix[0]

        write_bath(self.path, self.a, periodic)
        row = self.scan()[self.cl[0] + 1]
        self.assertEqual((row["stable_partners"], row["max_span_ps"]), (str(self.na[1] + 1), 50.0))

    def test_corrupt_trajectory_and_short_windows_block(self):
        with self.assertRaisesRegex(ValueError, "轨迹"):
            self.scan()
        write_bath(self.path, self.a)
        for settings in (
            dict(tail_ps=1001),
            dict(tail_ps=90),
            dict(min_frames=201),
            dict(stable_span_ps=999.0),
        ):
            with self.subTest(config=settings), self.assertRaises(ValueError):
                self.scan(**settings)
        for field, index, val in (
            ("time", 19, 0),
            ("cell_angles", (11, 0), 200),
            ("cell_lengths", (13, 1), 0),
            ("coordinates", (18, self.na[1], 0), float("nan")),
            ("coordinates", (-1, self.cl[0], 0), 5.0),
        ):
            with self.subTest(field=field, index=index), self.assertRaises(ValueError):
                write_bath(
                    self.path, self.a, lambda v, f=field, i=index, x=val: v[f].__setitem__(i, x)
                )
                self.scan()
        write_bath(self.path, self.a, lambda v: setattr(v["coordinates"], "units", "nanometer"))
        with self.assertRaisesRegex(ValueError, "单位"):
            self.scan()

    def test_build_cannot_fall_back_to_single_frame(self):
        with self.assertRaisesRegex(ValueError, "离子确认数量"):
            build.build(
                self.root,
                self.task,
                self.a,
                self.b,
                self.cfg,
                sidechain=confirmed_end(self.task, self.a, self.b, self.cfg),
                solvent=clear_solvent(),
            )
        self.assertEqual(list(self.root.iterdir()), [])
        placed = geometry.graft(self.a, self.b, self.task.changes, self.cfg)
        good = dict(atom=int(self.cl[0] + 1), species="Cl-", stable_partners="", decision_id="abcd")
        for row in (
            dict(good, atom=int(self.na[0] + 1)),
            dict(good, species="Na+"),
            dict(good, stable_partners="123"),
            dict(good, decision_id=""),
        ):
            with self.assertRaises(ValueError):
                ion_pairs.validated_ions(self.a, self.b, placed, -1, self.cfg, [row])
        self.a.xyz[self.cl[1]] = self.a.xyz[self.cl[0]] + [3.0, 0, 0]
        with self.assertRaisesRegex(ValueError, "距离过近"):
            ion_pairs.validated_ions(
                self.a, self.b, placed, -2, self.cfg, [good, dict(good, atom=int(self.cl[1] + 1))]
            )
        self.a.parm.atoms[self.na[0]].charge = 0.0
        with self.assertRaisesRegex(ValueError, "离子模板"):
            ion_pairs.ions(self.a, self.cfg)

    def test_suggest_and_check_are_separate_and_only_scan_once(self):
        dest = self.root / "10"
        dest.mkdir()
        task = self.task
        other = replace(
            task,
            edge=replace(task.edge, comparison="second", folder="parent_vs_offspring/a/second"),
        )
        for case in (task.a, task.b):
            case.directory = lambda stage, name=case.name: self.root / name / str(stage)
            for path in records.endpoint_paths(case):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("stub")
        path = task.a.directory(8) / "npt3.nc"
        write_bath(path, self.a)
        args = SimpleNamespace(mode="suggest", verify_all=False, jobs=1)
        pair = [task, other]
        write_bath(task.b.directory(8) / "npt3.nc", self.b)

        def run(mode, deep=False):
            args.mode = mode
            args.verify_all = deep
            return [r["status"] for r in cli.run_groups(pair, args, self.cfg)]

        with (
            patch.object(cli, "HERE", dest),
            patch.object(plan, "HERE", dest),
            patch.object(common, "STRICT_VERIFY", False),
            patch.object(cli, "verify_disulfides"),
            patch.object(cli, "verify_endpoint"),
            patch.object(
                records, "fingerprints", return_value={"trajectory": common.digest(path)}
            ) as inputs,
            patch.object(
                build,
                "load_physical",
                side_effect=lambda case, *_args: self.a if case == task.a else self.b,
            ) as load,
            patch.object(cli, "metadata"),
            patch.object(ion_pairs, "scan_pairs", wraps=ion_pairs.scan_pairs) as scan,
            patch.object(cli, "publication", side_effect=AssertionError) as publishing,
        ):
            dest = confirm_clear(pair, self.cfg)
            self.assertEqual(
                {p.name for p in dest.parent.iterdir()},
                {
                    "sidechain_candidates.csv",
                    "sidechain_review.csv",
                    "solvent_ion_candidates.csv",
                    "solvent_ion_review.csv",
                },
            )
            table = dest / review.TABLE
            load.reset_mock()
            self.assertEqual(run("suggest"), ["SUGGESTED"] * 2)
            self.assertEqual(load.call_count, 3)
            self.assertEqual(scan.call_count, 1)
            self.assertEqual(
                set(dest.iterdir()),
                {
                    table,
                    dest / review.DETAILS,
                    dest / water_review.TABLE,
                    dest / water_review.DETAILS,
                },
            )
            self.assertEqual(run("review"), ["FAIL"] * 2)
            rows = common.read_csv(table)
            common.write_csv(table, [dict(r, confirmed="YES") for r in rows])
            water = dest / water_review.TABLE
            self.assertEqual(run("review"), ["FAIL"] * 2)
            common.write_csv(water, [dict(r, confirmed="YES") for r in common.read_csv(water)])
            manual = table.read_bytes()
            self.assertEqual(run("review"), ["APPROVED"] * 2)
            self.assertEqual(run("suggest"), ["SUGGESTED"] * 2)
            self.assertEqual(scan.call_count, 1)
            self.assertEqual(run("review", True), ["APPROVED"] * 2)
            self.assertEqual(scan.call_count, 2)
            self.assertEqual(table.read_bytes(), manual)
            inputs.return_value = {"trajectory": "replaced"}
            with self.assertRaisesRegex(ValueError, "过期"):
                run("run")
            self.assertEqual(run("review"), ["FAIL"] * 2)
            self.assertEqual(table.read_bytes(), manual)
            publishing.assert_not_called()

    def test_neutral_clear_task_needs_b_samples_but_no_a_trajectory_or_ion_table(self):
        neutral, a, b = fixture(["ALA", "SER", "ALA"], ["ALA", "THR", "ALA"])
        dest = self.root / "10"
        dest.mkdir()
        for case in (neutral.a, neutral.b):
            case.directory = lambda stage, name=case.name: self.root / name / str(stage)
            for path in records.endpoint_paths(case):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("stub")
        with (
            patch.object(cli, "HERE", dest),
            patch.object(plan, "HERE", dest),
            patch.object(cli, "verify_disulfides"),
            patch.object(cli, "verify_endpoint"),
            patch.object(cli, "metadata"),
            patch.object(records, "fingerprints", return_value={}),
            patch.object(build, "load_physical", side_effect=[a, b, a, b, a, b]),
            patch.object(review, "Review", side_effect=AssertionError),
            patch.object(ion_pairs, "scan_pairs", side_effect=AssertionError),
        ):
            args = SimpleNamespace(mode="suggest", verify_all=False, jobs=1)
            write_bath(neutral.b.directory(8) / "npt3.nc", b)
            dest = confirm_clear([neutral], self.cfg)
            self.assertEqual(cli.run_groups([neutral], args, self.cfg)[0]["status"], "SUGGESTED")
            self.assertEqual(
                set(dest.iterdir()),
                {
                    dest / water_review.TABLE,
                    dest / water_review.DETAILS,
                },
            )
            args.mode = "review"
            self.assertEqual(cli.run_groups([neutral], args, self.cfg)[0]["status"], "FAIL")
            args.mode = "run"
            with self.assertRaisesRegex(ValueError, "未确认"):
                cli.run_groups([neutral], args, self.cfg)
            self.assertFalse(neutral.directory.exists())
