"""第 10 步离线测试。只用临时合成蛋白、NPT 小轨迹和伪造的人工表。"""

import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "ADI-98218_seed_10086"), str(REPO), str(REPO / "tests")]

import fep_common as common

from hybrid_topology import (
    cli,
    config,
    ion_review,
    plan,
    records,
    sidechain_review,
    water_review,
)
from md_workflow import segments
from md_workflow.config import dynamics

try:
    import numpy as np
    from hybrid_toy import confirmed_end, fixture, write_bath

    from hybrid_topology import build, geometry, protein, sidechains, water_contacts
except ImportError:
    HAVE_NUMERIC = False
else:
    HAVE_NUMERIC = True


@unittest.skipUnless(HAVE_NUMERIC, "需要 ParmEd、NumPy 和 NetCDF")
class Sidechain(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.cfg = config.load()
        self.p, self.a, self.b = fixture(["ALA", "SER", "SER"], ["ALA", "ASP", "SER"], 109.471219)
        self.p.b.directory = lambda stage: self.root / "b" / str(stage)
        self.p.a.directory = lambda stage: self.root / "a" / str(stage)
        self.p.b.directory(8).mkdir(parents=True)
        self.path = self.p.b.directory(8) / "npt3.nc"
        self.a2 = geometry.names(self.a.parm.residues[1])
        self.b2 = geometry.names(self.b.parm.residues[1])

    def test_equal_duration_and_extension_only(self):
        params = dynamics()["npt3"]
        self.assertEqual(len(sidechains.sample_indices(params, self.cfg)), 200)
        for change in ({"sidechain_frames": 201}, {"sidechain_tail_ps": 3000}):
            with self.assertRaises(ValueError):
                sidechains.sample_indices(params, dict(self.cfg, **change))
        ext = segments.segment(self.p.b, "ext02_2ns")
        ext.directory.mkdir(parents=True)
        custom = segments.parameters(params, 2000)
        with patch("md_workflow.config.dynamics", return_value={"npt3": custom}):
            write_bath(ext.file("nc"), self.b)
        with (
            patch.object(sidechains.selection, "selected", return_value=ext),
            patch.object(segments, "checked", return_value=(ext, custom)),
        ):
            rows = dict(sidechains.trajectory(self.p.b, self.b, self.cfg))
            self.assertEqual(list(rows), list(range(201, 401)))
            self.assertFalse(self.path.exists())
            with self.assertRaisesRegex(ValueError, "取样区间"):
                list(sidechains.trajectory(self.p.b, self.b, self.cfg, only=5))
            self.b.xyz[0, 0] += 2
            with self.assertRaisesRegex(ValueError, "末帧"):
                list(sidechains.trajectory(self.p.b, self.b, self.cfg, only=201))

    def test_periodic_protein_exclusions_and_hydrogen_lj(self):
        a, b = self.a, self.b
        placed = geometry.graft(a, b, self.p.changes, self.cfg)
        screen = protein.Screen(a, b, self.cfg)
        self.assertEqual(screen.check(a, placed).status, "PASS")
        # 正确的 CB–CG 键很短，但被拓扑排除。跨周期边界的非键对仍可触发 BLOCK。
        other = geometry.names(b.parm.residues[0])["O"]
        placed.xyz[other] = placed.xyz[self.b2["OD1"]] + a.box.matrix[0] + [1.8, 0, 0]
        report = screen.check(a, placed)
        self.assertEqual(report.status, "BLOCK")
        self.assertTrue(
            any("OD1" in hit["pair"] and hit["distance_A"] == 1.8 for hit in report.hits)
        )
        placed = geometry.graft(a, b, self.p.changes, self.cfg)
        shifted = a.xyz.copy()
        shifted[-3:] += placed.xyz[self.b2["HG"]] + [0, 0, 1.65] - shifted[-3]
        rows = water_contacts.contacts(replace(a, xyz=shifted), b, placed, self.cfg)
        self.assertTrue(
            any(
                x["cause"] == "H_LJ"
                and x["severity"] == "BLOCK"
                and x["atom_name"] == "HG"
                and x["distance_A"] == 1.65
                for x in rows
            )
        )

    def test_joint_clusters_and_no_mixing(self):
        p, a, b = fixture(["SER", "SER"], ["ASP", "THR"])
        other = replace(b, xyz=b.xyz.copy())
        for res, atom in zip(b.parm.residues[:2], ("OD1", "OG1"), strict=True):
            other.xyz[geometry.names(res)[atom], 2] += 2.0
        samples = {11: other, 12: b, 13: b, 14: b, 15: other}
        self.assertEqual(
            list(sidechains.representatives(a, samples, p.changes, self.cfg)), [(12, 3), (11, 2)]
        )
        # 所有变化同帧投影，重放不能编辑单个位点或混搭两个不同簇。
        write_bath(self.path, self.b)
        items = sidechains.candidates(self.p, self.a, self.b, self.cfg)
        self.assertEqual(
            [(x["frame"], x["support"]) for x in items],
            [(0, 0), (dynamics()["npt3"]["frames"] - 199, 200)],
        )
        self.assertEqual(items, sidechains.candidates(self.p, self.a, self.b, self.cfg))
        decision = {"decision_id": "toy", "selection": items[1]}
        a2, _ = sidechains.replay(self.p, self.a, self.b, self.cfg, decision)
        self.assertIs(a2, self.a)
        decision["selection"]["geometry_sha256"] = "tampered"
        with self.assertRaisesRegex(ValueError, "重建"):
            sidechains.replay(self.p, self.a, self.b, self.cfg, decision)

    def test_limited_rotations_and_neighbor_rescue_round_trip(self):
        p, a, b = self.p, self.a, self.b
        projected = geometry.graft(a, b, p.changes, self.cfg)
        initial = sidechains.torsions(b, projected, a.box)["ASP2"]
        self.assertTrue(sidechains._rotate(b, projected, a.box, 2, 10))
        moved = sidechains.torsions(b, projected, a.box)["ASP2"]
        self.assertAlmostEqual(moved["chi1"] - initial["chi1"], 10, places=2)
        self.assertAlmostEqual(moved["chi2"], initial["chi2"], places=2)
        # 本合成构象在 120° 附近。禁止越过 χ1 分区边界。
        self.assertFalse(sidechains._rotate(b, projected, a.box, 2, -30))
        projected = geometry.graft(a, b, p.changes, self.cfg)
        other = geometry.names(a.parm.residues[2])["OG"]
        a.xyz[other] = projected.xyz[self.b2["OD1"]] + [0, 1.8, 0]
        a.parm.coordinates = a.xyz
        original = a.xyz.copy()
        write_bath(self.path, b)
        items = sidechains.candidates(p, a, b, self.cfg)
        self.assertEqual(items[0]["status"], "BLOCK")
        self.assertTrue(any(x["offset"] for x in items))
        selected = next(x for x in items if x["neighbors"] == [3] and x["status"] == "PASS")
        decision = {"decision_id": "manual", "selection": selected}
        adjusted, placed = sidechains.replay(p, a, b, self.cfg, decision, materialize=True)
        np.testing.assert_array_equal(original, a.xyz)
        np.testing.assert_array_equal(original, a.parm.coordinates)
        self.assertGreater(np.linalg.norm(adjusted.xyz[other] - original[other]), 1)
        self.assertIn(other, placed.neighbor_a)
        self.assertNotIn(other, placed.changed_a)
        details = sidechain_review.evidence(p, "toy", items)
        book = sidechain_review.Review(self.root)
        book.save([details])
        (row,) = common.read_csv(self.root / sidechain_review.TABLE)
        self.assertEqual(row["method"], "NEIGHBORS")
        common.write_csv(self.root / sidechain_review.TABLE, [dict(row, confirmed="YES")])
        with self.assertRaisesRegex(ValueError, "理由"):
            sidechain_review.Review(self.root).approved(p, "toy")

    def test_chirality_and_common_neighbors(self):
        p, a, b = fixture(["ALA", "SER", "SER"], ["ALA", "THR", "SER"])
        placed = geometry.graft(a, b, p.changes, self.cfg)
        ids = geometry.names(b.parm.residues[1])
        placed.xyz[[ids["OG1"], ids["CG2"]]] = placed.xyz[[ids["CG2"], ids["OG1"]]]
        hits = protein.Screen(a, b, self.cfg).check(a, placed).hits
        self.assertIn("CHIRALITY", [x["cause"] for x in hits])
        initial = a.xyz.copy()
        placed = geometry.graft(a, b, p.changes, self.cfg)
        before = (placed.changed_a.copy(), placed.changed_b.copy(), placed.matched.copy())
        atom = geometry.names(b.parm.residues[2])["OG"]
        b.xyz[atom] += [0, 0, 0.10]
        moved = sidechains._neighbors(a, b, placed, [3])
        np.testing.assert_array_equal(initial, a.xyz)
        self.assertEqual(before, (placed.changed_a, placed.changed_b, placed.matched))
        self.assertIn(atom, placed.neighbor_b)
        self.assertGreater(np.linalg.norm(initial[placed.matched[atom]] - placed.xyz[atom]), 0.09)
        np.testing.assert_array_equal(moved.xyz[placed.matched[atom]], placed.xyz[atom])
        self.assertFalse(placed.neighbor_a & placed.changed_a)
        with self.assertRaisesRegex(ValueError, "邻居"):
            sidechains._neighbors(a, b, placed, [2])

    def test_review_is_immutable_and_block_cannot_be_overridden(self):
        approved = confirmed_end(self.p, self.a, self.b, self.cfg)
        item = approved["selection"]
        bad = dict(
            item,
            status="BLOCK",
            hits=[dict(severity="BLOCK", endpoint="B", pair="X", distance_A=1.3, cause="DISTANCE")],
        )
        for choices in ([bad], [item, bad]):
            with self.subTest(n=len(choices)), tempfile.TemporaryDirectory() as root:
                review = sidechain_review.Review(root)
                details = sidechain_review.evidence(self.p, "source", choices)
                review.save([details])
                table = Path(root) / sidechain_review.TABLE
                (row,) = common.read_csv(table)
                self.assertEqual(row["confirmed"], "PENDING")
                if len(choices) == 1:
                    self.assertEqual(row["suggested_status"], "NO_VALID_SET")
                common.write_csv(
                    table,
                    [
                        dict(
                            row,
                            manual_candidate=details[-1]["candidate"],
                            confirmed="YES",
                            note="manual",
                        )
                    ],
                )
                with self.assertRaisesRegex(ValueError, "BLOCK"):
                    sidechain_review.Review(root).approved(self.p, "source")
                detail = Path(root) / sidechain_review.DETAILS
                changed = common.read_csv(detail)
                changed[0]["support"] = "4000"
                common.write_csv(detail, changed)
                with self.assertRaises(ValueError):
                    sidechain_review.Review(root)

    def test_staged_gate_stale_evidence_and_batch_isolation(self):
        original = self.root / "10"
        original.mkdir()
        old = original / "water_review.csv"
        old.write_text("prior decisions")
        for case in (self.p.a, self.p.b):
            for path in records.endpoint_paths(case):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("toy")
        write_bath(self.path, self.b)
        with (
            patch.object(plan, "HERE", original),
            patch.object(cli, "HERE", original),
            patch.object(records, "fingerprints", return_value={"b.nc": "synthetic"}),
            patch.object(cli, "verify_endpoint"),
            patch.object(cli, "verify_disulfides"),
            patch.object(cli, "metadata"),
            patch.object(
                build,
                "load_physical",
                side_effect=lambda c, *_: self.a if c is self.p.a else self.b,
            ),
            patch.object(cli.Source, "collect", side_effect=AssertionError) as collect,
            patch.object(cli, "publication", side_effect=AssertionError) as pub,
        ):

            def run(mode):
                return cli.run_groups(
                    [self.p], SimpleNamespace(mode=mode, verify_all=True, jobs=1), self.cfg
                )

            self.assertEqual(run("side-suggest")[0]["status"], "SUGGESTED")
            dest = self.p.workspace
            self.assertNotEqual(dest, replace(self.p, batch="redo").workspace)
            self.assertEqual(
                {p.name for p in dest.iterdir()}, {sidechain_review.TABLE, sidechain_review.DETAILS}
            )
            for mode in ("suggest", "run"):
                with self.assertRaisesRegex(ValueError, "未在"):
                    run(mode)
            table = dest / sidechain_review.TABLE
            (row,) = common.read_csv(table)
            common.write_csv(table, [dict(row, confirmed="YES")])
            self.assertEqual(run("side-review")[0]["status"], "APPROVED")
            common.write_csv(table, [dict(row, confirmed="YES", manual_candidate="C001")])
            self.assertEqual(run("side-review")[0]["status"], "FAIL")

            def keys():
                expected = records.identity(self.p, self.cfg)
                records.approve_sidechain(self.p, expected, sidechain_review.Review(dest))
                return [mod.source_id(expected) for mod in (water_review, ion_review)]

            common.write_csv(
                table, [dict(row, confirmed="YES", manual_candidate="C001", note="checked")]
            )
            before = keys()
            common.write_csv(table, [dict(row, confirmed="YES")])
            self.assertTrue(all(x != y for x, y in zip(before, keys(), strict=True)))
            common.write_csv(table, [dict(row, confirmed="YES", note="补充说明")])
            prior = table.read_bytes()
            self.assertEqual(run("side-suggest")[0]["status"], "SUGGESTED")
            self.assertEqual(prior, table.read_bytes())
            self.assertEqual(old.read_text(), "prior decisions")
            self.assertFalse(self.p.directory.exists())
            collect.assert_not_called()
            pub.assert_not_called()
            with self.assertRaises(ValueError):
                plan.batch_root("../old")

    def test_invalid_thresholds_and_nonuniform_offsets(self):
        original = config.CONFIG.read_text()
        for old, new in (
            ("10, 20, 30", "10, 10, 20"),
            ("sidechain_frames = 200", "sidechain_frames = 1"),
            ("protein_lj_block_kcal = 10.0", "protein_lj_block_kcal = 4.0"),
        ):
            path = self.root / "config.toml"
            path.write_text(original.replace(old, new))
            with self.assertRaises(ValueError):
                config.load(path)
