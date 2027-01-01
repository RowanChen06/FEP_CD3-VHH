"""阶段 10–11 的离线回归。所有水、轨迹、表格及 PMEMD 输出均为临时合成数据。"""

import json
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

from hybrid_topology import cli, config, ion_review, plan, records, water_review

try:
    import numpy as np
    from hybrid_toy import (
        clear_solvent,
        confirm_clear,
        confirmed_end,
        fixture,
        molecule,
        write_bath,
    )
    from parmed.amber import Rst7
except ImportError:
    HAVE_NUMERIC = False
else:
    HAVE_NUMERIC = True
    from hybrid_topology import (
        build,
        geometry,
        ion_pairs,
        water_apply,
        water_contacts,
        water_sites,
    )
    from hybrid_topology.water_history import History
    from window_sampling import config as windows
    from window_sampling import inputs, relaxation, runner, storage, validation


@unittest.skipUnless(HAVE_NUMERIC, "需 NumPy、ParmEd 和 NetCDF 读写支持")
class Water(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.cfg = config.load()
        p, self.a, self.b = fixture(["ALA", "SER", "ALA"], ["ALA", "ASP", "ALA"], 109.471219)
        self.p = p
        self.a.xyz[-3:] += [0, -2.5, -10]
        self.a.parm.coordinates = self.a.xyz
        self.placed = geometry.graft(self.a, self.b, p.changes, self.cfg)
        self.ids = water_contacts.inventory(self.a)
        self.o = int(self.ids[0, 0] + 1)
        self.meta = [dict(pdb_chain=c) for c in "AHH"]
        self.rows = self.root / water_review.TABLE

    def groups(self):
        return water_contacts.by_oxygen(
            water_contacts.contacts(self.a, self.b, self.placed, self.cfg)
        )

    def details(self, *, protected=False, sites=True, source="source"):
        groups = self.groups()
        candidates = {}
        if sites:
            candidates = water_sites.Cavities(self.a, self.ids, self.cfg).choices(
                self.b, self.placed, groups
            )
        stats = History(self.a, self.ids, groups, self.meta, self.cfg)
        xyz = self.a.xyz.copy()
        if not protected:
            xyz[-3:] += [10, 12, 18]
        for _ in range(self.cfg["min_frames"]):
            stats.observe(xyz, self.a.box)
        return water_review.evidence(self.p, source, len(self.ids), groups, candidates, stats)

    def edit(self, **values):
        common.write_csv(self.rows, [dict(r, **values) for r in common.read_csv(self.rows)])

    def approved(self):
        return water_review.Review(self.root).approved(self.p, "source")

    def accept(self, **values):
        water_review.Review(self.root).save([self.details()])
        self.edit(confirmed="YES", manual_action="MOVE", note="synthetic", **values)
        return self.approved()

    def test_lj_hydrogen_and_periodic_contacts(self):
        hit = self.groups()[self.o][0]
        self.assertEqual((hit["endpoint"], hit["atom_name"], hit["cause"]), ("B", "OD1", "LJ"))
        self.assertGreater(hit["distance_A"], self.cfg["clash_review_angstrom"])
        self.assertGreater(hit["lj_kcal"], self.cfg["lj_block_kcal"])
        self.a.xyz[-3:] += self.a.box.matrix[1] * 2 - self.a.box.matrix[0]
        self.assertEqual(hit, self.groups()[self.o][0])
        self.a.xyz[-3:] += self.placed.xyz[hit["atom"] - 1] - self.a.xyz[-1]
        self.assertIn("HYDROGEN", {r["cause"] for r in self.groups()[self.o]})
        self.a.xyz[-3:] += self.placed.xyz[hit["atom"] - 1] - self.a.xyz[-3]
        self.assertEqual(self.groups()[self.o][0]["distance_A"], 0.0)

    def test_cell_list_matches_minimum_image(self):
        rng = np.random.default_rng(101)
        box = self.a.box
        c = water_sites.Cavities(self.a, self.ids, self.cfg)
        fractional = rng.random((125, 3))
        near = (self.a.xyz[-3] + rng.normal(size=(100, 3)) * 2.2) @ box.inverse
        fractional = np.concatenate([fractional, near % 1])
        observed = c.free(fractional)
        xyz = fractional @ box.matrix
        expected = xyz[np.linalg.norm(box.delta(xyz - self.a.xyz[-3]), axis=1) >= c.cut]
        np.testing.assert_allclose(observed, expected)

    def test_history_structure_and_ion_protection(self):
        self.a.xyz[self.a.solute] = self.a.xyz[self.o - 1] + [2.4, 0, 0]
        detail = self.details(protected=True)
        self.assertEqual(detail[0]["occupied"], "1.0")
        self.assertIn("ION_SHELL", detail[0]["protected"])
        water_review.Review(self.root).save([detail])
        for values in (
            dict(),
            dict(confirmed="YES"),
            dict(confirmed="YES", manual_action="MOVE"),
            dict(confirmed="YES", manual_action="KEEP", note="not enough"),
            dict(confirmed="YES", manual_action="HOLD", note="not approved"),
            dict(confirmed="YES", manual_action="MOVE", manual_site="4", note="outside"),
        ):
            self.edit(**values)
            with self.assertRaises(ValueError):
                self.approved()
        self.edit(confirmed="YES", manual_action="MOVE", manual_site="2", note="checked")
        self.assertEqual(self.approved()["decisions"][0]["site"], 2)

    def test_keep_only_moderate_recheck_and_no_sites(self):
        self.cfg["lj_block_kcal"] = 30
        water_review.Review(self.root).save([self.details(sites=False)])
        self.edit(confirmed="YES")
        with self.assertRaises(ValueError):
            self.approved()
        self.edit(manual_action="KEEP", note="manual")
        approval = self.approved()
        _, audit, before, after = water_apply.apply(self.a, self.b, self.placed, self.cfg, approval)
        self.assertEqual(audit["kept"], [self.o])
        self.assertEqual(before, after)
        with self.assertRaises(ValueError):
            water_apply.apply(self.a, self.b, self.placed, config.load(), approval)
        with self.assertRaises(ValueError):
            water_apply.apply(self.a, self.b, self.placed, self.cfg, None)

    def test_no_cavity_or_new_confirmation_when_sources_change(self):
        self.cfg.update(search_points=32, bulk_solute_A=200.0)
        batch = self.details()
        self.assertEqual(batch[0]["sites_O_H1_H2_A"], "[]")
        water_review.Review(self.root).save([batch])
        self.edit(confirmed="YES", manual_action="MOVE", note="no site")
        with self.assertRaisesRegex(ValueError, "候选"):
            self.approved()
        with self.assertRaisesRegex(ValueError, "过期"):
            water_review.Review(self.root).approved(self.p, "other")
        old = self.rows.read_bytes()
        with self.assertRaisesRegex(ValueError, "证据变化"):
            water_review.Review(self.root).save([self.details(source="different")])
        self.assertEqual(old, self.rows.read_bytes())
        self.edit(oxygen=str(self.o + 1))
        with self.assertRaisesRegex(ValueError, "只读"):
            water_review.Review(self.root)

    def test_review_merge_detects_missing_rows_and_concurrent_edits(self):
        first = self.details()
        other = [dict(r, comparison_id="other") for r in first]
        water_review.Review(self.root).save([first, other])
        loaded = water_review.Review(self.root)
        self.edit(note="manual")
        with self.assertRaisesRegex(ValueError, "期间"):
            loaded.save([first])
        saved = self.rows.read_bytes()
        water_review.Review(self.root).save([first])
        self.assertEqual(saved, self.rows.read_bytes())
        common.write_csv(self.rows, common.read_csv(self.rows)[:1])
        with self.assertRaisesRegex(ValueError, "缺行"):
            water_review.Review(self.root)

    def test_multi_water_swapping_sites_is_not_allowed(self):
        self.p, _, self.b = fixture(["SER", "SER", "ALA"], ["ASP", "ASP", "ALA"], 109.471219)
        self.a = molecule(["SER", "SER", "ALA"], angle=109.471219, water_count=3)
        self.a.xyz[-9:-3] += [-4, -2.5, -10]
        self.a.parm.coordinates = self.a.xyz
        self.placed = geometry.graft(self.a, self.b, self.p.changes, self.cfg)
        self.ids = water_contacts.inventory(self.a)
        self.assertEqual(len(self.groups()), 2)
        details = self.details(protected=True)
        water_review.Review(self.root).save([details])
        self.edit(confirmed="YES", manual_action="MOVE", note="synthetic")
        decision = self.approved()
        moved, audit, _, after = water_apply.apply(self.a, self.b, self.placed, self.cfg, decision)
        self.assertEqual(len(audit["moves"]), 2)
        self.assertEqual(after, [])
        self.assertEqual(len(water_contacts.inventory(moved)), 3)
        # B 原 NPT 水数不同，不影响混合体系共享的三颗水。未命中水必须原样保留。
        np.testing.assert_array_equal(moved.xyz[-3:], self.a.xyz[-3:])
        distances = self.a.box.delta(moved.xyz[-9] - moved.xyz[-6])
        self.assertGreaterEqual(np.linalg.norm(distances), self.cfg["bulk_spacing_A"])
        moved_choice = decision["decisions"][0]["destination"]
        decision["decisions"][1]["destination"] = moved_choice
        with self.assertRaisesRegex(ValueError, "之间过近"):
            water_apply.apply(self.a, self.b, self.placed, self.cfg, decision)

    def test_replacing_water_at_persistent_site_and_bridge(self):
        self.a = molecule(["ALA", "SER", "ALA"], angle=109.471219, water_count=2)
        self.ids = water_contacts.inventory(self.a)
        self.o = int(self.ids[0, 0] + 1)
        a = self.a
        # 一颗水的两个氢分别指向两条链的羰基氧。
        for res, direction in zip(a.parm.residues[:2], ([0, 2.8, 0], [2.8, 0, 0]), strict=True):
            index = next(atom.idx for atom in res.atoms if atom.name == "O")
            a.xyz[index] = a.xyz[-6] + direction
        stats = History(a, self.ids, [self.o], self.meta, self.cfg)
        xyz = a.xyz.copy()
        xyz[-6:-3], xyz[-3:] = a.xyz[-3:], a.xyz[-6:-3]
        for _ in range(self.cfg["min_frames"]):
            stats.observe(xyz, a.box)
        info = stats.result(self.o)
        self.assertEqual((info["resident"], info["occupied"], info["site_bridge"]), (0, 1, 1))
        self.assertIn("INTERFACE_BRIDGE", info["protected"])

    def test_clash_decision_geometry_and_independent_copy(self):
        choice = self.accept(manual_site="2")
        original = self.a.xyz.copy()
        bath = self.b.xyz.copy()
        moved, audit, before, after = water_apply.apply(
            self.a, self.b, self.placed, self.cfg, choice
        )
        self.assertTrue(before and not after)
        self.assertEqual(len(audit["moves"]), 1)
        np.testing.assert_equal(self.a.xyz, original)
        np.testing.assert_equal(self.a.parm.coordinates, original)
        np.testing.assert_equal(self.b.xyz, bath)
        np.testing.assert_equal(moved.xyz[:-3], original[:-3])
        np.testing.assert_allclose(moved.parm.coordinates, moved.xyz)
        self.assertEqual(len(water_contacts.inventory(moved)), len(self.ids))
        choice["decisions"][0]["destination"][1][0] += 1
        with self.assertRaisesRegex(ValueError, "键长"):
            water_apply.apply(self.a, self.b, self.placed, self.cfg, choice)
        choice["decisions"][0]["destination"] = original[-3:].tolist()
        with self.assertRaises(ValueError):
            water_apply.apply(self.a, self.b, self.placed, self.cfg, choice)

    def test_charge_and_water_use_one_scan_and_no_automatic_construction(self):
        dest = self.root / "reviews"
        dest.mkdir()
        for c in (self.p.a, self.p.b):
            c.directory = lambda stage, name=c.name: self.root / name / str(stage)
            for file in records.endpoint_paths(c):
                file.parent.mkdir(exist_ok=True, parents=True)
                file.write_text("synthetic")
        nc = self.p.a.directory(8) / "npt3.nc"
        write_bath(nc, self.a)
        write_bath(self.p.b.directory(8) / "npt3.nc", self.b)
        pair = [self.p, replace(self.p, edge=replace(self.p.edge, comparison="second"))]
        args = SimpleNamespace(mode="suggest", verify_all=False, jobs=1)
        with (
            patch.object(cli, "HERE", dest),
            patch.object(plan, "HERE", dest),
            patch.object(cli, "verify_disulfides"),
            patch.object(cli, "verify_endpoint"),
            patch.object(cli, "metadata", return_value=(self.meta, {})),
            patch.object(records, "fingerprints", return_value={"trajectory": common.digest(nc)}),
            patch.object(cli, "trajectory_digest", return_value=common.digest(nc)),
            patch.object(
                build,
                "load_physical",
                side_effect=lambda c, *_: self.a if c == self.p.a else self.b,
            ),
            patch.object(ion_pairs, "scan_pairs", wraps=ion_pairs.scan_pairs) as scan,
            patch.object(cli, "publication", side_effect=AssertionError),
        ):
            dest = confirm_clear(pair, self.cfg)
            rows = cli.run_groups(pair, args, self.cfg)
            self.assertEqual([r["status"] for r in rows], ["SUGGESTED"] * 2, rows)
            self.assertEqual(scan.call_count, 1)
            self.assertEqual(len(common.read_csv(dest / water_review.TABLE)), 2)
            for table in (water_review.TABLE, ion_review.TABLE):
                file = dest / table
                updates = [dict(r, confirmed="YES", note="checked") for r in common.read_csv(file)]
                if table == water_review.TABLE:
                    for row in updates:
                        row["manual_action"] = "MOVE"
                    updates[1]["confirmed"] = "PENDING"
                common.write_csv(file, updates)
            args.mode = "run"
            with self.assertRaisesRegex(ValueError, "未确认"):
                cli.run_groups(pair, args, self.cfg)
            f = dest / water_review.TABLE
            common.write_csv(f, [dict(r, confirmed="YES") for r in common.read_csv(f)])
            args.mode = "review"
            self.assertTrue(
                all(r["status"] == "APPROVED" for r in cli.run_groups(pair, args, self.cfg))
            )
            self.assertEqual(scan.call_count, 1)
            args.verify_all = True
            self.assertTrue(
                all(r["status"] == "APPROVED" for r in cli.run_groups(pair, args, self.cfg))
            )
            self.assertEqual(scan.call_count, 2)

    def test_approved_shared_water_relaxation_and_restart(self):
        from test_windows import example, probe_records

        from window_sampling import restraints

        choice = self.accept()
        folder = self.root / "hybrid"
        folder.mkdir()
        cl = int(ion_pairs.ions(self.a, self.cfg)[1][0] + 1)
        approved = [dict(atom=cl, species="Cl-", decision_id="confirmed", stable_partners="")]
        expected = dict(
            water_review=choice, ion_review=approved, task=self.p.identity, settings=self.cfg
        )
        with patch.object(plan, "HERE", folder):
            target = self.p.directory
            target.mkdir(parents=True)
            side = confirmed_end(self.p, self.a, self.b, self.cfg)
            result = build.build(
                target,
                self.p,
                self.a,
                self.b,
                self.cfg,
                approved=approved,
                water=choice,
                solvent=clear_solvent(),
                sidechain=side,
            )
        self.assertEqual((result["water_count"], result["moved_waters"]), (1, 1))
        records.verify_water(target, expected, result)
        with self.assertRaises(ValueError):
            records.verify_water(target, expected, dict(result, moved_waters=0))

        def read(name):
            return json.loads((target / name).read_text())

        job = example(self.root, self.p.delta)
        job.source["water_review"] = choice
        job.source["solvent_ion_review"] = clear_solvent()
        job.source["sidechain_review"] = side
        job.source["local_residues"] = [2, 4]
        job.plan.changes, job.plan.a, job.plan.b = self.p.changes, self.p.a, self.p.b
        job.plan.directory = target
        job.ions, job.masks = read("coions.json")["selected"], read("masks.json")
        job.natom = result["hybrid_natom"]
        job.initial, job.topology = target / "hybrid.rst7", target / "hybrid.prmtop"
        job.anchors = [
            (int(r["hybrid_atom"]), 16.0)
            for r in common.read_csv(target / "atom_mapping.csv")
            if r["atom_name"] == "CA" and r["role"] == "shared"
        ]
        binary = self.root / "fake"
        binary.write_text("mock")
        version = dict(sha256=common.digest(binary))
        storage.confirm_inputs(job, [(1, job.grid[0])], prepare=True)
        self.assertEqual(
            (job.dest / "validation/templates/relax.in").read_text(), inputs.relax(job)
        )
        water_indices = np.array(read("water_relocation.json")["moves"][0]["hybrid_atoms"]) - 1
        original = Rst7.open(str(job.initial)).coordinates.reshape(-1, 3)
        upstream = common.digest(job.initial)
        side_index = next(
            int(r["hybrid_atom"]) - 1
            for r in common.read_csv(target / "atom_mapping.csv")
            if r["role"] == "b_softcore" and r["atom_name"] == "OD1"
        )

        def minimize(j, exe, gpu, work, mdin, top, start, wall, *, reference):
            self.assertTrue(wall)
            self.assertEqual(start, reference)
            self.assertIn("clambda=0.5", mdin)
            self.assertIn("ifmbar=0", mdin)
            (work / "mdin").write_text(mdin)
            (work / "ions.RST").write_text(restraints.disang(job))
            (work / "engine.log").write_text("mock")
            header = "NSTEP ENERGY RMS GMAX NAME NUMBER\n"
            (work / "mdout").write_text(
                header + "1 -10 3 10 O 1\nFINAL RESULTS\n" + header + "1000 -11 0.12 3 O 1\n"
            )
            state = Rst7(natom=job.natom, title="mock min", time=0)
            trial = original.copy()
            trial[water_indices] += [0.2, 0, 0]
            trial[water_indices[1], 1] += 0.003
            trial[0, 2] += 0.3  # 非局部主链位移不能传入窗口
            trial[side_index, 2] += 0.05  # B 端局部侧链位移应写入共同起点
            state.coordinates, state.box = trial, self.a.box.values
            state.write(str(work / "restart.rst7"), netcdf=False)

        def point(probes, name, lam, xyz, *, top=None, wall=False, matrix=False):
            forces, energy = np.zeros_like(xyz), 0.0
            if wall:
                i = job.ions[0]["hybrid_atom"]
                energy, forces[i - 1] = restraints.wall_value(job, xyz, probes.box, i)
            probes.values[name] = probe_records(job)[name]
            return np.asarray([energy]), forces

        with (
            patch("subprocess.run", side_effect=AssertionError),
            patch.object(validation.engine, "execute", side_effect=minimize) as engine,
            patch.object(validation.Probes, "point", point),
            patch.object(validation, "metadata"),
            patch.object(validation, "load_physical", side_effect=[self.a, self.b]),
        ):
            validation.validate(job, binary, "mock", runner.probe_binding(job, version))
            engine.assert_called_once()
        proof = runner.verified_probe(job, version)
        starts = {runner.Window(job, 1, k, proof).start_coordinates() for k in job.grid}
        self.assertEqual(len(starts), 1)
        start = starts.pop()
        self.assertEqual(start.name, "relaxed.rst7")
        report = json.loads((start.parent / "report.json").read_text())
        for endpoint in report["endpoints"]:
            self.assertEqual(endpoint["relocated_water_max_force_errors"], {str(self.o): 0.0})
        self.assertEqual(common.digest(job.initial), upstream)
        final = Rst7.open(str(start)).coordinates.reshape(-1, 3)
        np.testing.assert_array_equal(final[0], original[0])
        self.assertAlmostEqual(final[side_index, 2] - original[side_index, 2], 0.05, places=6)
        self.assertAlmostEqual(report["water"]["protein_max_shift_A"], 0.05, places=6)
        np.testing.assert_allclose(
            final[water_indices[0]] - original[water_indices[0]], [0.2, 0, 0]
        )
        start.write_text("changed")
        with self.assertRaises(ValueError):
            runner.verified_probe(job, version)
        with self.assertRaises(ValueError):
            runner.Window(job, 1, job.grid[-1], proof).start_coordinates()

    def test_rigid_recovery_and_failed_minimization(self):
        start = self.a.xyz[self.ids]
        trial = start.copy()
        trial[:, 1] += self.a.box.matrix[0]
        trial[:, 2, 0] += 0.1
        adjusted, shift = relaxation.restore_rigid(self.a.box, start, trial)
        np.testing.assert_allclose(adjusted, start, atol=1e-6)
        self.assertEqual(shift, 0)
        header = "NSTEP ENERGY RMS GMAX NAME NUMBER\n"
        text = header + "1 -10 3 10 O 1\nFINAL RESULTS\n" + header
        (self.root / "engine.log").write_text("mock")
        for tail in ("200 -12 0.4 1 O 1", "500 -9 0.1 1 O 1", "500 -12 0.1 1 O 1\nLINMIN FAILURE"):
            (self.root / "mdout").write_text(text + tail)
            with self.assertRaises(ValueError):
                from window_sampling.minimization import check_log

                check_log(self.root, windows.load()["relaxation"], 1)
