"""第 10 步普通离子离线回归。仅使用合成拓扑、临时 NPT 文件和虚拟决定。"""

import json
import sys
import tempfile
import unittest
from copy import deepcopy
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
from hybrid_topology import solvent_ion_review as review

try:
    import numpy as np
    from hybrid_toy import (
        confirm_sidechains,
        confirmed_end,
        fixture,
        molecule,
        write_bath,
    )
except ImportError:
    HAVE_NUMERIC = False
else:
    HAVE_NUMERIC = True
    from hybrid_topology import (
        build,
        geometry,
        ion_pairs,
        solvent_ions,
        solvent_sites,
        water_contacts,
    )


class Parameters(unittest.TestCase):
    def test_strict_parameters(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.toml"
            for setting, new in (
                ("salt_seed", "0"),
                ("salt_choices", "1.5"),
                ("salt_min_waters", "12"),
                ("salt_na_shell_A", "2.3"),
                ("salt_lj_review_kcal", "11"),
                ("salt_cl_min_h_A", "nan"),
                ("salt_spacing_A", "1"),
            ):
                with self.subTest(setting=setting), self.assertRaises(ValueError):
                    lines = config.CONFIG.read_text().splitlines()
                    path.write_text(
                        "\n".join(
                            f"{setting} = {new}" if s.startswith(setting + " =") else s
                            for s in lines
                        )
                    )
                    config.load(path)

    def test_existing_sidechain_format_keeps_only_same_inputs(self):
        cfg = config.load()
        signature = sidechain_review._V1["cli.py"]
        previous = {
            "A.rst7": "A",
            "B.nc": "B",
            "hybrid_topology/cli.py": signature,
            "hybrid_topology/protein.py": "unchanged",
        }
        params = set(config.FIELDS["sidechain"]) | {
            "pair_beta_carbon",
            "bond_review_angstrom",
            "hard_hydrogen_A",
            "clash_review_angstrom",
        }
        original = ion_review.fingerprint(["trial", {}, {}, previous, {k: cfg[k] for k in params}])
        inputs = {
            **previous,
            "hybrid_topology/cli.py": "new",
            "hybrid_topology/solvent_sites.py": "new",
        }
        now = dict(inputs=inputs, batch="trial", edge={}, task={}, settings=cfg)
        self.assertEqual(sidechain_review.source_id(now, original), original)
        for key in ("A.rst7", "B.nc", "hybrid_topology/protein.py"):
            self.assertNotEqual(
                sidechain_review.source_id(dict(now, inputs={**inputs, key: "changed"}), original),
                original,
            )
        self.assertNotEqual(
            sidechain_review.source_id(
                dict(now, settings=dict(cfg, sidechain_frames=100)), original
            ),
            original,
        )
        self.assertNotEqual(
            sidechain_review.source_id(dict(now, batch="other"), original), original
        )
        self.assertNotEqual(sidechain_review.source_id(now, "forged"), "forged")
        now["sidechain_review"] = {"candidate": "C001"}
        for mod in (review, water_review, ion_review):
            start = mod.source_id(now)
            if mod is review:
                updated = dict(now, settings=dict(cfg, salt_seed=42))
            else:
                updated = dict(now, solvent_ion_review={"manual_site": 2})
            self.assertNotEqual(start, mod.source_id(updated))


@unittest.skipUnless(HAVE_NUMERIC, "需要 NumPy 与 ParmEd")
class Solvent(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.cfg = dict(config.load(), salt_search_points=8, salt_choices=2)
        self.p, _, self.b = fixture(["ALA"] * 3, ["ALA", "SER", "ALA"], 109.471219)
        self.a = molecule(["ALA"] * 3, angle=109.471219, water_count=8)
        self.place = geometry.graft(self.a, self.b, self.p.changes, self.cfg)
        self.na, self.cl = ion_pairs.ions(self.a, self.cfg)
        self.index = int(self.na[0])
        self.n = self.index + 1
        self.ids = water_contacts.inventory(self.a)
        self.start = self.a.xyz[self.index].copy()
        hydrogen = geometry.names(self.b.parm.residues[1])["HG"]
        self.target = self.place.xyz[hydrogen] + [0, 1.49, 0]
        self.a.xyz[self.index] = self.target
        self.points = (
            np.random.default_rng(self.cfg["salt_seed"]).random((2, 3)) @ self.a.box.matrix
        )
        self.arrange("na")
        self.table = self.root / review.TABLE
        self.pair = dict(
            frames=20,
            first_ps=5,
            last_ps=100,
            stable_partners="",
            max_fraction=0.0,
            max_span_ps=0.0,
        )

    def arrange(self, sp):
        # 两个四面体水合空隙。水氧与氢都在同一刚体上，水合取向随离子符号改变。
        directions = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
        for k, point in enumerate(self.points):
            for j, u in enumerate(directions):
                v = np.cross(u, [1, 0, 0])
                v /= np.linalg.norm(v)
                o = point + (2.67 if sp == "na" else 3.28) * u
                axis = u if sp == "na" else -u
                self.a.xyz[self.ids[k * 4 + j]] = [o, o + axis, o + v]
        self.a.parm.coordinates = self.a.xyz

    def groups(self):
        return solvent_ions.contacts(self.a, self.b, self.place, self.cfg)

    def history(self, *, hits=1, exchange=False, stable_pair=False):
        observer = solvent_ions.History(self.a, [self.n], self.cfg)
        for j in range(20):
            xyz = self.a.xyz.copy()
            if j < 20 - hits:
                xyz[self.index] = self.start
                if exchange:
                    xyz[self.na[1 + j % 2]] = self.target
            observer.observe(xyz, self.a.box)
        pair = dict(self.pair, stable_partners="99") if stable_pair else self.pair
        return observer.result(self.n, pair)

    def details(self, stats=None, sites=True):
        history = {self.n: stats or self.history()}
        groups = self.groups()
        bulk = solvent_sites.Bulk(self.a, self.cfg)
        options = (
            bulk.choices(groups, solvent_sites.solutes(self.a, self.b, self.place), history)
            if sites
            else {}
        )
        return review.evidence(self.p, "source", groups, options, history)

    def accept(self, **values):
        row = common.read_csv(self.table)[0]
        row.update(confirmed="YES", note="synthetic")
        row.update(values)
        common.write_csv(self.table, [row])
        return review.Review(self.root).approved(self.p, "source")

    def test_periodic_hydrogen_clash_and_other_ion_kind(self):
        hits = self.groups()
        self.assertEqual(list(hits), [self.n])
        self.assertEqual({r["endpoint"] for r in hits[self.n]}, {"B"})
        self.assertEqual(hits[self.n][0]["cause"], "HYDROGEN")
        self.assertEqual(hits[self.n][0]["distance_A"], 1.49)
        self.a.xyz[self.index] += self.a.box.matrix[1]
        self.assertEqual(hits, self.groups())
        self.a.xyz[self.index] = self.start
        self.a.xyz[self.cl[0]] = self.target
        self.arrange("cl")
        hits = self.groups()
        n = int(self.cl[0] + 1)
        self.assertEqual(hits[n][0]["species"], "Cl-")
        stats = {n: dict(protected="")}
        points = solvent_sites.Bulk(self.a, self.cfg).choices(
            hits, solvent_sites.solutes(self.a, self.b, self.place), stats
        )
        self.assertEqual(len(points[n]), 2)
        self.assertEqual(points[n][0]["oriented"], 4)

    def test_protection_distinguishes_exchange_and_transient(self):
        one = self.history()
        self.assertEqual(one["resident"], 0.05)
        self.assertEqual(one["protected"], "")
        switch = self.history(exchange=True)
        self.assertEqual(switch["resident"], 0.05)
        self.assertEqual(switch["occupied"], 1)
        self.assertIn("OCCUPIED_SITE", switch["protected"])
        self.assertIn("STABLE_PAIR", self.history(stable_pair=True)["protected"])
        self.cfg["stable_fraction"] = 0.99
        self.assertNotIn("RESIDENT", self.history(hits=10)["protected"])
        self.assertIn("RESIDENT", self.history(hits=11)["protected"])
        self.a.xyz[self.index] = self.a.xyz[geometry.names(self.a.parm.residues[1])["O"]]
        self.assertIn("PROTEIN", self.history(hits=20)["protected"])

    def test_protected_block_no_site_and_pending(self):
        stats = self.history(exchange=True)
        details = self.details(stats)
        review.Review(self.root).save([details])
        row = common.read_csv(self.table)[0]
        self.assertEqual((row["suggested_action"], row["confirmed"]), ("HOLD", "PENDING"))
        for action in ("KEEP", "MOVE", "HOLD", ""):
            with self.assertRaises(ValueError):
                self.accept(manual_action=action)
        with self.assertRaisesRegex(ValueError, "证据变化"):
            review.Review(self.root).save([self.details()])
        missing = review.suggestions(self.details(sites=False))[0]
        self.assertEqual(missing["suggested_action"], "NO_SITE")

    def test_manual_override_geometry_replay_and_tamper(self):
        details = self.details()
        review.Review(self.root).save([details])
        (row,) = common.read_csv(self.table)
        self.assertEqual((row["suggested_action"], row["site_count"]), ("MOVE", "2"))
        for data in (
            dict(confirmed="PENDING"),
            dict(manual_action="KEEP"),
            dict(manual_site="0"),
            dict(manual_action="HOLD"),
            dict(note=""),
            dict(manual_site="3"),
        ):
            common.write_csv(self.table, [row])
            with self.assertRaises(ValueError):
                self.accept(**data)
        common.write_csv(self.table, [row])
        choice = self.accept(manual_site="2")
        initial = self.a.xyz.copy()
        moved, audit = solvent_sites.apply(
            self.a, self.b, self.place, self.cfg, choice, materialize=True
        )
        self.assertEqual(len(audit["moves"]), 1)
        np.testing.assert_allclose(moved.xyz[self.index], self.points[1], rtol=0, atol=1e-7)
        np.testing.assert_array_equal(self.a.xyz, initial)
        np.testing.assert_array_equal(self.a.parm.coordinates, initial)
        np.testing.assert_array_equal(moved.xyz[self.ids], initial[self.ids])
        self.assertEqual(solvent_ions.contacts(moved, self.b, self.place, self.cfg), {})
        damaged = deepcopy(choice)
        damaged["decisions"][0]["destination"]["xyz_A"] = self.target.tolist()
        with self.assertRaises(ValueError):
            solvent_sites.apply(self.a, self.b, self.place, self.cfg, damaged)
        item = dict(details[0], protected="forged")
        common.write_csv(self.root / review.DETAILS, [item])
        with self.assertRaises(ValueError):
            review.Review(self.root)

    def test_empty_bulk_is_not_a_hydrated_site(self):
        self.assertIsNone(
            solvent_sites.hydration(self.a, self.ids, self.index, np.zeros(3), self.cfg)
        )
        center = self.points[0]
        self.a.xyz[self.ids[0, 1]] = center
        self.assertIsNone(solvent_sites.hydration(self.a, self.ids, self.index, center, self.cfg))

    def test_post_water_hydration_is_rechecked(self):
        review.Review(self.root).save([self.details()])
        choice = self.accept()
        moved, _ = solvent_sites.apply(self.a, self.b, self.place, self.cfg, choice)
        solvent_sites.check_after_water(moved, choice, self.cfg)
        moved.xyz[self.ids[0]] += [10, 0, 0]
        with self.assertRaisesRegex(ValueError, "水合壳"):
            solvent_sites.check_after_water(moved, choice, self.cfg)

    def test_multiple_salts_get_compatible_independent_choices(self):
        self.a.xyz[self.na[1]] = self.target + [0, 0, 0.01]
        groups = self.groups()
        options = solvent_sites.Bulk(self.a, self.cfg).choices(
            groups,
            solvent_sites.solutes(self.a, self.b, self.place),
            {n: dict(protected="") for n in groups},
        )
        self.assertEqual([len(r) for r in options.values()], [1, 1])
        x, y = [np.array(s[0]["xyz_A"]) for s in options.values()]
        self.assertGreater(np.linalg.norm(self.a.box.delta(x - y)), self.cfg["salt_spacing_A"])

    def test_review_keep_must_be_explicit_and_explained(self):
        # 合成模型的短距只留 REVIEW，受保护时不可改成 MOVE。
        self.cfg.update(salt_hard_h_A=1.4, salt_lj_review_kcal=2000.0, salt_lj_block_kcal=3000.0)
        details = self.details(self.history(exchange=True))
        review.Review(self.root).save([details])
        self.assertEqual(details[0]["severity"], "REVIEW")
        for action in ("", "MOVE", "HOLD"):
            with self.assertRaises(ValueError):
                self.accept(manual_action=action)
        approval = self.accept(manual_action="KEEP")
        a, audit = solvent_sites.apply(self.a, self.b, self.place, self.cfg, approval)
        self.assertIs(a, self.a)
        self.assertEqual(audit["kept"], [self.n])

    def test_order_independent_candidates_and_coion_exclusion(self):
        groups = self.groups()
        heavy = solvent_sites.solutes(self.a, self.b, self.place)
        bulk = solvent_sites.Bulk(self.a, self.cfg)
        stats = {self.n: self.history()}
        before = bulk.choices(groups, heavy, stats)
        bulk.choices(groups, np.vstack((heavy, self.points[0])), stats)
        self.assertEqual(before, bulk.choices(groups, heavy, stats))
        pool = ion_pairs.rank(
            self.a,
            1,
            self.cfg,
            {self.n: self.pair},
            [dict(atom=self.n, solute_A=30, site_A=30)],
            {self.n},
        )
        self.assertEqual(pool[0]["exclusion"], "SOLVENT_ION")

    def test_joint_gate_scan_cache_and_build_copy(self):
        task = self.p
        other = replace(
            task, edge=replace(task.edge, comparison="other", folder="parent_vs_offspring/a/other")
        )
        for case, state in ((task.a, self.a), (task.b, self.b)):
            case.directory = lambda stage, name=case.name: self.root / name / str(stage)
            for path in records.endpoint_paths(case):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("input")
            path = case.directory(8) / "npt3.nc"

            def edit(v):
                v["coordinates"][:-1, self.index, :] = self.start

            write_bath(path, state, edit if case is task.a else None)
            (path.parent / "npt3.complete.json").write_text(
                json.dumps({"outputs": {path.name: common.digest(path)}})
            )
        batch = [task, other]
        path = self.root / "10"
        args = SimpleNamespace(mode="salt-suggest", jobs=1, verify_all=False)

        def run(mode, deep=False):
            args.mode, args.verify_all = mode, deep
            return cli.run_groups(batch, args, self.cfg)

        with (
            patch.object(cli, "load", return_value=self.cfg),
            patch.object(cli, "HERE", path),
            patch.object(plan, "HERE", path),
            patch.object(records, "fingerprints", return_value={"a": "input"}),
            patch.object(cli, "verify_endpoint"),
            patch.object(cli, "verify_disulfides"),
            patch.object(cli, "metadata", return_value=([dict(pdb_chain="H")] * 3, {})),
            patch.object(
                build, "load_physical", side_effect=lambda c, *_: self.a if c == task.a else self.b
            ),
            patch.object(ion_pairs, "scan_pairs", wraps=ion_pairs.scan_pairs) as scan,
        ):
            root = confirm_sidechains(batch, self.cfg)
            (root / water_review.TABLE).write_text("old water")
            (root / water_review.DETAILS).write_text("old details")
            old = {f: f.read_bytes() for f in root.iterdir()}
            with self.assertRaisesRegex(ValueError, "普通离子"):
                run("suggest")
            with patch.object(water_contacts, "contacts", side_effect=AssertionError):
                self.assertEqual([r["status"] for r in run("salt-suggest")], ["SUGGESTED"] * 2)
                run("salt-suggest")
            self.assertEqual(scan.call_count, 1)
            self.assertFalse(task.after_ions.exists())
            salt = root / review.TABLE
            rows = common.read_csv(salt)
            self.assertEqual([r["confirmed"] for r in rows], ["PENDING"] * 2)
            rows[0].update(confirmed="YES", note="synthetic")
            common.write_csv(salt, rows)
            with self.assertRaisesRegex(ValueError, "未确认"):
                run("suggest")
            self.assertFalse(task.after_ions.exists())
            rows[1].update(confirmed="YES", note="synthetic")
            common.write_csv(salt, rows)
            self.assertEqual([r["status"] for r in run("salt-review", True)], ["APPROVED"] * 2)
            self.assertEqual(scan.call_count, 2)
            self.assertEqual([r["status"] for r in run("suggest")], ["SUGGESTED"] * 2)
            self.assertTrue(all(k.read_bytes() == v for k, v in old.items()))
            self.assertFalse((task.after_ions / ion_review.TABLE).exists())
            f = task.after_ions / water_review.TABLE
            water = common.read_csv(f)
            self.assertTrue(all(r["confirmed"] == "PENDING" for r in water))
            common.write_csv(f, [dict(r, confirmed="YES") for r in water])
            self.assertEqual([r["status"] for r in run("review", True)], ["APPROVED"] * 2)
            expected = records.identity(task, self.cfg)
            records.approvals(
                task,
                expected,
                None,
                water_review.Review(task.after_ions),
                sidechain_review.Review(root),
                review.Review(root),
            )
            work = self.root / "output"
            work.mkdir()
            result = build.build(
                work,
                task,
                self.a,
                self.b,
                self.cfg,
                water=expected["water_review"],
                solvent=expected["solvent_ion_review"],
                sidechain=confirmed_end(task, self.a, self.b, self.cfg),
            )
            records.verify_solvent(work, expected, result)
            self.assertEqual(result["moved_solvent_ions"], 1)
            mapping = next(
                r
                for r in common.read_csv(work / "atom_mapping.csv")
                if r["source_a_atom"] == str(self.n)
            )
            self.assertEqual(
                (mapping["role"], mapping["coordinate_source"]),
                ("shared", "A_solvent_ion_relocated"),
            )
            self.assertTrue(mapping["lambda1_atom"])
            self.assertEqual(result["water_count"], 8)
            self.assertFalse(task.directory.exists())
            # 第 11 步只做独立坐标回放，弛豫和 PMEMD 均由断言拦截。
            from window_sampling import validation

            job = SimpleNamespace(
                initial=work / "hybrid.rst7",
                cfg={"validation": {}},
                plan=SimpleNamespace(directory=work, a=task.a, b=task.b, changes=task.changes),
                source=expected,
                ions=[],
            )
            with (
                patch.object(
                    validation,
                    "load_physical",
                    side_effect=lambda c, *_: self.a if c == task.a else self.b,
                ),
                patch.object(validation, "metadata"),
                patch.object(validation.hybrid, "load", return_value=self.cfg),
                patch.object(
                    validation.relaxation, "run", side_effect=lambda obj, a, *_: (a, "verified")
                ) as relax,
                patch.object(validation.engine, "execute", side_effect=AssertionError),
            ):
                probe = validation.Probes(job, None, None, work, work)
                self.assertEqual(probe.prepare_coordinates(), "verified")
                np.testing.assert_allclose(
                    probe.references[0].xyz[self.index], self.points[0], atol=1e-7, rtol=0
                )
                probe.xyz[int(mapping["hybrid_atom"]) - 1, 0] += 0.5
                with self.assertRaisesRegex(ValueError, "A 端回放"):
                    probe.prepare_coordinates()
                self.assertEqual(relax.call_count, 1)
            audit = work / "solvent_ion_relocation.json"
            data = json.loads(audit.read_text())
            data["moves"][0]["hybrid_atom"] += 1
            audit.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "编号"):
                records.verify_solvent(work, expected, result)
            rows[1].update(manual_site="2")
            common.write_csv(salt, rows)
            self.assertEqual(sorted(r["status"] for r in run("review")), ["APPROVED", "FAIL"])
            with self.assertRaisesRegex(ValueError, "过期"):
                run("run")
