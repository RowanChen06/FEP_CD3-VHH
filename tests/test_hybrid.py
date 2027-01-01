"""阶段 10 的只读清单测试和临时双拓扑测试。项目端点不参与任何构建。"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
FW = "ADI-98218_seed_10086"
NB = "h-NbBCII10"
sys.path[:0] = [str(REPO / FW), str(REPO)]

import fep_common as common

from hybrid_topology import cli, config, ion_review, plan, records, water_review

try:
    import numpy as np
    from hybrid_toy import (
        clear_solvent,
        confirm_clear,
        confirmed_end,
        fixture,
        write_bath,
    )
    from parmed.amber import AmberParm, Rst7
except ImportError:
    HAVE_PARMED = False
else:
    HAVE_PARMED = True
    from hybrid_topology import assembly, build, geometry, ion_pairs, validation


def chosen(task, a):
    """已知玩具体系的前几个同号离子均符合距离要求，单测只提供明确选中的原编号。"""
    if not task.delta:
        return []
    species = "Na+" if task.delta > 0 else "Cl-"
    return [
        dict(atom=atom.idx + 1, species=species, decision_id="toy", stable_partners="")
        for atom in a.parm.atoms
        if atom.residue.name == species
    ][: abs(task.delta)]


def edge(a, b, step=""):
    return dict(
        comparison_id="A__to__B",
        comparison_type="parent_vs_parent",
        relative_dir="parent_vs_parent/A__to__B",
        endpoint_a="A",
        endpoint_b="B",
        status="planned",
        transformation_id=step,
        step_from=a,
        step_to=b,
    )


class Planning(unittest.TestCase):
    def test_archived_plans_and_charge_counts(self):
        for fw, n, charged, label, ions in ((FW, 26, 16, "S105H", 20), (NB, 18, 4, "E105H", 4)):
            command = ["bash", REPO / "run_fep.sh", fw, "10", "--all", "--dry-run"]
            run = subprocess.run(
                command,
                cwd=REPO.parent,
                capture_output=True,
                text=True,
                env=dict(
                    os.environ,
                    FEP_CONFIG=str(REPO / "environment/server.env"),
                    FEP_PYTHON=sys.executable,
                    FEP_NVIDIA_SMI="/no_gpu",
                    PMEMD="/no_amber",
                    AMBER_ENV="/not_loaded",
                ),
            )
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn(f"{n} 个体系，其中 {charged} 个改变净电荷", run.stdout)
            self.assertIn(f"{label}(:295", run.stdout)
            self.assertIn(f"{label}(:105", run.stdout)
            self.assertEqual(run.stdout.count("COION"), charged)
            self.assertIn(f"需确认 {ions} 个补偿离子", run.stdout)

    def test_direction_and_inactive_edges(self):
        self.assertEqual(plan.edges([edge("", "")])[0].a, "A")
        tasks = [
            edge("C", "B", "two"),
            edge("A", "C", "one"),
            dict(edge("A", "B", "old"), status="disabled"),
        ]
        self.assertEqual([e.step for e in plan.edges(tasks)], ["one", "two"])
        for broken in (
            [edge("A", "C", "one")],
            [edge("A", "C", "x"), edge("C", "B", "x")],
            [edge("A", "B", "x"), edge("C", "A", "y")],
            [edge("A", "A", "x")],
            [edge("A", "B", "../x")],
            [edge("A", "B")],
            [dict(edge("", ""), relative_dir="../A__to__B")],
        ):
            with self.assertRaises(ValueError):
                plan.edges(broken)

    def test_early_stages_include_registered_intermediates(self):
        original = common.read_csv

        def read(path):
            if path.name == "transformation_manifest.csv":
                return [
                    dict(
                        endpoint_a="p246",
                        endpoint_b="p246_f015_rep3",
                        status="planned",
                        step_from="p246",
                        step_to="p246_f015_rep11",
                    )
                ]
            return original(path)

        with patch.object(common, "read_csv", side_effect=read):
            cases = common.cases(SimpleNamespace(all=True, design=None, system="VHH"), 5)
        self.assertEqual({c.name for c in cases}, {"p246", "p246_f015_rep3", "p246_f015_rep11"})

    def test_legs_and_source_constraints(self):
        edges, lookup = plan.select(["p246__to__p246_f025_rep2"])
        cache = {}
        cfg = config.load()
        plans = plan.paired_plans(edges[0], lookup, cache, cfg)
        self.assertEqual([p.delta for p in plans], [-2, -2])
        self.assertEqual([c.amber for c in plans[0].changes], [217, 246])
        self.assertEqual(plans[0].mutations, "S27D S56D")
        with self.assertRaisesRegex(ValueError, "净电荷变化"):
            plan.paired_plans(edges[0], lookup, cache, dict(cfg, mode="reject"))
        free = [cache[n, "VHH"][1] for n in (edges[0].a, edges[0].b)]
        with (
            patch.dict(free[0], amber_inputs_sha256="a" * 64),
            patch.dict(free[1], amber_inputs_sha256="a" * 64),
            self.assertRaisesRegex(ValueError, "复合物和游离态的 Amber 参数来源"),
        ):
            plan.paired_plans(edges[0], lookup, cache, cfg)
        metrics = cache[edges[0].b, "VHH"][1]
        metrics["solute_charge_e"] += 1
        with self.assertRaisesRegex(ValueError, "两支"):
            plan.paired_plans(edges[0], lookup, cache, cfg)

    def test_config_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cfg.toml"
            for src, dest in (
                ('mode = "coion"', 'mode = "ignore"'),
                ("20.0", "nan"),
                ("0.0001", "0.51"),
                ("pair_beta_carbon = true", "pair_beta_carbon = 1"),
                ("multi_site_review_from", "multi"),
                ("stable_fraction = 0.30", "stable_fraction = 1.01"),
                ("stable_span_ps = 50.0", "stable_span_ps = 1000.0"),
                ("min_frames = 20", "min_frames = 1"),
                ("lj_block_kcal = 10.0", "lj_block_kcal = 4.99"),
                ("persistent_fraction = 0.30", "persistent_fraction = 1.2"),
                ("bulk_spacing_A = 7.0", "bulk_spacing_A = 2.99"),
                ("orientations = 48", "orientations = 3.5"),
                ("contact_angstrom = 3.5", "contact_angstrom = 0.0"),
            ):
                path.write_text(config.CONFIG.read_text().replace(src, dest))
                with self.assertRaises(ValueError):
                    config.load(path)

    def test_optional_engine_is_checked_only_when_selected(self):
        config.runtime.cache_clear()

        def load(name):
            if name == "sander":
                raise ImportError("missing library")
            return SimpleNamespace(__version__="fixture")

        try:
            with patch.object(config, "import_module", side_effect=load):
                self.assertEqual(set(config.runtime("off")), {"numpy", "parmed"})
                with self.assertRaisesRegex(RuntimeError, "sander.+missing library"):
                    config.runtime("sander")
        finally:
            config.runtime.cache_clear()

    def test_stale_or_unapproved_endpoint_not_accepted(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(records, "ROOT", Path(tmp)),
            patch.object(records.endpoints, "prepare"),
            patch.object(records.endpoints, "check") as check,
            patch.object(records, "disulfide_review") as ss,
        ):
            case = SimpleNamespace(name="example", system="VHH", directory=lambda step: Path(tmp))
            report = Path(tmp) / "endpoint_check.csv"
            source = dict(status="PASS", notes="", design_id="example", restart_natom=123)
            check.return_value = source
            common.write_csv(report, [source], records.endpoints.FIELDS)
            records.verify_endpoint(case)
            ss.return_value.preflight.assert_called_once()
            self.assertEqual(ss.return_value.preflight.call_args.kwargs["stage"], 10)
            ss.return_value.preflight.side_effect = ValueError("二硫键 HOLD")
            with self.assertRaisesRegex(ValueError, "HOLD"):
                records.verify_endpoint(case)
            ss.return_value.preflight.side_effect = None
            check.return_value = dict(source, restart_natom=124)
            with self.assertRaisesRegex(ValueError, "restart_natom"):
                records.verify_endpoint(case)
            for status in ("REVIEW", "FAIL"):
                common.write_csv(report, [dict(source, status=status)], records.endpoints.FIELDS)
                with self.assertRaisesRegex(ValueError, "尚未通过"):
                    records.verify_endpoint(case)

    def test_preflight_waits_and_does_not_build(self):
        from hybrid_topology.cli import group

        edges, lookup = plan.select(["p246__to__p246_f025_rep11"])
        cfg = config.load()
        task = plan.paired_plans(edges[0], lookup, {}, cfg)[0]
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(plan, "HERE", Path(tmp)),
            patch("hybrid_topology.cli.HERE", Path(tmp)),
            patch("hybrid_topology.cli.endpoint_paths", return_value=[Path("/no/such/file")]),
            patch("hybrid_topology.cli.publication", side_effect=AssertionError),
        ):
            self.assertEqual(group([task], cfg, "check", False)[0]["status"], "WAITING")

    def test_completion_and_conflict_protection(self):
        edges, lookup = plan.select(["p246__to__p246_f015_rep3"])
        cfg = config.load()
        task = plan.paired_plans(edges[0], lookup, {}, cfg)[0]
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(plan, "HERE", Path(tmp)),
            patch.object(records, "fingerprints", return_value={"source": "hash"}),
            patch.object(records, "runtime", return_value={}),
            patch.object(records, "verify_water"),
            patch.object(records, "verify_solvent"),
            patch.object(records, "verify_sidechain"),
        ):
            expected = records.identity(task, cfg)
            expected["sidechain_review"] = {"selection": {"status": "PASS"}}
            with records.publication(task, expected) as (work, out):
                for filename in records.REQUIRED:
                    path = work / filename
                    path.parent.mkdir(exist_ok=True)
                    path.write_text("fake")
                (work / "coions.json").write_text(
                    json.dumps(dict(delta_charge_e=0, mode=cfg["mode"], selected=[]))
                )
                common.write_csv(work / "validation/geometry_review.csv", [], ["lambda", "issue"])
                common.write_csv(
                    work / "validation/endpoint_validation.csv",
                    [
                        {
                            "lambda": k,
                            "topology_status": "PASS",
                            "geometry_status": "PASS",
                            "numerical_status": "NOT_RUN",
                        }
                        for k in range(2)
                    ],
                )
                out.update(
                    quality="PASS", review_codes="", coion_count=0, numerical_status="NOT_RUN"
                )
            with records.publication(task, expected) as (work, out):
                self.assertIsNone(work)
                self.assertEqual(out["quality"], "PASS")
            with self.assertRaises(ValueError):
                records.verify_result(task.directory, dict(expected, settings={}))
            (task.directory / "hybrid.rst7").write_text("truncated")
            with self.assertRaises(ValueError):
                records.verify_result(task.directory, expected)

    def test_geometry_alerts_cannot_be_erased_on_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "validation").mkdir()
            geometry = path / "validation/geometry_review.csv"
            endpoints = path / "validation/endpoint_validation.csv"
            common.write_csv(
                geometry,
                [{"lambda": 1, "issue": "SOFTCORE_CONTACT"}, {"lambda": 0, "issue": "GRAFT_BOND"}],
            )
            common.write_csv(
                endpoints,
                [
                    {
                        "lambda": i,
                        "topology_status": "PASS",
                        "geometry_status": "REVIEW",
                        "numerical_status": "NOT_RUN",
                    }
                    for i in range(2)
                ],
            )
            expected = dict(required_reviews=[], sidechain_review={"selection": {"status": "PASS"}})
            valid = dict(
                numerical_status="NOT_RUN",
                review_codes="GRAFT_BOND|SOFTCORE_CONTACT",
                quality="REVIEW",
            )
            records.verify_quality(path, expected, valid)
            for change in (dict(quality="PASS", review_codes=""), dict(review_codes="GRAFT_BOND")):
                with self.assertRaisesRegex(ValueError, "复核项"):
                    records.verify_quality(path, expected, valid | change)
            common.write_csv(geometry, [{"lambda": 1, "issue": "SOFTCORE_CONTACT"}])
            with self.assertRaisesRegex(ValueError, "几何明细"):
                records.verify_quality(path, expected, valid)


@unittest.skipUnless(HAVE_PARMED, "安装兼容的 NumPy 与 ParmEd 后进行小型图构建测试")
class HybridTopology(unittest.TestCase):
    def test_group_uses_one_parent_and_publishes_once(self):
        first, a, b = fixture(["ALA", "SER", "ALA"], ["ALA", "THR", "ALA"])
        other, _, c = fixture(["ALA", "SER", "ALA"], ["ALA", "ASP", "ALA"])
        second = replace(
            other,
            a=first.a,
            b=SimpleNamespace(name="c", system="VHH"),
            edge=replace(
                other.edge,
                comparison="second",
                end="c",
                b="c",
                folder="parent_vs_offspring/a/second",
            ),
        )
        cfg = config.load()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dest = root / "10"
            definitions = []
            meta = {}
            for case, state in [(first.a, a), (first.b, b), (second.b, c)]:
                case.directory = lambda step, name=case.name: root / name / str(step)
                for path in records.endpoint_paths(case):
                    path.parent.mkdir(exist_ok=True, parents=True)
                    path.write_text("stub")
                state.parm.write_parm(str(case.directory(4) / "system.prmtop"))
                rst = Rst7(natom=len(state.parm.atoms), title="test NPT", time=10.0)
                rst.coordinates = state.xyz
                rst.vels = np.ones_like(state.xyz) * 0.01
                rst.box = state.box.values
                rst.write(str(case.directory(8) / "npt3.rst7"))
                write_bath(case.directory(8) / "npt3.nc", state)
                meta[case.name] = (
                    [dict(amber_resname=r.name) for r in state.parm.residues[: state.residues]],
                    dict(
                        total_atoms=len(state.parm.atoms),
                        solute_charge_e=-1 if case.name == "c" else 0,
                    ),
                )
            for p in (first, second):
                definitions.append(
                    dict(
                        edge("", ""),
                        comparison_id=p.edge.comparison,
                        comparison_type=p.edge.kind,
                        endpoint_a=p.edge.start,
                        endpoint_b=p.edge.end,
                        relative_dir=p.edge.folder,
                    )
                )
            manifest = root / "transformations.csv"
            common.write_csv(manifest, definitions)
            with (
                patch.object(plan, "HERE", dest),
                patch.object(cli, "HERE", dest),
                patch.object(records, "MANIFEST", manifest),
                patch.object(records, "fingerprints", return_value={}),
                patch.object(cli, "verify_endpoint") as verify,
                patch.object(cli, "metadata", side_effect=lambda x: meta[x.name]),
                patch.object(build, "load_physical", wraps=build.load_physical) as reader,
            ):
                dest.mkdir()
                with patch.object(cli, "verify_disulfides"):
                    dest = confirm_clear([first, second], cfg)
                    args = SimpleNamespace(mode="suggest", jobs=1, verify_all=False)
                    suggested = cli.run_groups([first, second], args, cfg)
                    self.assertEqual(
                        [r["status"] for r in suggested], ["SUGGESTED", "SUGGESTED"], suggested
                    )
                    args.mode = "run"
                    with self.assertRaisesRegex(ValueError, "未确认"):
                        cli.run_groups([first, second], args, cfg)
                self.assertFalse(first.directory.exists())
                self.assertFalse(second.directory.exists())
                waters = common.read_csv(dest / water_review.TABLE)
                self.assertEqual([r["severity"] for r in waters], ["CLEAR", "CLEAR"])
                common.write_csv(
                    dest / water_review.TABLE, [dict(r, confirmed="YES") for r in waters]
                )
                decisions = common.read_csv(dest / ion_review.TABLE)
                self.assertEqual(len(decisions), 1)
                eligible = [
                    r for r in common.read_csv(dest / ion_review.DETAILS) if not r["exclusion"]
                ]
                selected = eligible[-1]["atom"]
                self.assertNotEqual(decisions[0]["suggested_atom"], selected)
                decisions[0].update(confirmed="YES", manual_atom=selected)
                common.write_csv(dest / ion_review.TABLE, decisions)
                book = ion_review.Review(dest)
                reader.reset_mock()
                verify.reset_mock()
                rows = cli.group([first, second], cfg, "run", False, book=book)
                self.assertEqual([x["status"] for x in rows], ["BUILT", "BUILT"], rows)
                self.assertEqual(reader.call_count, 3)
                self.assertEqual(verify.call_count, 3)
                self.assertEqual(rows[1]["quality"], "REVIEW")
                saved = json.loads((second.directory / "coions.json").read_text())["selected"]
                self.assertEqual([r["atom"] for r in saved], [int(selected)])
                self.assertGreater(saved[0]["hybrid_atom"], saved[0]["atom"])
                cli.summary(rows, SimpleNamespace(all=True, system="both", batch=first.batch))
                self.assertEqual(len(common.read_csv(dest.parent / "hybrid_build_summary.csv")), 2)
                self.assertEqual(cli.group([first], cfg, "run", False)[0]["status"], "SKIP")
                self.assertEqual(
                    cli.group([second], cfg, "status", True, book=book)[0]["status"], "VERIFIED"
                )
                self.assertEqual(reader.call_count, 3)
                # 改选有效离子也不能复用旧拓扑，单独补充备注不应使结果失效。
                decisions[0].update(manual_atom="")
                common.write_csv(dest / ion_review.TABLE, decisions)
                revised = ion_review.Review(dest)
                self.assertEqual(
                    cli.group([second], cfg, "run", False, book=revised)[0]["status"], "FAIL"
                )
                decisions[0].update(manual_atom=selected, note="核对通过")
                common.write_csv(dest / ion_review.TABLE, decisions)
                book = ion_review.Review(dest)
                self.assertEqual(
                    cli.group([second], cfg, "run", False, book=book)[0]["status"], "SKIP"
                )
                self.assertEqual(reader.call_count, 3)
                done = second.directory / records.MANIFEST_NAME
                detail = json.loads(done.read_text())
                detail["result"].update(quality="PASS", review_codes="")
                done.write_text(json.dumps(detail))
                self.assertEqual(
                    cli.group([second], cfg, "status", False, book=book)[0]["status"], "FAIL"
                )

    def test_npt_restart_and_solute_templates(self):
        task, a, _ = fixture(["ALA", "SER", "ALA"], ["ALA", "THR", "ALA"])
        cfg = config.load()
        rows = [dict(amber_resname=res.name) for res in a.parm.residues[: a.residues]]
        metrics = dict(total_atoms=len(a.parm.atoms), solute_charge_e=0)
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            task.a.directory = lambda stage: base / str(stage)
            for stage in (4, 8):
                task.a.directory(stage).mkdir()
            a.parm.write_parm(str(task.a.directory(4) / "system.prmtop"))
            restart = Rst7(natom=len(a.parm.atoms), title="test NPT state", time=200.0)
            restart.coordinates = a.xyz
            restart.box = [85.0, 85.0, 85.0, 90.0, 90.0, 90.0]
            path = str(task.a.directory(8) / "npt3.rst7")
            restart.write(path)
            with self.assertRaisesRegex(ValueError, "缺少速度"):
                build.load_physical(task.a, (rows, metrics), cfg)
            restart.vels = np.ones_like(a.xyz) * 0.01
            restart.write(path)
            loaded = build.load_physical(task.a, (rows, metrics), cfg)
            self.assertEqual(loaded.solute, a.solute)
            np.testing.assert_allclose(loaded.xyz, a.xyz)
            np.testing.assert_allclose(loaded.box.values, restart.box)
            rows[1]["amber_resname"] = "ASP"
            with self.assertRaisesRegex(ValueError, "模板"):
                build.load_physical(task.a, (rows, metrics), cfg)

    def test_both_physical_projections_and_mask_pairing(self):
        for x, y, nions in (
            (["SER"], ["THR"], 0),
            (["SER", "SER"], ["ASP", "ASP"], 2),
            (["ASP"], ["HIE"], 1),
            (["GLY"], ["ALA"], 0),
            (["PRO"], ["HIE"], 0),
            (
                ["SER", "ASP", "SER", "SER", "ALA", "THR"],
                ["ASP", "SER", "HIE", "THR", "SER", "ALA"],
                0,
            ),
        ):
            with self.subTest(source=x, target=y), tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                task, a, b = fixture(["ALA", *x, "ALA"], ["ALA", *y, "ALA"], 109.471219)
                cfg = config.load()
                water = dict(count=1, source_id="synthetic", clearance="confirmed", decisions=[])
                outcome = build.build(
                    work,
                    task,
                    a,
                    b,
                    cfg,
                    approved=chosen(task, a),
                    water=water,
                    solvent=clear_solvent(),
                    sidechain=confirmed_end(task, a, b, cfg),
                )
                self.assertEqual(outcome["coion_count"], nions)
                self.assertEqual(outcome["pmemd_status"], "NOT_RUN")
                masks = json.loads((work / "masks.json").read_text())
                groups = masks["atom_indices_1_based"]
                for side in (1, 2):
                    self.assertLess(set(groups[f"scmask{side}"]), set(groups[f"timask{side}"]))
                self.assertFalse(set(groups["timask1"]) & set(groups["timask2"]))
                mapped = common.read_csv(work / "atom_mapping.csv")
                for i, j in masks["matched_pairs_1_based"]:
                    self.assertEqual(mapped[i - 1]["atom_name"], mapped[j - 1]["atom_name"])
                self.assertEqual(sum(r["role"] == "a_coion" for r in mapped), nions)
                checks = common.read_csv(work / "validation/endpoint_validation.csv")
                self.assertEqual([r["topology_status"] for r in checks], ["PASS", "PASS"])
                self.assertTrue(
                    all(abs(float(r["net_charge_e"])) < cfg["charge_tolerance_e"] for r in checks)
                )
                cross = json.loads((work / "validation/cross_endpoint_14.json").read_text())
                self.assertEqual(cross["remaining_cross_endpoint_terms"], 0)
                self.assertFalse(Rst7.open(str(work / "hybrid.rst7")).hasvels)
                self.assertEqual(len(AmberParm(str(work / "hybrid.prmtop")).atoms), len(mapped))
                self.assertIn("clambda=1.0", (work / "validation/lambda1.in").read_text())

    def test_neutrality_and_missing_bulk_ions(self):
        for x, y, charge in (("SER", "ASP", -1), ("ASP", "SER", 1)):
            task, a, b = fixture(["ALA", x, "ALA"], ["ALA", y, "ALA"])
            cfg = config.load()
            placement = geometry.graft(a, b, task.changes, cfg)
            ions = ion_pairs.validated_ions(a, b, placement, task.delta, cfg, chosen(task, a))
            self.assertEqual(ions[0]["charge_e"], charge)
            self.assertEqual(ions[0]["species"], "Cl-" if charge < 0 else "Na+")
            with self.assertRaisesRegex(ValueError, "体相"):
                ion_pairs.validated_ions(
                    a, b, placement, task.delta, dict(cfg, min_solute_angstrom=200), chosen(task, a)
                )

    def test_nonzero_cross_terms_cannot_be_removed(self):
        task, a, b = fixture(["ALA", "SER", "ALA"], ["ALA", "THR", "ALA"])
        placed = geometry.graft(a, b, task.changes, config.load())
        parm, rows = assembly.assemble(a, b, placed, [])
        mask = assembly.make_masks(parm, rows, task)
        groups = validation.topology_endpoint_sets(mask)
        bad = next(
            t
            for t in parm.angles
            if validation.crosses_endpoints((t.atom1.idx, t.atom2.idx, t.atom3.idx), groups)
        )
        bad.type.k = 1.0
        with self.assertRaisesRegex(ValueError, "力常数"):
            validation.clean_cross_endpoint_terms(parm, mask)

    def test_coion_contact_with_water_is_reviewed(self):
        task, a, b = fixture(["ALA", "SER", "ALA"], ["ALA", "ASP", "ALA"])
        cfg = config.load()
        placement = geometry.graft(a, b, task.changes, cfg)
        ions = ion_pairs.validated_ions(a, b, placement, task.delta, cfg, chosen(task, a))
        parm, rows = assembly.assemble(a, b, placement, ions)
        mask = assembly.make_masks(parm, rows, task)["atom_indices_1_based"]
        ion = next(i for i, r in enumerate(rows) if r["role"] == "a_coion")
        oxygen = next(
            i
            for i, atom in enumerate(parm.atoms)
            if atom.residue.name == "WAT" and atom.name == "O"
        )
        xyz = parm.coordinates
        xyz[oxygen] = xyz[ion] + [1.3, 0, 0]
        parm.coordinates = xyz
        active = {i for i, row in enumerate(rows) if row["lambda0_atom"] is not None}
        issues = validation.check_contacts(parm, mask["scmask1"], active, a.box, cfg)
        self.assertTrue(
            any(
                row["issue"] == "SOFTCORE_CONTACT"
                and {row["atom1"], row["atom2"]} == {ion + 1, oxygen + 1}
                for row in issues
            )
        )

    def test_projection_detects_parameter_corruption(self):
        task, a, b = fixture(["ALA", "SER", "ALA"], ["ALA", "THR", "ALA"])
        placed = geometry.graft(a, b, task.changes, config.load())
        parm, rows = assembly.assemble(a, b, placed, [])
        active = {r["hybrid_atom"] - 1: r["lambda0_atom"] - 1 for r in rows if r["lambda0_atom"]}
        parm.parm_data["CHARGE"][0] += 0.2
        with self.assertRaisesRegex(ValueError, "CHARGE"):
            validation.compare_topologies(parm, a.parm, active, tolerance=1e-4)

    def test_periodic_distances(self):
        rng = np.random.default_rng(25)
        for angle in (90, 109.471219):
            box = geometry.Box((40, 40, 40, angle, angle, angle))
            vectors = rng.uniform(-70, 70, (120, 3))
            distances = np.linalg.norm(box.delta(vectors), axis=1)
            for d, v in zip(distances, vectors, strict=True):
                self.assertAlmostEqual(d, box.cell.distance([0.0, 0.0, 0.0, *v], 0, 1))
