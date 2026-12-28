"""第 1 步筛选。乱序和多父代用合成清单，真实项目只读核对，不改动任何原件。"""

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

from toy import make_project

ROOT = Path(__file__).resolve().parents[1]
ADI, NB = ROOT / "ADI-98218_seed_10086", ROOT / "h-NbBCII10"
sys.path.insert(0, str(ADI))
from fep_common import read_csv, write_csv  # noqa: E402

stage1 = import_module("1_ecto_CIF.prepare_ecto")


def design(parent, suffix, sequence, keep="1"):
    return {
        "design_id": f"{parent}_{suffix}" if suffix else parent,
        "parent_id": parent,
        "generation": "offspring" if suffix else "parent",
        "keep": keep if suffix else "",
        "source_dir": f"0_initial_CIF/{parent}/" + (f"offspring/{suffix}" if suffix else "parent"),
        "h_sequence_sha256": sha256(sequence.encode()).hexdigest(),
    }


def invoke(root, *args, stage=1, expected=0):
    entry = "1_ecto_CIF/prepare_ecto.py" if stage == 1 else "2_pdb/cif_to_pdb.py"
    run = subprocess.run(
        [sys.executable, "-B", root / entry, *args], capture_output=True, text=True
    )
    if run.returncode != expected:
        raise AssertionError(f"{run.stdout}\n{run.stderr}")
    return run


class SelectionTests(unittest.TestCase):
    def test_per_parent_priority_and_numeric_replicates(self):
        rows = [
            design("a", "f015_rep10", "XX"),
            design("a", "f025_rep1", "XX"),
            design("b", "f015_rep2", "XX"),
            design("a", "f015_rep0", "XX", "0"),
            design("a", "f015_rep1", "AA"),
            design("a", "f015_rep2", "XX"),
            design("a", "f035_rep1", "YY", "0"),
            design("b", "f015_rep0", "AA"),
            design("b", "", "BB"),
            design("a", "", "AA"),
        ]
        chosen = stage1.sequence_plan({r["design_id"]: r for r in rows})
        reverse = stage1.sequence_plan({r["design_id"]: r for r in reversed(rows)})
        self.assertEqual(list(chosen.items()), list(reverse.items()))
        self.assertEqual(chosen["a_f015_rep2"]["role"], "representative")
        self.assertEqual(chosen["a_f015_rep0"]["role"], "not_kept")
        self.assertEqual(chosen["a_f035_rep1"]["canonical_id"], "")
        self.assertEqual(chosen["a_f015_rep1"]["role"], "same_as_parent")
        self.assertEqual(chosen["a_f015_rep1"]["canonical_id"], "a")
        for name in ("a_f015_rep10", "a_f025_rep1"):
            self.assertEqual(chosen[name]["role"], "duplicate")
            self.assertEqual(chosen[name]["canonical_id"], "a_f015_rep2")
            self.assertEqual(chosen[name]["endpoint_subdir"], "a/offspring/f015_rep2")
        for name in ("b_f015_rep0", "b_f015_rep2"):
            self.assertEqual(chosen[name]["role"], "representative")
        self.assertNotIn("role", rows[0])

    def test_bad_family_or_keep_is_rejected(self):
        child = design("p", "f015_rep1", "CC")
        parent = design("p", "", "AA")
        with self.assertRaisesRegex(ValueError, "缺少父代"):
            stage1.sequence_plan({child["design_id"]: child})
        with self.assertRaisesRegex(ValueError, "keep=0/1"):
            stage1.sequence_plan({"p": parent, child["design_id"]: dict(child, keep="")})
        with self.assertRaisesRegex(ValueError, "生成编号重复"):
            duplicate = design("p", "f015_rep01", "BB")
            stage1.sequence_plan(
                {"p": parent, child["design_id"]: child, duplicate["design_id"]: duplicate}
            )

    def test_archived_selection_counts_and_plans(self):
        for root, roles in ((ADI, [14, 9, 0, 13]), (NB, [3, 22, 2, 9])):
            with self.subTest(project=root.name):
                inputs = read_csv(root / "design_manifest.csv")
                report = read_csv(root / "1_ecto_CIF/sequence_selection.csv")
                self.assertEqual(len(report), len(inputs))
                self.assertCountEqual([r["design_id"] for r in report], [r["design_id"] for r in inputs])
                counts = Counter(r["role"] for r in report)
                self.assertEqual(
                    [
                        counts[k]
                        for k in ("not_kept", "same_as_parent", "duplicate", "representative")
                    ],
                    roles,
                )
                chosen = {r["design_id"] for r in report if r["selected"] == "1"}
                indexed = {item["design_id"]: item for item in inputs}
                for decision in report:
                    item = indexed[decision["design_id"]]
                    for field in ("parent_id", "keep", "h_sequence_sha256", *stage1.DERIVED):
                        self.assertEqual(item[field], decision[field])
                    self.assertEqual(
                        decision["selected"] == "1", item["role"] in {"parent", "representative"}
                    )
                    self.assertTrue(decision["reason"])
                for stage in (1, 2):
                    out = invoke(root, "--all", "--dry-run", stage=stage).stdout.splitlines()
                    planned = [
                        (line.split()[1], line.split()[2])
                        for line in out
                        if line.startswith(f"[{stage}] ")
                    ]
                    self.assertCountEqual(
                        planned, [(name, leg) for name in chosen for leg in ("VHH", "CD3-VHH")]
                    )

    def test_report_only_and_preflight_block_stale_entries(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "project"
            make_project(ADI, root)
            dest = root / "0_initial_CIF/toy/parent"
            dest.mkdir(parents=True)
            raw = (root / "toy_generated.cif").read_bytes()
            (dest / "generated.cif").write_bytes(raw)
            report = root / "1_ecto_CIF/sequence_selection.csv"
            invoke(root, "--design", "toy", "--select-only", expected=2)
            invoke(root, "--all", "--dry-run")
            self.assertFalse(report.exists())
            invoke(root, "--all", "--select-only")
            initial = report.stat().st_mtime_ns
            invoke(root, "--all", "--select-only")
            self.assertEqual(report.stat().st_mtime_ns, initial)
            self.assertEqual(read_csv(report)[0]["role"], "parent")
            self.assertFalse(list(root.rglob("structure.cif")))
            self.assertFalse(list(root.rglob("*.pdb")))
            manifest = root / "design_manifest.csv"
            rows = read_csv(manifest)
            rows[0]["canonical_id"] = "stale"
            write_csv(manifest, rows)
            for stage in (1, 2):
                out = invoke(root, "--all", "--dry-run", stage=stage, expected=2)
                self.assertIn("toy canonical_id", out.stderr)
            raw_catalog = [{k: v for k, v in rows[0].items() if k not in stage1.DERIVED}]
            write_csv(manifest, raw_catalog)
            out = invoke(root, "--all", "--select-only")
            self.assertIn("toy canonical_id", out.stderr)
            self.assertEqual(read_csv(report)[0]["canonical_id"], "toy")
            self.assertEqual(read_csv(manifest), raw_catalog)
            self.assertFalse(list(root.rglob("structure.cif")))
            rows[0].update(canonical_id="toy", h_sequence_sha256="0" * 64)
            write_csv(manifest, rows)
            out = invoke(root, "--all", "--select-only", expected=1)
            self.assertIn("H sequence mismatch", out.stderr)
            self.assertEqual(report.stat().st_mtime_ns, initial)
            other = root / "0_initial_CIF/toy/offspring/f015_rep0"
            other.mkdir(parents=True)
            (other / "generated.cif").write_bytes(raw)
            out = invoke(root, "--all", "--select-only", expected=1)
            self.assertIn("未登记", out.stderr)
            self.assertEqual(report.stat().st_mtime_ns, initial)

    def test_previous_report_never_decides_or_replaces_input_integrity(self):
        designs = {r["design_id"]: r for r in read_csv(ADI / "design_manifest.csv")}
        plan = stage1.sequence_plan(designs)
        sources = {
            r["design_id"]: r
            for r in read_csv(ADI / "0_initial_CIF/structure_sources.csv")
            if r["local_path"].endswith("/generated.cif")
        }
        with patch.object(stage1, "verify_sequence", wraps=stage1.verify_sequence) as check:
            previous = stage1.selection_report(plan, sources, fresh=False)
            self.assertEqual(check.call_count, 0)
            current = stage1.selection_report(plan, sources, fresh=True)
            self.assertEqual(check.call_count, len(plan))
            self.assertEqual(previous, current)

    @unittest.skipUnless(os.environ.get("RFD4_CHECKOUT"), "optional upstream retention audit")
    def test_archived_keep_matches_upstream_reports(self):
        for root in (ADI, NB):
            paths = read_csv(root / "0_initial_CIF/structure_sources.csv")
            origins = {
                Path(os.environ["RFD4_CHECKOUT"], *Path(r["source_path"]).parts[:4], "reports")
                for r in paths
                if "/offspring/" in r["local_path"]
            }
            source, kept = [], set()
            for origin in origins:
                source.extend(read_csv(origin / "offspring_vs_parent.csv"))
                with (origin / "refined_keepers.tsv").open(
                    encoding="utf-8-sig", newline=""
                ) as stream:
                    kept.update(
                        r["child_example_id"] for r in csv.DictReader(stream, delimiter="\t")
                    )
            children = [
                r for r in read_csv(root / "design_manifest.csv") if r["generation"] == "offspring"
            ]
            self.assertEqual(
                {r["source_id"]: r["keep"] for r in children},
                {r["child_example_id"]: r["keep"] for r in source},
            )
            self.assertEqual({r["source_id"] for r in children if r["keep"] == "1"}, kept)
