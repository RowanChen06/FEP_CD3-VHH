"""只用人工构造的短记录和外部命令替身检验通用子程序，不加载真实体系或运行模拟。"""

import csv
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from his_protonation import FIELDS, PDBInput, Tools, read_confirmed, suggest
from his_protonation.chemistry import analyze, parse_pdb, parse_propka
from his_protonation.review import serialize


def atom(name, x, y=0, z=0, chain="Q", pos=105, residue="HIS"):
    return (
        f"ATOM      1 {(' ' + name):<4} {residue:3s} {chain}{pos:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 10.00          {name[0]:>2}  \n"
    )


RING = atom("ND1", 0) + atom("NE2", 4) + atom("CG", 1) + atom("CD2", 2) + atom("CE1", 3)
OTHER = atom("O", -2.9, chain="D", residue="SER", pos=5)
SUMMARY = "SUMMARY OF THIS PREDICTION\n   HIS 105 Q   "
DELTA = atom("HD1", -1)
EPSILON = atom("HE2", 5)


class ChemistryTests(unittest.TestCase):
    def evaluate(self, pka, hydrogen, reduced=RING):
        return analyze(
            parse_pdb(RING + OTHER), SUMMARY + pka + "   6.5\n", reduced + OTHER + hydrogen, 7.35
        )[0]

    def test_charge_and_geometry(self):
        row = self.evaluate("6.35", DELTA)
        self.assertEqual(row["suggested_state"], "HID")
        self.assertEqual(row["hip_fraction"], "0.09091")
        self.assertIn("donor? 180deg", row["ND1_contacts"])
        self.assertEqual(self.evaluate("5.0", EPSILON)["suggested_state"], "HIE")
        row = self.evaluate("8.35", DELTA + EPSILON)
        self.assertEqual(row["suggested_state"], "HIP")
        self.assertIn("CHECK_NET_CHARGE", row["flags"])
        row = self.evaluate("8.40", DELTA)
        self.assertIn("CHARGE_DISAGREEMENT", row["flags"])
        self.assertIn("NEAR_PH", self.evaluate("7.1", EPSILON)["flags"])
        self.assertEqual(self.evaluate("7.35", EPSILON)["suggested_state"], "")
        self.assertEqual(self.evaluate("7.60", DELTA)["suggested_state"], "HIP")
        self.assertTrue(
            parse_propka("HIS 105 Q 5.10* 20%\n" + SUMMARY + "5.10", {("Q", 105)})[("Q", 105)][1]
        )

    def test_no_fallback_on_incomplete_or_ambiguous_evidence(self):
        for row in (
            self.evaluate("6.1", ""),
            self.evaluate("6.1*", EPSILON),
            self.evaluate("6.1", DELTA + EPSILON),
            self.evaluate("6.1", EPSILON, RING.replace(atom("ND1", 0), atom("ND1", -1))),
        ):
            self.assertEqual(row["suggested_state"], "")
            self.assertTrue(row["flags"])
        for raw in (
            SUMMARY + "nan",
            SUMMARY + "6.10\n HIS 105 Q 6.20",
            SUMMARY.replace("Q", "P") + "6.1",
            SUMMARY + "6.1\n" + SUMMARY + "6.1",
            "HIS 105 Q 6.1",
        ):
            with self.assertRaises(ValueError):
                parse_propka(raw, {("Q", 105)})
        for pdb in (
            RING + DELTA,
            RING + RING,
            RING.replace("NE2", " CB"),
            RING[:26] + "A" + RING[27:],
            RING.replace("HIS", "HIE"),
            "MODEL\nMODEL\n" + RING,
        ):
            with self.assertRaises(ValueError):
                parse_pdb(pdb)


class ReviewTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.output = self.root / "third"
        mock = self.root / "fake program"
        shutil.copyfile(Path(__file__).with_name("mock_his.py"), mock)
        mock.chmod(0o700)
        self.tools = Tools(str(mock), str(mock))
        env = patch.dict(
            os.environ, HIS_TEST_DIR=str(self.root), HIS_TEST_SHIFT="1", HIS_TEST_PH="7.35"
        )
        env.start()
        self.addCleanup(env.stop)
        self.inputs = []
        for role, name, text in (("bound", "complex", RING + OTHER), ("free", "alone", RING)):
            path = self.root / f"{name}.pdb"
            path.write_text(text)
            self.inputs.append(PDBInput("design_X", name, path, role, ("Q",), {("Q", 105): "S105H"}))

    def generate(self, inputs=None):
        path = suggest(inputs or self.inputs, self.output, tools=self.tools, jobs=2)
        self.path = path
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    def apply(self):
        return read_confirmed(self.inputs, self.output)

    def approve(self):
        rows = self.generate()
        for row in rows:
            row.update(confirmed="YES", manual_state="HID", note="人工, 测试")
        self.path.write_bytes(serialize(rows))
        return rows

    def test_pair_suggestions_override_and_reuse(self):
        rows = self.generate(list(reversed(self.inputs)))
        self.assertEqual([r["suggested_state"] for r in rows], ["HIP", "HIE"])
        self.assertEqual([r["partner_pka"] for r in rows], ["6.10", "8.90"])
        self.assertEqual([r["site_label"] for r in rows], ["S105H"] * 2)
        for row in rows:
            self.assertIn("PH_CROSSING", row["flags"])
            self.assertIn("PAIR_DISAGREEMENT", row["flags"])
            self.assertEqual(row["delta_pka_bound_free"], "2.80")
            self.assertEqual(row["confirmed"], "PENDING")
        with self.assertRaisesRegex(ValueError, "尚未确认"):
            self.apply()
        rows = self.approve()
        rows[0]["pka"] = "8.9"  # 电子表格可能删去小数末尾的零
        self.path.write_bytes(serialize(rows))
        self.assertEqual(self.apply()["design_X", "alone"], {("Q", 105): "HID"})
        self.assertEqual(self.generate()[1]["note"], "人工, 测试")
        self.assertEqual(len((self.root / "calls.log").read_text().splitlines()), 4)
        self.assertFalse(any(self.root.rglob("leap.pdb")))

    def test_tamper_stale_duplicate_and_invalid_manual(self):
        rows = self.approve()
        for malformed in (
            rows[:1],
            rows + [rows[0]],
            [dict(rows[0], chain="X"), rows[1]],
            [dict(rows[0], pka="5.0"), rows[1]],
            [dict(rows[0], suggested_state="HID"), rows[1]],
            [dict(rows[0], manual_state="HIS"), rows[1]],
            [dict(rows[0], confirmed=""), rows[1]],
            [dict(rows[0], manual_state=""), rows[1]],
        ):
            self.path.write_bytes(serialize(malformed))
            with self.assertRaises(ValueError):
                self.apply()
        self.path.write_bytes(serialize(rows))
        with self.assertRaisesRegex(ValueError, "pH"):
            read_confirmed(self.inputs, self.output, ph=7.4)
        self.inputs[0].path.write_text(RING + OTHER + "END\n")
        with self.assertRaisesRegex(ValueError, "PDB"):
            self.apply()
        with self.assertRaisesRegex(ValueError, "归档"):
            self.generate()
        self.assertEqual(self.path.read_bytes(), serialize(rows))

    def test_no_his_standalone_and_subset_merge(self):
        sample = self.root / "empty.pdb"
        sample.write_text(OTHER)
        only = [PDBInput("test", "single", sample)]
        path = suggest(only, self.output, tools=Tools("not-a-real-tool", "absent"))
        self.assertFalse((self.root / "calls.log").exists())
        self.assertIn("NO_HIS", path.read_text())
        self.assertEqual(read_confirmed(only, self.output), {("test", "single"): {}})
        self.assertEqual(len(self.generate()), 3)
        self.assertEqual(read_confirmed(only, self.output), {("test", "single"): {}})

    def test_broken_tool_and_missing_partner(self):
        with self.assertRaisesRegex(ValueError, "bound/free"):
            self.generate(self.inputs[:1])
        with self.assertRaisesRegex(ValueError, "propka"):
            suggest(self.inputs, self.output, tools=Tools("not-a-real-tool", "absent"))
        self.assertFalse((self.output / "his_review.csv").exists())
        self.inputs[1].path.write_text(OTHER)
        with self.assertRaisesRegex(ValueError, "不对应"):
            self.generate()
        self.assertFalse((self.output / "his_review.csv").exists())

    def test_generated_table_header_and_editable_columns(self):
        rows = self.generate()
        self.assertEqual(tuple(rows[0]), FIELDS)
        self.assertEqual(tuple(rows[0])[6:9], ("manual_state", "confirmed", "note"))
        self.assertTrue(all(not row["manual_state"] and not row["note"] for row in rows))
