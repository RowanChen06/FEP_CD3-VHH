"""只用临时小结构及替身测试共享位点、独立位点、异常定位与人工确认保护。"""

import csv
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from test_his_protonation import atom

import his_protonation as his
from his_protonation import review
from his_protonation.grouping import COLUMNS, decision


def ring(chain, number, offset):
    return "".join(
        atom(name, offset + i, chain=chain, pos=number)
        for i, name in enumerate(("ND1", "CG", "CD2", "CE1", "NE2"))
    )


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class GroupedTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.out = self.root / "review"
        mock = self.root / "mock"
        shutil.copyfile(Path(__file__).with_name("mock_his.py"), mock)
        mock.chmod(0o700)
        self.tools = his.Tools(str(mock), str(mock))
        env = patch.dict(
            os.environ, HIS_TEST_DIR=str(self.root), HIS_TEST_SHIFT="", HIS_TEST_PH="7.35"
        )
        env.start()
        self.addCleanup(env.stop)
        # 三条链都含编号 7，第二个配对位点没有突变标签。
        self.policy = his.ReviewPolicy(("A", "B"), "antigen", "binder")
        self.antigen = ring("A", 7, 0) + ring("B", 7, 10)
        self.binder = ring("Q", 7, 20) + ring("Q", 11, 30)
        self.a = self.make_pair("a", self.antigen, self.binder)
        self.b = self.make_pair("b", self.antigen, self.binder)
        self.no_h = self.make_pair("c", self.antigen, atom("CA", 20, chain="Q", residue="SER"))

    def make_pair(self, sample, antigen, binder):
        inputs = []
        for role, text in (("bound", antigen + binder), ("free", binder)):
            path = self.root / f"{sample}_{role}.pdb"
            path.write_text(text)
            labels = {("Q", 7): "S7H"} if "HIS Q" in binder else {}
            inputs.append(his.PDBInput(sample, role, path, role, ("Q",), labels))
        return inputs

    def generate(self, inputs, **kwargs):
        path = his.suggest_grouped(
            inputs, self.out, self.policy, tools=self.tools, jobs=2, **kwargs
        )
        return read(path)

    def write(self, rows):
        (self.out / his.TABLE).write_bytes(review.serialize(rows, COLUMNS))

    def apply(self, inputs):
        table, _ = his.load_grouped(self.out, self.policy)
        return his.read_confirmed(inputs, self.out, table=table)

    def test_grouping_and_expansion(self):
        inputs = self.a + self.b + self.no_h
        rows = self.generate(inputs)
        self.assertEqual(len(rows), 2 + 2 * 2 * 2)
        self.assertEqual([r["n_structures"] for r in rows[:2]], ["3", "3"])
        self.assertEqual(len({r["decision_id"] for r in rows}), len(rows))
        details = read(self.out / his.DETAILS)
        self.assertEqual(len(details), 15)
        self.assertEqual(len({r["evidence_id"] for r in details if r["chain"]}), 5)
        self.assertEqual(len((self.root / "calls.log").read_text().splitlines()), 10)
        self.assertEqual(read(self.out / his.EXCEPTIONS), [])
        self.assertEqual(sum(r["scope"] == "NO_HIS" for r in details), 1)
        with self.assertRaisesRegex(ValueError, "10 项需复核"):
            self.apply(inputs)
        for row in rows:
            row["confirmed"] = "YES"
            if row["chain"] == "B" or (row["sample"], row["pdb_resseq"]) == ("b", "11"):
                row["manual_state"] = "HID"
        rows[0]["note"] = "保留, 人工依据"
        self.write(list(reversed(rows)))
        states = self.apply(inputs)
        for name in ("a", "b", "c"):
            self.assertEqual(states[name, "bound"]["A", 7], "HIE")
            self.assertEqual(states[name, "bound"]["B", 7], "HID")
        self.assertEqual(states["c", "free"], {})
        for role in ("bound", "free"):
            self.assertEqual(states["a", role]["Q", 11], "HIE")
            self.assertEqual(states["b", role]["Q", 11], "HID")
            self.assertEqual(states["b", role]["Q", 7], "HIE")
        # 只更新一个样本时不得缩小共享范围、重复调用程序或覆盖未选样本的人工内容。
        self.assertEqual(self.generate(self.a), rows)
        self.assertEqual(self.generate(list(reversed(inputs)), replace_all=True), rows)
        self.assertEqual(len((self.root / "calls.log").read_text().splitlines()), 10)
        self.assertEqual(read(self.out / his.DETAILS), details)
        rows[-1]["manual_state"] = "HIP"
        self.write(rows)
        with self.assertRaisesRegex(ValueError, "两支最终状态不一致"):
            self.apply(self.b)
        self.assertEqual(self.apply(self.a)["a", "bound"]["B", 7], "HID")

    def test_protect_scope_and_manual_edits(self):
        rows = self.generate(self.a)
        rows[0].update(confirmed="YES", manual_state="HID", note="手工")
        self.write(rows)
        old = {p: p.read_bytes() for p in self.out.glob("*.csv")}
        with self.assertRaisesRegex(ValueError, "成员或证据改变"):
            self.generate(self.b)
        self.assertTrue(all(p.read_bytes() == data for p, data in old.items()))
        self.a[0].path.write_text(self.a[0].path.read_text() + "END\n")
        with self.assertRaisesRegex(ValueError, "PDB"):
            self.apply(self.a)
        with self.assertRaisesRegex(ValueError, "成员或证据改变"):
            self.generate(self.a)
        self.assertTrue(all(p.read_bytes() == data for p, data in old.items()))

    def test_missing_duplicate_and_tampered_rows(self):
        rows = self.generate(self.b + self.a)
        for invalid in [
            rows[:-1],
            rows + [rows[0]],
            [dict(rows[0], suggested_state="HIP"), *rows[1:]],
        ]:
            self.write(invalid)
            with self.assertRaises(ValueError):
                self.apply(self.a)
        self.write(rows)
        for name in (his.DETAILS, his.EXCEPTIONS):
            path = self.out / name
            raw = path.read_bytes()
            path.write_bytes(raw + b"\n")
            with self.assertRaisesRegex(ValueError, "原始证据"):
                self.apply(self.a)
            path.write_bytes(raw)
        raw = next((self.out / "his_evidence/pdb").glob("*/reduce.pdb"))
        raw.write_bytes(raw.read_bytes() + b"\n")
        with self.assertRaisesRegex(ValueError, "逐结构证据"):
            self.apply(self.a)

    def test_incompatible_shared_chain_rejected(self):
        self.generate(self.a)
        extra = atom("CA", 90, chain="A", pos=12, residue="SER")
        broken = self.make_pair("other", self.antigen + extra, self.binder)
        with self.assertRaisesRegex(ValueError, "序列或编号"):
            self.generate(broken)
        with self.assertRaisesRegex(ValueError, "重叠"):
            his.suggest_grouped(
                self.a, self.root / "bad", his.ReviewPolicy(("Q",)), tools=self.tools
            )

    def test_no_histidines(self):
        antigen = atom("CA", 4, chain="A", residue="ALA") + atom("CA", 5, chain="B", residue="ALA")
        inputs = self.make_pair("none", antigen, atom("CA", 21, chain="Q", residue="ALA"))
        self.assertEqual(self.generate(inputs), [])
        self.assertEqual(self.apply(inputs), {("none", "bound"): {}, ("none", "free"): {}})
        self.assertFalse((self.root / "calls.log").exists())

    def test_legacy_upgrade_and_unconfirmed_edits(self):
        path = his.suggest(self.a, self.out, tools=self.tools)
        original = read(path)
        path.write_bytes(review.serialize([dict(original[0], note="人工"), *original[1:]]))
        with self.assertRaisesRegex(ValueError, "旧版逐行表已有人工填写"):
            self.generate(self.a)
        self.assertFalse((self.out / his.DETAILS).exists())
        path.write_bytes(review.serialize(original))
        self.assertEqual(len(self.generate(self.b)), 10)
        self.assertEqual(len((self.root / "calls.log").read_text().splitlines()), 8)

    def test_mixed_evidence_and_no_single_member_fallback(self):
        self.generate(self.a + self.b + self.no_h)
        rows = [r for r in read(self.out / his.DETAILS) if r["chain"] == "A"]
        for row in rows:
            row.update(reduce_category="C", flags="REDUCE_RING_MOVED", suggested_state="")
        rows[-1].update(flags="", suggested_state="HIE")
        result = decision(rows)
        self.assertEqual(result["outlier_samples"], "c")
        self.assertEqual(result["suggested_state"], "")
        self.assertEqual(rows[-1]["exception_kind"], "STRUCTURE_EXCEPTION")
        self.assertTrue(all("REDUCE_CLASH" in r["review_flags"] for r in rows))
        for row in rows:
            row.update(reduce_category="K", flags="", suggested_state="HIE")
        rows[-1]["pka"] = "7.60"
        result = decision(rows)
        self.assertIn("PH_CROSSING", result["flags"])
        self.assertIn("PKA_OUTLIER_GE_1", rows[-1]["review_flags"])
        self.assertEqual(result["suggested_state"], "")
        table, _ = his.load_grouped(self.out, self.policy)
        for r in table["c"].values():
            if r["chain"]:
                r["confirmed"] = "YES"
                if r["chain"] == "A":
                    r["group_suggestion"] = ""
        with self.assertRaisesRegex(ValueError, "需要手填"):
            his.read_confirmed(self.no_h, self.out, table=table)
