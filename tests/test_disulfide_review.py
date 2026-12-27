"""用临时小结构检查二硫键几何、跨设计分组、确认门槛和增量保护。"""

import csv
import tempfile
import unittest
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

import gemmi

import disulfide_review as ss
from disulfide_review.geometry import Structure, measure
from disulfide_review.grouping import COLUMNS

COMMON = (("A", 7), ("A", 9))
PRIVATE = (("Q", 7), ("Q", 9))
OTHER = (("Q", 21), ("Q", 30))
POLICY = ss.ReviewPolicy(("A",), "antigen", "binder")


def model(*pairs):
    """每一对的 SG 在 x 轴方向，两角均为 90°，给定正手性 χ3。"""
    atoms = {}
    pos = gemmi.Position
    for i, (pair, distance) in enumerate(pairs):
        y = i * 10
        atoms[pair[0]] = pos(0, y + 1, 0), pos(0, y, 0)
        atoms[pair[1]] = pos(distance, y, 1), pos(distance, y, 0)
    return Structure(sha256(repr(pairs).encode()).hexdigest(), dict.fromkeys(atoms, "CYS"), atoms)


def design(name, distance=2.0, isolated=2.1):
    bound = model((COMMON, distance), (PRIVATE, 2.0), (OTHER, 2.1))
    free = model((PRIVATE, isolated), (OTHER, 2.0))
    return [
        ss.BondInput(name, "complex", "bound", bound, (COMMON, PRIVATE, OTHER)),
        ss.BondInput(name, "alone", "free", free, (OTHER, PRIVATE[::-1])),
    ]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class ReviewTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.reference = model((COMMON, 2.03))
        self.inputs = design("design2", 1.73) + design("design10", 2.34)

    def evaluate(self, inputs=None, reference=None, verify_all=False):
        book = ss.Review(self.folder)
        batch = book.evaluate(
            inputs or self.inputs, reference or self.reference, POLICY, verify_all=verify_all
        )
        return book, batch

    def generate(self, inputs=None):
        book, batch = self.evaluate(inputs)
        return read(book.save(*batch))

    def write(self, rows):
        with (self.folder / ss.TABLE).open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=COLUMNS)
            writer.writeheader()
            writer.writerows(rows)

    def check(self, subset=None):
        book, (decisions, _, _) = self.evaluate()
        return book.require_approved(decisions, subset or {"design2", "design10"})

    def test_atom_order_and_signed_chi3(self):
        ref = measure(self.reference, COMMON)
        self.assertAlmostEqual(ref.distance, 2.03)
        self.assertEqual((ref.angle_1, ref.angle_2), (90.0, 90.0))
        self.assertAlmostEqual(ref.chi3, 90.0)
        self.assertEqual(ref, measure(self.reference, COMMON[::-1]))
        self.reference.cysteines[COMMON[1]][0].z = -1
        self.assertAlmostEqual(measure(self.reference, COMMON).chi3, -90.0)

    def test_group_by_pair_and_design(self):
        rows = self.generate(list(reversed(self.inputs)))
        self.assertEqual(
            [r["sample"] for r in rows], ["ALL", "design2", "design2", "design10", "design10"]
        )
        self.assertEqual(rows[0]["pair"], "A7-A9")
        self.assertEqual(rows[0]["n_exceptions"], "2")
        self.assertEqual(rows[0]["reference_sg_A"], "2.0300")
        self.assertEqual(rows[1]["bound_sg_A"], "2.0000")
        self.assertEqual(rows[1]["free_sg_A"], "2.1000")
        self.assertTrue(all(r["confirmed"] == "PENDING" for r in rows))
        self.assertEqual(len(read(self.folder / ss.DETAILS)), 10)
        self.assertEqual(
            [r["flags"] for r in read(self.folder / ss.EXCEPTIONS)], ["SHORT_SG", "LONG_SG"]
        )
        with self.assertRaisesRegex(ValueError, "5/5"):
            self.check()
        for r in rows:
            r.update(confirmed="YES", manual_decision="KEEP")
        rows[-1]["manual_decision"] = "HOLD"
        self.write(rows[::-1])
        with self.assertRaisesRegex(ValueError, "HOLD"):
            self.check()
        self.assertEqual(self.check({"design2"}), 3)
        rows[0]["manual_decision"] = "BREAK"
        self.write(rows)
        with self.assertRaisesRegex(ValueError, "仅允许"):
            self.check({"design2"})

    def test_distance_boundaries_and_non_overridable_hold(self):
        self.inputs = design("design2", 1.8, 2.3) + design("design10", 2.50, 1.49)
        rows = self.generate()
        self.assertEqual(len(read(self.folder / ss.EXCEPTIONS)), 2)
        self.assertEqual([r["pair"] for r in rows if r["suggested_decision"] == "HOLD"], ["Q7-Q9"])
        for r in rows:
            r.update(confirmed="YES", manual_decision="KEEP")
        self.write(rows)
        with self.assertRaisesRegex(ValueError, "HOLD"):
            self.check()
        self.assertEqual(self.check({"design2"}), 3)

    def test_validate_pair_coverage_and_reject_ambiguous_usage(self):
        bound, free = self.inputs[:2]
        for modified, reason in (
            ([bound], "游离态"),
            ([bound, free, free], "重复"),
            ([bound, replace(free, pairs=(PRIVATE, PRIVATE))], "重复使用"),
            ([bound, replace(free, pairs=(PRIVATE,))], "集合不一致"),
            ([bound, replace(free, pairs=tuple(zip(PRIVATE, OTHER)))], "配对不一致"),
        ):
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                self.evaluate(modified)
        with self.assertRaisesRegex(ValueError, "参考结构"):
            self.evaluate(reference=model(((("A", 7), ("A", 10)), 2.0)))

    def test_cache_and_manual_edits(self):
        rows = self.generate()
        before = {p: p.stat().st_mtime_ns for p in self.folder.glob("*.csv")}
        with patch("disulfide_review.grouping.measure", side_effect=AssertionError("recomputed")):
            self.assertEqual(self.generate(), rows)
            self.assertTrue(all(p.stat().st_mtime_ns == v for p, v in before.items()))
        with patch("disulfide_review.grouping.measure", wraps=measure) as measured:
            self.evaluate(verify_all=True)
            self.assertEqual(measured.call_count, 11)
        rows[0].update(confirmed="YES", note="已查, 保留")
        self.write(rows)
        self.assertEqual(self.generate(), rows)
        old = {p: p.read_bytes() for p in before}
        with self.assertRaisesRegex(ValueError, "成员或证据改变"):
            self.generate(self.inputs + design("new"))
        with self.assertRaisesRegex(ValueError, "成员或证据改变"):
            self.generate(design("design2", 1.79) + self.inputs[2:])
        self.assertEqual(old, {p: p.read_bytes() for p in before})
        book, batch = self.evaluate()
        rows[1]["note"] = "并发编辑"
        self.write(rows)
        with self.assertRaisesRegex(ValueError, "已被编辑"):
            book.save(*batch)
        self.assertEqual(read(self.folder / ss.TABLE), rows)

    def test_guard_read_only_columns_and_stale_sources(self):
        rows = self.generate()
        for wrong in (rows[:-1], rows + [rows[0]], [dict(rows[0], pair="A1-A2"), *rows[1:]]):
            self.write(wrong)
            with self.assertRaises(ValueError):
                self.check()
        self.write(rows)
        for name in (ss.DETAILS, ss.EXCEPTIONS):
            file = self.folder / name
            old = file.read_bytes()
            file.write_bytes(old.replace(b"1.7300", b"1.7900"))
            with self.assertRaises(ValueError):
                self.check()
            file.write_bytes(old)
        self.reference = model((COMMON, 2.02))
        with self.assertRaisesRegex(ValueError, "坐标或配对不符"):
            self.check()
