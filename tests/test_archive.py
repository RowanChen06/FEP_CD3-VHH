"""只读核对仓库中的 CIF 实体、序列、坐标和来源，不运行项目计算。"""

import csv
import json
import unittest
from hashlib import sha256
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[1]
PROJECTS = (ROOT / "ADI-98218_seed_10086", ROOT / "h-NbBCII10")


def records(path):
    with path.open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def atoms(chain):
    return [
        (res.name, atom.name, tuple(atom.pos.tolist()), atom.occ)
        for res in chain
        if res.name != "NME"
        for atom in res
    ]


class ArchiveTests(unittest.TestCase):
    def test_all_indexed_bytes(self):
        for fw in PROJECTS:
            base = fw / "0_initial_CIF"
            entries = records(base / "structure_sources.csv")
            self.assertEqual(len(entries), 3 * len(records(fw / "design_manifest.csv")))
            self.assertEqual(len(entries), len({r["local_path"] for r in entries}))
            for item in entries:
                path = base / item["local_path"]
                self.assertFalse(path.is_symlink())
                self.assertEqual(sha256(path.read_bytes()).hexdigest(), item["sha256"], str(path))

    def test_pair_coordinates(self):
        for fw in PROJECTS:
            for row in records(fw / "design_manifest.csv"):
                if row["role"] not in {"parent", "representative"}:
                    continue
                source = fw / row["source_dir"] / "generated.cif"
                original = gemmi.read_structure(str(source))
                for system, names in (("CD3-VHH", "DEH"), ("VHH", "H")):
                    folder = fw / "1_ecto_CIF" / system / row["endpoint_subdir"]
                    actual = folder / "structure.cif"
                    self.assertFalse(actual.is_symlink())
                    model = gemmi.read_structure(str(actual))
                    self.assertEqual([c.name for c in model[0]], list(names))
                    self.assertEqual(len(model.entities), len(names))
                    meta = json.loads((folder / "source.json").read_text())
                    self.assertEqual(meta["generated_sha256"], sha256(source.read_bytes()).hexdigest())
                    for chain in names:
                        observed = model[0][chain]
                        self.assertTrue(atoms(observed) == atoms(original[0][chain]), str(actual))
                        self.assertEqual(
                            model.get_entity(chain).full_sequence, [r.name for r in observed]
                        )
                        if chain == "H":
                            self.assertEqual(len(observed), int(row["h_length"]))
                        else:
                            self.assertEqual(observed[-1].name, "NME")
                            self.assertEqual(observed[-1].seqid.num, 106 if chain == "D" else 127)
                            d = observed[-2]["C"][0].pos.dist(observed[-1]["N"][0].pos)
                            self.assertAlmostEqual(d, 1.33, places=4)
