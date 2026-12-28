"""只读核对仓库中的 CIF 实体、序列、坐标和来源，不运行项目计算。"""

import csv
import json
import sys
import unittest
from hashlib import sha256
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from environment.prepare_environment import framework_dirs

PROJECTS = [
    fw for fw in framework_dirs(ROOT) if (fw / "0_initial_CIF/structure_sources.csv").is_file()
]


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
        self.assertTrue(PROJECTS)
        for fw in PROJECTS:
            base = fw / "0_initial_CIF"
            entries = records(base / "structure_sources.csv")
            ids = {r["design_id"] for r in records(fw / "design_manifest.csv")}
            # 每个设计必须有唯一的 RFD4 原件。AF3 对照只核验已登记的文件。
            self.assertCountEqual(
                (r["design_id"] for r in entries if Path(r["local_path"]).name == "generated.cif"),
                ids,
            )
            self.assertEqual(len(entries), len({r["local_path"] for r in entries}))
            for item in entries:
                self.assertIn(item["design_id"], ids)
                path = base / item["local_path"]
                self.assertFalse(path.is_symlink())
                self.assertEqual(sha256(path.read_bytes()).hexdigest(), item["sha256"], str(path))

    def test_pair_coordinates(self):
        for fw in PROJECTS:
            handoff = fw / "4_build/stage4_handoff.csv"
            built = (
                {(r["design_id"], r["system"]) for r in records(handoff)}
                if handoff.is_file()
                else set()
            )
            for row in records(fw / "design_manifest.csv"):
                if row["role"] not in {"parent", "representative"}:
                    continue
                source = fw / row["source_dir"] / "generated.cif"
                original = None
                for system, names in (("CD3-VHH", "DEH"), ("VHH", "H")):
                    folder = fw / "1_ecto_CIF" / system / row["endpoint_subdir"]
                    actual = folder / "structure.cif"
                    if not folder.exists() and (row["design_id"], system) not in built:
                        continue  # 新批次可先归档原件，已交接的端点仍须保留输入。
                    if original is None:
                        original = gemmi.read_structure(str(source))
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
