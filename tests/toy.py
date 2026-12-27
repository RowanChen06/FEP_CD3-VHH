"""生成用于格式检查的临时短肽和清单。测试坐标没有物理意义，不读项目坐标。"""

import csv
import shutil
from hashlib import sha256
from pathlib import Path

# Replace only antigen length/positions for an eight-residue parser fixture.
# Execute the same stage entry points in a standalone temporary Framework.
SETUP = """
import runpy, sys
from pathlib import Path
path = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(path.parent), str(path.parents[1])]
import residues
residues.CD3 = {"D": (22, 29), "E": (23, 30)}
residues.CD3_SS = (("D", 23, 24), ("E", 24, 25))
"""

LAUNCH = (
    SETUP
    + """
sys.argv = sys.argv[1:]
runpy.run_path(str(path), run_name="__main__")
"""
)

# 只验证第 4 步的读入和拓扑编号检查。这里不运行 LEaP 或其他 Amber 程序。
CHECK_TEMPLATES = (
    SETUP
    + """
from types import SimpleNamespace
from amber_io import masks, validate_amber_map
from fep_common import cases, his_review, read_csv, verify
from run_leap_build import read_prepared_pdb

for case in cases(SimpleNamespace(design=None, system="both"), 4):
    verify(case, 3, "leap_pdb")
    states = his_review().approved_states(case)
    rows = read_csv(case.directory(2) / "residue_map.csv")
    names = residues.validate_map(case, rows)
    data = (case.directory(3) / "leap.pdb").read_bytes()
    pdb, _ = read_prepared_pdb(data, names, states)
    for i, (row, residue) in enumerate(zip(rows, pdb.values()), 1):
        row.update(amber_resseq=i, amber_resname=residue.name)
    assert masks(case, rows)["SOLUTE"] == f":1-{len(rows)}"
    target = next(r for r in rows if r["resname"] == "HIS" and r["pdb_chain"] == "H")
    assert target["amber_resname"] == "HID"
    target["amber_resname"] = "HIE"
    try:
        validate_amber_map(case, rows)
    except ValueError as exc:
        assert "Wrong Amber residue" in str(exc)
    else:
        raise AssertionError("Unapproved HIE accepted")
"""
)

SEQUENCE = "ACCVLHAA"
SIDE = {
    "A": ("ALA", {}),
    "C": ("CYS", {"SG": (1.2, 3.8, 0.5)}),
    "V": ("VAL", {"CG1": (2.4, 3, 0.7), "CG2": (0.1, 3, -0.8)}),
    "L": ("LEU", {"CG": (1.2, 3.8, 0.4), "CD1": (2.4, 4.4, -0.4), "CD2": (0.1, 4.5, 1.2)}),
    "H": (
        "HIS",
        {
            "CG": (1.2, 3.8, 0.1),
            "ND1": (2.3, 4.6, 0.0),
            "CD2": (0.1, 4.6, 0.0),
            "CE1": (1.9, 5.7, 0.0),
            "NE2": (0.5, 5.7, 0.0),
        },
    ),
}


def structure(reference=False):
    import gemmi

    st = gemmi.Structure()
    st.name = "toy"
    model = gemmi.Model("1")
    for ch, z in (("D", 0.0), ("E", 7.0), ("H", 3.5)):
        if reference and ch == "H":
            continue
        chain = gemmi.Chain(ch)
        for i, aa in enumerate(SEQUENCE):
            res = gemmi.Residue()
            res.name, side = SIDE[aa]
            first = {"D": 22, "E": 23}[ch] if reference else 1
            res.seqid = gemmi.SeqId(first + i, " ")
            res.subchain = ch
            res.label_seq = i + 1
            res.het_flag = "A"
            coords = {
                "N": (0, 0, 0),
                "CA": (1.2, 0.84, 0),
                "C": (2.4, 0, 0),
                "O": (2.4, -1.2, 0),
                "CB": (1.2, 2.36, 0.1),
                **side,
            }
            for name, (x, y, dz) in coords.items():
                atom = gemmi.Atom()
                atom.name = name
                atom.element = gemmi.Element(name[0])
                if name == "SG":
                    x += 0.84 if i == 1 else -0.84
                atom.pos = gemmi.Position(x + i * 3.73, y, z + dz)
                if i == 0 and ch == "H" and name == "CB":
                    atom.b_iso = float("nan")
                    atom.occ = 0
                res.add_atom(atom)
            chain.add_residue(res)
        model.add_chain(chain)
    st.add_model(model)
    st.setup_entities()
    st.assign_serial_numbers()
    return st.make_mmcif_document().as_string().encode()


def csv_file(path, row):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)


def make_project(template, root):
    for path in [
        *template.glob("*.py"),
        *template.glob("[0-9]_*/*.py"),
        *template.glob("[0-9]_*/*.in"),
    ]:
        target = root / path.relative_to(template)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    shutil.copytree(template.parent / "his_protonation", root.parent / "his_protonation")
    shutil.copytree(template.parent / "disulfide_review", root.parent / "disulfide_review")
    shutil.copytree(template.parent / "leap_build", root.parent / "leap_build")
    shutil.copytree(template.parent / "md_workflow", root.parent / "md_workflow")
    shutil.copyfile(template.parent / "simulation_config.toml", root.parent / "simulation_config.toml")
    csv_file(
        root / "transformation_manifest.csv",
        dict(endpoint_a="toy", endpoint_b="toy", status="planned"),
    )
    raw = root / "0_initial_CIF"
    (raw / "CD3").mkdir()
    (raw / "CD3/CD3_ecto_D22-105_E23-126.cif").write_bytes(structure(reference=True))
    data = structure()
    (root / "toy_generated.cif").write_bytes(data)
    csv_file(
        raw / "structure_sources.csv",
        dict(
            design_id="toy",
            local_path="toy/parent/generated.cif",
            source_commit="0" * 40,
            source_path="toy_generated.cif",
            sha256=sha256(data).hexdigest(),
        ),
    )
    csv_file(
        root / "design_manifest.csv",
        dict(
            design_id="toy",
            parent_id="toy",
            generation="parent",
            keep="",
            canonical_id="toy",
            role="parent",
            mutations="",
            n_changes=0,
            h_length=len(SEQUENCE),
            h_sequence_sha256=sha256(SEQUENCE.encode()).hexdigest(),
            source_dir="0_initial_CIF/toy/parent",
            endpoint_subdir="toy/parent",
        ),
    )


def entry(root, number):
    return next(
        p
        for p in Path(root).glob(f"{number}_*/*.py")
        if p.stem not in {"fill_amber_resseq", "review_his", "review_disulfides"}
    )
