"""读取并核验 RFD4 原件，检查 SHA-256、序列、原子、编号和初始几何。
只用 CD3 参考文件检查序列，不替换预测坐标。保留零占有率原子的记录。"""

import math
from functools import lru_cache
from hashlib import sha256

import gemmi
from fep_common import REFERENCE, require, stamp
from residues import AA, CD3, check_sequence, disulfides

SIDECHAIN = {
    "GLY": "",
    "ALA": "CB",
    "VAL": "CB CG1 CG2",
    "LEU": "CB CG CD1 CD2",
    "ILE": "CB CG1 CG2 CD1",
    "PRO": "CB CG CD",
    "CYS": "CB SG",
    "MET": "CB CG SD CE",
    "SER": "CB OG",
    "THR": "CB OG1 CG2",
    "ASP": "CB CG OD1 OD2",
    "ASN": "CB CG OD1 ND2",
    "GLU": "CB CG CD OE1 OE2",
    "GLN": "CB CG CD OE1 NE2",
    "LYS": "CB CG CD CE NZ",
    "ARG": "CB CG CD NE CZ NH1 NH2",
    "HIS": "CB CG ND1 CD2 CE1 NE2",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
}


def validate_atoms(residue, site):
    actual = [a.name for a in residue]
    expected = {"N", "CA", "C", "O", *SIDECHAIN[residue.name].split()}
    require(
        set(actual) == expected and len(actual) == len(expected),
        f"{site} {residue.name}: duplicate or unexpected heavy atoms {set(actual) ^ expected}",
    )
    for atom in residue:
        require(
            not atom.has_altloc()
            and atom.element.name == atom.name[0]
            and all(math.isfinite(v) for v in atom.pos.tolist()),
            f"{site} {atom.name}: invalid coordinate, element or alternate conformation",
        )
        require(math.isfinite(atom.occ) and 0 <= atom.occ <= 1, f"{site}: invalid occupancy")


@lru_cache(maxsize=1)
def reference_sequences(reference_stamp):
    """CD3 只用于校验序列，按文件状态缓存，不替换 RFD4 的坐标。"""
    ref = gemmi.read_structure(str(REFERENCE))
    require(len(ref) == 1 and sorted(c.name for c in ref[0]) == ["D", "E"], "Invalid CD3 reference")
    sequences = {}
    for ch, (first, last) in CD3.items():
        chain = ref[0][ch]
        require(
            [r.seqid.num for r in chain] == list(range(first, last + 1)),
            f"Unexpected reference numbering for CD3 {ch}",
        )
        sequences[ch] = tuple(r.name for r in chain)
    return sequences


def read_generated(case, data):
    require(sha256(data).hexdigest() == case.source["sha256"], f"Wrong SHA-256 for {case.name}")
    block = gemmi.cif.read_string(data).sole_block()
    structure = gemmi.make_structure_from_block(block)
    require(
        len(structure) == 1 and sorted(c.name for c in structure[0]) == ["D", "E", "H"],
        "Expected one RFD4 model containing chains D, E and H",
    )
    model = structure[0]
    seq = "".join(AA[r.name] for r in model["H"])
    check_sequence(case, seq)
    for ch, reference in reference_sequences(stamp(REFERENCE)).items():
        require(tuple(r.name for r in model[ch]) == reference, f"CD3 {ch} sequence mismatch")
    names, residues = {}, {}
    warnings = []
    missing_b = 0
    zero_occ = []
    for ch in ("D", "E", "H"):
        offset = CD3[ch][0] - 1 if ch in CD3 else 0
        previous = None
        for i, res in enumerate(model[ch], 1):
            site = (ch, i + offset)
            require(
                res.name in AA and res.seqid.num == i and not res.seqid.icode.strip(),
                f"Invalid RFD4 numbering / residue at {ch}{i}",
            )
            validate_atoms(res, site)
            for atom in res:
                if not math.isfinite(atom.b_iso):
                    missing_b += 1
                if atom.occ == 0:
                    zero_occ.append(f"{ch}{site[1]}.{atom.name}")
            if previous is not None:
                d = previous["C"][0].pos.dist(res["N"][0].pos)
                require(1.0 <= d <= 1.8, f"Review peptide link before {site}: {d:.3f} A")
                if not 1.15 <= d <= 1.60:
                    warnings.append(f"C-N before {ch}{site[1]} = {d:.3f} A")
            names[site], residues[site] = res.name, res
            previous = res
    for a, b in disulfides(names):
        d = residues[a]["SG"][0].pos.dist(residues[b]["SG"][0].pos)
        require(1.5 <= d <= 2.5, f"Review SG-SG pair {a} {b}: {d:.3f} A")
        if not 1.8 <= d <= 2.3:
            warnings.append(f"SG-SG {a[0]}{a[1]}-{b[0]}{b[1]} = {d:.3f} A")
    return structure, dict(nonfinite_b_iso=missing_b, zero_occupancy=zero_occ, warnings=warnings)
