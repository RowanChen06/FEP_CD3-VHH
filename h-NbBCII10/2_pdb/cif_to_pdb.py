#!/usr/bin/env python3
"""第 2 步，把第 1 步 CIF 转为带有 TER 和 SSBOND 的 PDB。
保存 RFD4、CIF 和 PDB 残基编号以及二硫键配对。Amber 编号由第 4 步回填。"""

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import main, publish, require, verify, write_csv
from residues import CD3, disulfides, sites, validate_map


def ssbond_line(serial, left, right, length):
    a, i = left
    b, j = right
    head = f"SSBOND {serial:3d} CYS {a} {i:4d}    CYS {b} {j:4d} "
    return f"{head:<59}{'1555':>6} {'1555':>6} {length:5.2f}"


def atom_line(serial, site, residue, atom):
    chain, number = site
    kind = "HETATM" if residue == "NME" else "ATOM"
    values = atom.pos.tolist()
    xyz = "".join(f"{x:8.3f}" for x in values)
    metadata = f"{atom.occ:6.2f}{atom.b_iso:6.2f}"
    require(
        len(xyz) == 24
        and len(metadata) == 12
        and len(atom.name) <= 3
        and all(map(math.isfinite, [*values, atom.occ, atom.b_iso])),
        f"PDB field overflow at {site}",
    )
    return (
        f"{kind:6s}{serial:5d}  {atom.name:<3} {residue:3s} {chain}{number:4d}    "
        f"{xyz}{metadata}          {atom.element.name:>2}  "
    )


def convert(case, structure):
    require(len(structure) == 1, "Expected a single model")
    ordered = [((c.name, r.seqid.num), r) for c in structure[0] for r in c]
    require([site for site, _ in ordered] == list(sites(case)), "Unexpected CIF layout")
    residues = dict(ordered)
    pairs = disulfides({site: r.name for site, r in ordered})
    lines, rows, annotations = [], [], {}
    for i, (left, right) in enumerate(pairs, 1):
        d = residues[left]["SG"][0].pos.dist(residues[right]["SG"][0].pos)
        require(1.5 <= d <= 2.5, f"Review SG-SG at {left}, {right}")
        lines.append(ssbond_line(i, left, right, d))
        annotations[left] = f"{right[0]}{right[1]}", f"{d:.3f}"
        annotations[right] = f"{left[0]}{left[1]}", f"{d:.3f}"
    serial = 1
    for site, res in ordered:
        chain, number = site
        raw = number - CD3[chain][0] + 1 if chain in CD3 else number
        partner, d = annotations.get(site, ("", ""))
        rows.append(
            dict(
                component="VHH" if chain == "H" else "CD3",
                rfd4_resseq="" if res.name == "NME" else raw,
                cif_chain=chain,
                cif_resseq=number,
                cif_icode="",
                resname=res.name,
                pdb_chain=chain,
                pdb_resseq=number,
                pdb_icode="",
                amber_resseq="",
                disulfide_partner_pdb=partner,
                sg_distance_angstrom=d,
            )
        )
        for atom in res:
            lines.append(atom_line(serial, site, res.name, atom))
            serial += 1
        if res.name == "NME" or (chain == "H" and number == case.length):
            lines.append(f"TER   {serial:5d}      {res.name:3s} {chain}{number:4d} ")
            serial += 1
    validate_map(case, rows)
    return "\n".join([*lines, "END", ""]), rows


def prepare(case, args):
    if args.dry_run:
        print(f"  structure.cif -> system.pdb + residue_map.csv ({len(list(sites(case)))} residues)")
        return
    import gemmi

    source = case.directory(1) / "structure.cif"
    with publish(
        case, 2, "pdb", [verify(case, 1, "ecto"), source], ["system.pdb", "residue_map.csv"]
    ) as work:
        if work is None:
            return
        text, rows = convert(case, gemmi.read_structure(str(source)))
        (work / "system.pdb").write_text(text, encoding="ascii")
        write_csv(work / "residue_map.csv", rows)


if __name__ == "__main__":
    sys.exit(main(2, prepare, __doc__))
