#!/usr/bin/env python3
"""第 3 步，为 ff14SB 准备 LEaP 输入 PDB。
用 --suggest 独立评估每份 PDB，按 CD3 位点和 VHH 体系确认。--check-review 只读验表。
只有 --run 在确认完成后才写出逐位模板。
保留现有二硫键配对并转换为 CYX，NME 甲基碳改名为 C。
根据几何校正 VAL 和 LEU 的甲基标签，并列出改动供复核。"""

import json
import sys
from collections import defaultdict
from math import isfinite
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import digest, his_review, main, publish, read_csv, require, verify, write_csv
from residues import disulfides, validate_map

review = his_review()

ATOM_RECORDS = {"ATOM", "HETATM"}
METHYL_GEOMETRY = {"VAL": ("CB", "CA", "CG1", "CG2"), "LEU": ("CG", "CB", "CD1", "CD2")}


def site_text(site):
    chain, number, insertion = site
    return f"{chain}:{number}{insertion.strip()}"


def atom_site(line):
    return line[21], int(line[22:26]), line[26]


def ssbond_entry(line):
    left = (line[15], int(line[17:21]), line[21])
    right = (line[29], int(line[31:35]), line[35])
    return int(line[7:10]), tuple(sorted((left, right)))


def methyl_name_map(first, second):
    pairs = [(first, second)]
    for digit in "123":
        pairs.append((f"H{first[1:]}{digit}", f"H{second[1:]}{digit}"))
        pairs.append((f"{digit}H{first[1:]}", f"{digit}H{second[1:]}"))
    return {key: value for a, b in pairs for key, value in ((a, b), (b, a))}


def methyl_label_changes(lines):
    sites = defaultdict(lambda: defaultdict(list))
    for line in lines:
        residue = line[17:20]
        if line[:6].strip() in ATOM_RECORDS and residue in METHYL_GEOMETRY:
            atoms = sites[(atom_site(line), residue)]
            name = line[12:16].strip()
            if name in METHYL_GEOMETRY[residue]:
                atoms[name].append(line)

    changes = set()
    ambiguous = []
    for (site, residue), atoms in sites.items():
        names = METHYL_GEOMETRY[residue]
        if any(len(atoms[name]) != 1 for name in names):
            ambiguous.append((site, residue))
            continue
        records = [atoms[name][0] for name in names]
        alternate_labels = {line[16] for line in records if line[16].strip()}
        if len(alternate_labels) > 1:
            ambiguous.append((site, residue))
            continue
        try:
            center, *neighbours = [
                tuple(float(line[i : i + 8]) for i in (30, 38, 46)) for line in records
            ]
        except ValueError:
            ambiguous.append((site, residue))
            continue
        a, b, c = [tuple(x - y for x, y in zip(point, center)) for point in neighbours]
        signed_volume = (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )
        # Coot's expected sign is negative for both atom orders above.
        if not isfinite(signed_volume) or abs(signed_volume) < 0.001:
            ambiguous.append((site, residue))
        elif signed_volume > 0:
            changes.add((site, residue))
    return changes, ambiguous


def prepare_pdb(case, lines, rows, decisions):
    names = validate_map(case, rows)
    require(
        set(decisions) == {site for site, name in names.items() if name == "HIS"},
        "确认表中的 HIS 和 PDB 映射不符",
    )
    expected = {tuple((*site, " ") for site in pair) for pair in disulfides(names)}
    observed = [ssbond_entry(line)[1] for line in lines if line.startswith("SSBOND")]
    require(set(observed) == expected and len(observed) == len(expected), "Incorrect SSBOND records")
    swaps, ambiguous = methyl_label_changes(lines)
    require(not ambiguous, f"Ambiguous methyl geometry, review {ambiguous}")
    methyl_names = {aa: methyl_name_map(*atoms[2:]) for aa, atoms in METHYL_GEOMETRY.items()}
    result, atoms = [], defaultdict(set)
    for line in lines:
        record = line[:6].strip()
        if record in ATOM_RECORDS or record == "TER":
            site = atom_site(line)
            residue = line[17:20]
            require(names[site[:2]] == residue and site[2] == " ", f"PDB/map mismatch {site}")
            name = review.template(residue, site[:2], decisions)
            line = line[:17] + name + line[20:]
            if record in ATOM_RECORDS:
                atom = line[12:16].strip()
                if residue == "NME" and atom == "CH3":
                    atom = "C"
                elif (site, residue) in swaps:
                    atom = methyl_names[residue].get(atom, atom)
                require(atom not in atoms[site[:2]], f"Duplicate atom {site} {atom}")
                atoms[site[:2]].add(atom)
                line = line[:12] + f" {atom:<3}" + line[16:]
        result.append(line)
    require(list(atoms) == list(names), "Wrong residue order")
    changes = []
    for (ch, i), aa in names.items():
        if aa == "CYS":
            require("SG" in atoms[ch, i] and "HG" not in atoms[ch, i], f"Invalid CYX {ch}{i}")
        if aa == "NME":
            require(atoms[ch, i] == {"C", "N"}, f"Invalid cap {ch}{i}")
        swapped = ((ch, i, " "), aa) in swaps
        if aa in {"HIS", "CYS", "NME"} or swapped:
            action = "swap methyl labels" if swapped else "CH3 to C" if aa == "NME" else "template"
            changes.append(
                dict(
                    chain=ch,
                    pdb_resseq=i,
                    resname=aa,
                    template=review.template(aa, (ch, i), decisions),
                    operation=action,
                )
            )
    return "\n".join(result) + "\n", changes


def prepare(case, args):
    if args.dry_run:
        print(
            f"  --suggest (pH {review.ph_value():g}, 两支) -> his_review.csv -> 人工确认 -> --check-review -> --run"
        )
        return
    pdb = case.directory(2) / "system.pdb"
    table = case.directory(2) / "residue_map.csv"
    decisions = args.approved[case.name, case.system]
    with publish(
        case,
        3,
        "leap_pdb",
        [verify(case, 2, "pdb"), pdb, table],
        ["leap.pdb", "templates.csv", review.SNAPSHOT],
    ) as work:
        if work is None:
            return
        text, changes = prepare_pdb(
            case, pdb.read_text(encoding="ascii").splitlines(), read_csv(table), decisions
        )
        (work / "leap.pdb").write_text(text, encoding="ascii")
        write_csv(work / "templates.csv", changes)
        record = review.snapshot(case, decisions, args.review_table)
        (work / review.SNAPSHOT).write_text(json.dumps(record, indent=2) + "\n")
        require(digest(review.TABLE) == args.review_digest, "运行期间确认表已改变")


if __name__ == "__main__":
    sys.exit(main(3, prepare, __doc__))
