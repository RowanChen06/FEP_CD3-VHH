"""统一 D/E/H 链的原始编号、封端、二硫键与 Amber 选择范围。
通过 H 链序列和反向突变检查父子关系，从已核验的映射表生成主链约束。
增加新构建体时先复核 CD3、CD3_SS 和组氨酸模板。"""

import re
from hashlib import sha256
from itertools import groupby

from fep_common import require

CD3 = {"D": (22, 105), "E": (23, 126)}
CD3_SS = (("D", 37, 73), ("D", 93, 96), ("E", 49, 98), ("E", 119, 122))
AA = dict(
    zip(
        "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
        "ARNDCQEGHILKMFPSTWYV",
    )
)
TEMPLATES = {"HIS": "HIE", "CYS": "CYX"}
BACKBONE = "@N,CA,C,O,OXT"


def check_sequence(case, sequence):
    require(
        len(sequence) == case.length
        and sha256(sequence.encode()).hexdigest() == case.row["h_sequence_sha256"],
        f"H sequence mismatch: {case.name}",
    )
    parent = list(sequence)
    edits = {}
    for change in case.row["mutations"].split():
        match = re.fullmatch(r"([A-Z])([1-9]\d*)([A-Z])", change)
        require(match, f"Invalid mutation: {change}")
        before, number, after = match.groups()
        pos = int(number)
        require(
            pos not in edits and pos <= len(parent) and sequence[pos - 1] == after and before != after,
            f"H position mismatch: {change}",
        )
        parent[pos - 1] = before
        edits[pos] = change
    require(
        len(edits) == int(case.row["n_changes"])
        and sha256("".join(parent).encode()).hexdigest() == case.parent_hash,
        f"Mutations disagree with parent: {case.name}",
    )
    return edits


def sites(case):
    if case.bound:
        for chain, (first, last) in CD3.items():
            for number in range(first, last + 2):  # include one C-terminal NME
                yield chain, number
    for number in range(1, case.length + 1):
        yield "H", number


def disulfides(names):
    """Require the four known CD3 pairs and exactly two VHH cysteines."""
    h_cys = [i for (ch, i), name in names.items() if ch == "H" and name == "CYS"]
    require(len(h_cys) == 2, f"Review VHH cysteine pattern: {h_cys}")
    pairs = [(("H", h_cys[0]), ("H", h_cys[1]))]
    if any(ch in CD3 for ch, _ in names):
        pairs = [((ch, a), (ch, b)) for ch, a, b in CD3_SS] + pairs
    require(
        {site for pair in pairs for site in pair}
        == {site for site, name in names.items() if name == "CYS"},
        "Unexpected CD3 cysteine pattern",
    )
    return pairs


def validate_map(case, rows, *, amber=False):
    names = {}
    expected = list(sites(case))
    require(len(rows) == len(expected), "Wrong solute length")
    for index, (site, row) in enumerate(zip(expected, rows), 1):
        chain, position = site
        require(
            (row["pdb_chain"], int(row["pdb_resseq"])) == site and not row["pdb_icode"].strip(),
            f"Unexpected residue mapping at {index}",
        )
        cap = chain in CD3 and position == CD3[chain][1] + 1
        name = row["resname"]
        require(name == "NME" if cap else name in AA, f"Unexpected residue {site} {name}")
        if amber:
            require(
                int(row["amber_resseq"]) == index and row["amber_resname"] == TEMPLATES.get(name, name),
                f"Wrong Amber residue: {site}",
            )
        names[site] = name
    check_sequence(case, "".join(AA[name] for (chain, _), name in names.items() if chain == "H"))
    pairs = disulfides(names)
    partners = {a: b for p in pairs for a, b in (p, p[::-1])}
    for site, row in zip(expected, rows):
        other = partners.get(site)
        require(
            row["disulfide_partner_pdb"] == (f"{other[0]}{other[1]}" if other else ""),
            f"Disulfide mapping mismatch: {site}",
        )
    return names


def ranges(indices):
    blocks = []
    for _, group in groupby(enumerate(indices), lambda x: x[1] - x[0]):
        numbers = [n for _, n in group]
        blocks.append(f"{numbers[0]}-{numbers[-1]}" if len(numbers) > 1 else str(numbers[0]))
    require(blocks, "Empty Amber mask")
    return ":" + ",".join(blocks)


def masks(case, rows=None):
    """Plan from the manifest. For a real run require the verified Amber map."""
    layout = list(sites(case))
    if rows is not None:
        validate_map(case, rows, amber=True)
        indices = [int(row["amber_resseq"]) for row in rows]
    else:
        indices = list(range(1, len(layout) + 1))
    normal = [(i, ch) for i, (ch, n) in zip(indices, layout) if ch == "H" or n <= CD3[ch][1]]
    parts = dict(
        SOLUTE=ranges(indices),
        BACKBONE=ranges(i for i, _ in normal) + BACKBONE,
        VHH=ranges(i for i, ch in normal if ch == "H"),
    )
    if case.bound:
        parts.update(
            CD3=ranges(i for i, ch in normal if ch in CD3),
            ANCHOR=ranges(i for i, ch in normal if ch == "E"),
        )
    return parts
