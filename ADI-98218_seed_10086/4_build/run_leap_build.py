#!/usr/bin/env python3
"""第 4 步，用 tleap 建立溶剂化体系。
先核对 LEaP 内部编号与原子坐标，再用试水盒体积计算盐对数，最后检查正式拓扑。
本步只使用 CPU，并发上限由 --jobs 或 FEP_CPU_JOBS 设置。"""

import csv
import math
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
from amber_io import base_name, check_restart, read_topology
from fep_common import his_review, input_template, main, publish, read_csv, require, verify
from fill_amber_resseq import fill_amber_resseq
from residues import disulfides, validate_map

SALT_MOLARITY = 0.15
AVOGADRO = 6.02214076e23
FLOAT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
VOLUME_LINE = re.compile(rf"^\s*Volume:\s*({FLOAT})\s+A\^3(?:\s|$)", re.MULTILINE)
LEAP_ERRORS = re.compile(r"\bErrors\s*=\s*(\d+)", re.IGNORECASE)
LEAP_FATAL = re.compile(r"(?im)^\s*(?:[^\r\n]+:\s+)?fatal(?:\s+error)?\s*[:!]")


@dataclass
class PdbResidue:
    name: str
    atoms: dict = field(default_factory=dict)


@dataclass
class LeapResidue:
    name: str
    number: int
    atoms: dict = field(default_factory=dict)


def site_label(site):
    chain, number, insertion = site
    return f"{chain}:{number}{insertion.strip()}"


def read_prepared_pdb(data, names, decisions):
    residues = {}
    chain_ends = {}
    annotations = set()
    models = 0
    for line in data.decode("utf-8-sig").splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            models += 1
        elif record == "SSBOND":
            first = line[15], int(line[17:21]), line[21]
            second = line[29], int(line[31:35]), line[35]
            pair = tuple(sorted((first, second)))
            if pair in annotations:
                raise ValueError("PDB 含有重复的 SSBOND 记录。")
            annotations.add(pair)
        elif record in {"ATOM", "HETATM"}:
            site = line[21], int(line[22:26]), line[26]
            name = line[17:20].strip()
            atom = line[12:16].strip()
            residue = residues.setdefault(site, PdbResidue(name))
            if residue.name != name or atom in residue.atoms:
                raise ValueError(f"{site_label(site)} 的坐标有重复或多个备选构象。")
            if site != chain_ends.get(site[0]) and residue.atoms:
                raise ValueError(f"{site_label(site)} 的原子记录未按残基连续排列。")
            residue.atoms[atom] = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            chain_ends[site[0]] = site

    expected = [(ch, number, " ") for ch, number in names]
    require(models <= 1 and list(residues) == expected, "Incorrect chain order or numbering")
    pairs = [tuple((*site, " ") for site in pair) for pair in disulfides(names)]
    require(annotations == set(pairs), "SSBOND annotations differ from residue map")
    for site, original in residues.items():
        name = names[site[:2]]
        require(
            original.name == his_review().template(name, site[:2], decisions),
            f"Unexpected template: {site}",
        )
        require(
            all(math.isfinite(x) for xyz in original.atoms.values() for x in xyz),
            f"Invalid atom coordinates: {site}",
        )
    return residues, pairs


def render(template, **values):
    markers = re.compile(r"@([A-Z_]+)@")
    try:
        return markers.sub(lambda match: values[match.group(1)], template)
    except KeyError as exc:
        raise ValueError(f"LEaP 模板缺少对应参数 {exc.args[0]}。") from exc


def run_leap(executable, commands, log_path, working_dir):
    with log_path.open("x", encoding="utf-8") as log:
        finished = subprocess.run(
            [executable, "-f", str(commands)],
            cwd=working_dir,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    text = log_path.read_text(encoding="utf-8", errors="replace")
    if (
        finished.returncode != 0
        or LEAP_FATAL.search(text)
        or any(int(n) for n in LEAP_ERRORS.findall(text))
    ):
        raise RuntimeError(f"tleap 执行失败。请查看 {log_path}")
    return text


def read_leap_unit(path):
    # OFF resx indexes the residues table. That table's seq is the number in mol.<seq>.
    sections = defaultdict(list)
    section = ""
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("!"):
            section = line.split(maxsplit=1)[0].rsplit(".", 1)[-1] if line.startswith("!entry.") else ""
        elif section in {"atoms", "positions", "residues", "connectivity"} and line.strip():
            sections[section].append(line.split())
    atoms = sections["atoms"]
    positions = sections["positions"]
    residues = [LeapResidue(row[0].strip('"'), int(row[1])) for row in sections["residues"]]
    if not residues or not atoms or len(positions) != len(atoms):
        raise ValueError("LEaP 临时 OFF 缺少残基、原子或坐标记录。")
    charge = 0.0
    for index, (row, xyz) in enumerate(zip(atoms, positions), start=1):
        name, _, _, residue_index, _, _, _, atom_charge = row
        residue_index = int(residue_index)
        if not 1 <= residue_index <= len(residues):
            raise ValueError("LEaP OFF 中的原子残基索引超出范围。")
        residue = residues[residue_index - 1]
        name = name.strip('"')
        if name in residue.atoms:
            raise ValueError(f"LEaP 残基 {residue.number} 中出现同名原子 {name}。")
        residue.atoms[name] = (index, tuple(map(float, xyz)))
        charge += float(atom_charge)
    bonds = {tuple(sorted(map(int, row[:2]))) for row in sections["connectivity"]}
    if not math.isfinite(charge) or abs(charge - round(charge)) > 0.02:
        raise ValueError(f"溶质净电荷 {charge:.5f} e 与整数电荷不符。")
    return residues, round(charge), bonds


def verify_numbering(pdb, unit):
    numbers = [residue.number for residue in unit]
    if len(pdb) != len(unit) or len(set(numbers)) != len(numbers) or any(n < 1 for n in numbers):
        raise ValueError(f"输入 PDB 有 {len(pdb)} 个残基，LEaP 读入 {len(unit)} 个，编号校验失败。")
    matched = {}
    for (site, original), actual in zip(pdb.items(), sorted(unit, key=lambda residue: residue.number)):
        label = site_label(site)
        if original.name != base_name(actual.name):
            raise ValueError(f"{label} 的模板为 {original.name}，LEaP 对应记录为 {actual.name}。")
        # Preserve even predicted side-chain positions with zero CIF occupancy.
        for name in original.atoms:
            origin = original.atoms.get(name)
            observed = actual.atoms.get(name)
            if origin is None or observed is None or not math.dist(origin, observed[1]) <= 0.01:
                raise ValueError(f"{label} 的 {name} 坐标和 LEaP 编号 {actual.number} 无法对应。")
        matched[site] = actual
    return matched


def disulfide_commands(matched, existing_bonds, map_path, pairs):
    commands = []
    rows = []
    expected = set()
    all_sg = {res.atoms["SG"][0] for res in matched.values() if "SG" in res.atoms}
    for first, second in pairs:
        a, b = matched[first], matched[second]
        edge = tuple(sorted((a.atoms["SG"][0], b.atoms["SG"][0])))
        expected.add(edge)
        if edge not in existing_bonds:
            commands.append(f"bond mol.{a.number}.SG mol.{b.number}.SG")
        distance = math.dist(a.atoms["SG"][1], b.atoms["SG"][1])
        rows.append(
            (
                site_label(first),
                site_label(second),
                a.number,
                b.number,
                "SG",
                "SG",
                f"{distance:.3f}",
                "VERIFIED",
            )
        )
    if any(a in all_sg and b in all_sg and (a, b) not in expected for a, b in existing_bonds):
        raise ValueError("LEaP 读入时出现了配置以外的 SG–SG 键。")
    with map_path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            (
                "pdb_res1",
                "pdb_res2",
                "leap_res1",
                "leap_res2",
                "atom1",
                "atom2",
                "sg_distance_A",
                "status",
            )
        )
        writer.writerows(rows)
    return "\n".join(commands)


def box_volume(leap_output):
    matches = VOLUME_LINE.findall(leap_output)
    if len(matches) != 1:
        raise ValueError("LEaP 日志中需要有一条可识别的周期盒 Volume（A^3）记录。")
    volume = float(matches[0].replace("D", "E").replace("d", "e"))
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("LEaP 生成的周期盒体积无效。")
    return volume


def salt_pairs(volume):
    return int(SALT_MOLARITY * AVOGADRO * volume * 1e-27 + 0.5)


def final_commands(charge, pairs):
    commands = []
    if charge:
        counterion = "Na+" if charge < 0 else "Cl-"
        commands.append(f"addIonsRand mol {counterion} 0")
    if pairs:
        commands.append(f"addIonsRand mol Na+ {pairs} Cl- {pairs}")
    commands.extend(("charge mol", "check mol", "saveAmberParm mol system.prmtop system.inpcrd"))
    return "\n".join(commands)


def build(case, args):
    inspect = HERE / "inspect.leap.in"
    template = HERE / "build.leap.in"
    if args.dry_run:
        print("  leap.pdb -> inspect OFF -> probe TIP3P Oct 12 A -> neutralize + 0.15 M NaCl")
        print("  -> system.prmtop + system.inpcrd + verified residue_map.csv")
        return
    exe = args.executable
    pdb_path = case.directory(3) / "leap.pdb"
    table = case.directory(2) / "residue_map.csv"
    inputs = [verify(case, 3, "leap_pdb"), pdb_path, table, inspect, template]
    outputs = [
        "system.prmtop",
        "system.inpcrd",
        "residue_map.csv",
        "inspect/disulfide_map.csv",
        "inspect/inspect.log",
        "probe/probe.log",
        "build.log",
    ]
    rows = read_csv(table)
    pdb, pairs = read_prepared_pdb(
        pdb_path.read_bytes(), validate_map(case, rows), his_review().approved_states(case)
    )
    with publish(case, 4, "build", inputs, outputs) as work:
        if work is None:
            return
        shutil.copyfile(pdb_path, work / "leap.pdb")
        (work / "inspect").mkdir()
        (work / "probe").mkdir()

        def execute(text, commands, log):
            (work / commands).write_text(text, encoding="ascii")
            # Pass relative paths to avoid shell splitting in the tleap wrapper.
            return run_leap(exe, commands, work / log, work)

        source = '"leap.pdb"'
        execute(
            render(input_template(inspect), INPUT_PDB=source),
            "inspect/inspect.leap.in",
            "inspect/inspect.log",
        )
        unit, charge, existing = read_leap_unit(work / "inspected_unit.off")
        matched = verify_numbering(pdb, unit)
        bonds = disulfide_commands(matched, existing, work / "inspect/disulfide_map.csv", pairs)
        base = input_template(template)
        probe = execute(
            render(base, INPUT_PDB=source, DISULFIDE_COMMANDS=bonds, FINAL_COMMANDS="# volume probe"),
            "probe/build.leap.in",
            "probe/probe.log",
        )
        volume = box_volume(probe)
        salt = salt_pairs(volume)
        log = execute(
            render(
                base,
                INPUT_PDB=source,
                DISULFIDE_COMMANDS=bonds,
                FINAL_COMMANDS=final_commands(charge, salt),
            ),
            "build.leap.in",
            "build.log",
        )
        require(math.isclose(volume, box_volume(log), rel_tol=1e-6, abs_tol=0.01), "Box volume changed")
        top = read_topology(work / "system.prmtop")
        state, _ = check_restart(work / "system.inpcrd", top)
        bath = Counter(name.upper() for name in top.residue_names[top.solute_nres :])
        na, cl = bath["NA+"] + bath["NA"], bath["CL-"] + bath["CL"]
        require(
            bath["WAT"] > 0 and (na, cl) == (salt + max(-charge, 0), salt + max(charge, 0)),
            f"Water or ion mismatch: {bath}",
        )
        fill_amber_resseq(case, rows, pdb, matched, top, state, work / "residue_map.csv")
        summary = (
            f"Volume={volume:.3f} A^3, solute charge={charge:+d}, NaCl pairs={salt}, "
            f"WAT={bath['WAT']}, Na+={na}, Cl-={cl}, net={top.total_charge:+.5f} e, "
            f"SG-SG={len(pairs)}, solute residues={len(pdb)}"
        )
        with (work / "build.log").open("a") as handle:
            handle.write(f"\n[run_leap_build] {summary}\n")
        print(" ", summary)


if __name__ == "__main__":
    sys.exit(main(4, build, __doc__))
