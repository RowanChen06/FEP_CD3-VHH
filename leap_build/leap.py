"""两个框架共用的 LEaP 读写操作。按已核实的编号生成建键语句，读取水盒体积。

每次调用均忽略自动启动的 leaprc，使用模板中明确声明的力场。
失败时保留命令文件与日志，供调用层检查。
"""

import csv
import math
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass, field

FLOAT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
VOLUME_LINE = re.compile(rf"^\s*Volume:\s*({FLOAT})\s+A\^3(?:\s|$)", re.MULTILINE)


@dataclass
class LeapResidue:
    name: str
    number: int
    atoms: dict = field(default_factory=dict)


def site_label(site):
    chain, number, insertion = site
    return f"{chain}:{number}{insertion.strip()}"


def render(template, **values):
    markers = re.compile(r"@([A-Z_]+)@")
    try:
        return markers.sub(lambda match: values[match.group(1)], template)
    except KeyError as exc:
        raise ValueError(f"LEaP 模板缺少对应参数 {exc.args[0]}。") from exc


def run_leap(executable, commands, log_path, working_dir):
    with log_path.open("x", encoding="utf-8") as log:
        finished = subprocess.run(
            [executable, "-s", "-f", str(commands)],
            cwd=working_dir,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if finished.returncode != 0:
        raise RuntimeError(f"tleap 执行失败，请查看 {log_path}")
    return log_path.read_text(encoding="utf-8", errors="replace")


def read_leap_unit(path):
    # OFF 的 resx 指向残基表，该表的 seq 才是 mol.<seq> 所用编号。
    sections = defaultdict(list)
    section = ""
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("!"):
            section = (
                line.split(maxsplit=1)[0].rsplit(".", 1)[-1] if line.startswith("!entry.") else ""
            )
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
