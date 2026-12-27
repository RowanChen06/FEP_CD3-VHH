"""读取 Amber 拓扑、坐标和重启文件，检查电荷、肽键、二硫键及周期盒。
第 4–9 步共用同一套核验逻辑。支持文本重启和可选的 NetCDF 重启。"""

import math
import re
from array import array
from dataclasses import dataclass
from itertools import product

from fep_common import his_review, read_csv, require, verify
from residues import masks as planned_masks
from residues import validate_map

SOLVENT = {"WAT", "HOH", "TIP3", "TIP3P", "NA+", "CL-", "NA", "CL"}


def amber_float(field):
    return float(field.replace("D", "E").replace("d", "e"))


@dataclass
class Topology:
    atom_names: list
    residue_names: list
    residue_starts: list
    solute_nres: int
    heavy_bonds: list
    total_charge: float

    def atom(self, residue_index, atom_name):
        """Return a zero-based atom index from a zero-based residue index."""
        start, stop = self.residue_starts[residue_index : residue_index + 2]
        indices = [i for i in range(start, stop) if self.atom_names[i] == atom_name]
        if len(indices) != 1:
            raise ValueError(f"Amber 残基 {residue_index + 1} 的 {atom_name} 原子不唯一或缺失")
        return indices[0]


def read_topology(path):
    # Read only the prmtop flags used in this check. Numeric records use fixed widths.
    fields = {
        key: []
        for key in (
            "POINTERS",
            "ATOM_NAME",
            "RESIDUE_LABEL",
            "RESIDUE_POINTER",
            "BONDS_WITHOUT_HYDROGEN",
            "BOND_EQUIL_VALUE",
            "CHARGE",
        )
    }
    current = None
    width = 0
    with path.open(encoding="ascii") as stream:
        for line in stream:
            if line.startswith("%FLAG "):
                current = fields.get(line.split()[1])
                width = 0
            elif current is not None and line.startswith("%FORMAT"):
                match = re.match(r"%FORMAT\(\s*\d+\s*[a-z](\d+)", line, re.I)
                if not match:
                    raise ValueError(f"无法读取拓扑字段格式 {line.strip()}")
                width = int(match[1])
            elif current is not None and width and not line.startswith("%"):
                line = line.rstrip()
                current.extend(line[i : i + width].strip() for i in range(0, len(line), width))

    pointers = [int(x) for x in fields["POINTERS"]]
    if len(pointers) < 28 or pointers[0] <= 0 or pointers[11] <= 0:
        raise ValueError("拓扑缺少有效的 NATOM 或 NRES")
    if not pointers[27]:
        raise ValueError("拓扑未声明周期性盒子（IFBOX=0）")
    natom, nres = pointers[0], pointers[11]
    atom_names = fields["ATOM_NAME"]
    residue_names = fields["RESIDUE_LABEL"]
    starts = [int(x) - 1 for x in fields["RESIDUE_POINTER"]] + [natom]
    if len(atom_names) != natom or len(residue_names) != nres or len(starts) != nres + 1:
        raise ValueError("拓扑的原子或残基记录长度与 POINTERS 不符")
    if starts[0] != 0 or any(a >= b for a, b in zip(starts, starts[1:])):
        raise ValueError("拓扑的 RESIDUE_POINTER 顺序有误")
    solute_nres = next((i for i, x in enumerate(residue_names) if x.upper() in SOLVENT), nres)
    if not 0 < solute_nres < nres:
        raise ValueError("拓扑中未找到连续排列的溶质和溶剂/离子")

    # Amber stores each bond's atom numbers as zero-based coordinate offsets (3*i).
    data = [int(x) for x in fields["BONDS_WITHOUT_HYDROGEN"]]
    equilibrium = [amber_float(x) for x in fields["BOND_EQUIL_VALUE"]]
    if not data or len(data) % 3 or not equilibrium:
        raise ValueError("拓扑缺少有效的重原子键记录")
    limit = starts[solute_nres]
    bonds = []
    for a, b, parameter in zip(data[::3], data[1::3], data[2::3]):
        if not (
            0 <= a < 3 * natom
            and 0 <= b < 3 * natom
            and a % 3 == b % 3 == 0
            and 1 <= parameter <= len(equilibrium)
        ):
            raise ValueError("拓扑的重原子键索引越界或格式错误")
        if a // 3 < limit and b // 3 < limit:
            bonds.append((a // 3, b // 3, equilibrium[parameter - 1]))
    if not bonds or any(not math.isfinite(length) or length <= 0 for _, _, length in bonds):
        raise ValueError("拓扑的溶质重原子键长参数无效")
    charges = fields["CHARGE"]
    require(len(charges) == natom, "Invalid prmtop CHARGE count")
    total = math.fsum(map(amber_float, charges)) / 18.2223
    require(math.isfinite(total) and abs(total) <= 0.02, f"System charge {total} e")
    return Topology(atom_names, residue_names, starts, solute_nres, bonds, total)


@dataclass
class Restart:
    natom: int
    coordinates: array
    box: tuple
    time: float
    velocities: bool
    kind: str


def read_ascii_restart(path):
    with path.open(encoding="ascii") as stream:
        stream.readline()
        header = stream.readline().split()
        if not header or int(header[0]) <= 0:
            raise ValueError("rst7 缺少有效的原子数")
        natom = int(header[0])
        time = amber_float(header[1]) if len(header) >= 2 else None
        values = array("d")
        for line in stream:
            line = line.rstrip()
            values.extend(amber_float(line[i : i + 12]) for i in range(0, len(line), 12))
    ncoords = 3 * natom
    if len(values) not in (ncoords + 6, 2 * ncoords + 6):
        raise ValueError("rst7 数据长度不符，预期为 3N 或 6N 个数值加 6 个盒子参数")
    if not all(map(math.isfinite, values)):
        raise ValueError("rst7 含有非有限坐标、速度或盒子参数")
    return Restart(
        natom, values[:ncoords], tuple(values[-6:]), time, len(values) == 2 * ncoords + 6, "ascii"
    )


def read_netcdf_restart(path, signature):
    # Text restarts (ntxo=1) need only the Python standard library.
    try:
        from netCDF4 import Dataset
    except ImportError:
        if signature not in (b"CDF\x01", b"CDF\x02"):
            raise ValueError("读取此 NetCDF rst7 需要 netCDF4") from None
        try:
            from scipy.io import netcdf_file
        except ImportError as error:
            raise ValueError("读取 NetCDF rst7 需要 netCDF4 或 SciPy") from error
        dataset = netcdf_file(str(path), "r", mmap=False)
    else:
        dataset = Dataset(str(path), "r")

    with dataset as data:
        conventions = getattr(data, "Conventions", "")
        if conventions not in ("AMBERRESTART", b"AMBERRESTART"):
            raise ValueError("NetCDF 文件的 Conventions 不是 AMBERRESTART")
        variables = data.variables
        xyz = variables["coordinates"][...]
        if len(xyz.shape) != 2 or xyz.shape[1] != 3 or xyz.shape[0] < 1:
            raise ValueError("NetCDF rst7 的坐标维度不符")
        coords = array("d", xyz.ravel())
        has_velocities = "velocities" in variables
        if has_velocities:
            velocities = variables["velocities"][...]
            if velocities.shape != xyz.shape or not all(map(math.isfinite, velocities.ravel())):
                raise ValueError("NetCDF rst7 的速度无效")
        time = float(variables["time"][...].item()) if "time" in variables else None
        lengths = tuple(float(x) for x in variables["cell_lengths"][...].ravel())
        angles = tuple(float(x) for x in variables["cell_angles"][...].ravel())
        if not all(map(math.isfinite, coords)) or len(lengths) != 3 or len(angles) != 3:
            raise ValueError("NetCDF rst7 的坐标或盒子维度无效")
        return Restart(xyz.shape[0], coords, lengths + angles, time, has_velocities, "netcdf")


def read_restart(path):
    with path.open("rb") as stream:
        signature = stream.read(4)
    if signature.startswith(b"CDF") or signature == b"\x89HDF":
        return read_netcdf_restart(path, signature)
    return read_ascii_restart(path)


class Cell:
    """Cartesian lattice for the periodic box recorded in the NPT restart."""

    def __init__(self, box):
        a, b, c, alpha, beta, gamma = box
        if (
            not all(map(math.isfinite, box))
            or min(a, b, c) <= 0
            or not all(0 < angle < 180 for angle in (alpha, beta, gamma))
        ):
            raise ValueError("NPT 盒长或盒角无效")
        ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
        self.ax = a
        self.bx = b * cg
        self.by = b * math.sin(math.radians(gamma))
        self.cx = c * cb
        self.cy = c * (ca - cb * cg) / math.sin(math.radians(gamma))
        cz2 = c * c - self.cx * self.cx - self.cy * self.cy
        if cz2 <= 0:
            raise ValueError("NPT 盒子无法构成正体积晶胞")
        self.cz = math.sqrt(cz2)
        self.volume = self.ax * self.by * self.cz

        # Norms of the reciprocal vectors provide bounds for the image search.
        rx = -self.bx / self.by
        self.reciprocal_norms = (
            math.hypot(1, rx, -(self.cx + rx * self.cy) / self.cz) / self.ax,
            math.hypot(1, self.cy / self.cz) / self.by,
            1 / self.cz,
        )
        self.fast_radius = 0.5 / max(self.reciprocal_norms)

    def distance(self, coordinates, atom1, atom2):
        i, j = atom1 * 3, atom2 * 3
        x, y, z = (coordinates[i + k] - coordinates[j + k] for k in range(3))
        direct = math.hypot(x, y, z)
        if direct <= self.fast_radius:
            return direct
        w = z / self.cz
        v = (y - w * self.cy) / self.by
        u = (x - v * self.bx - w * self.cx) / self.ax
        u, v, w = (q - round(q) for q in (u, v, w))
        best = math.hypot(
            u * self.ax + v * self.bx + w * self.cx, v * self.by + w * self.cy, w * self.cz
        )
        ranges = []
        for fraction, norm in zip((u, v, w), self.reciprocal_norms):
            bound = best * norm + 1e-12
            ranges.append(range(math.ceil(fraction - bound), math.floor(fraction + bound) + 1))
        for i, j, k in product(*ranges):
            p, q, r = u - i, v - j, w - k
            distance = math.hypot(
                p * self.ax + q * self.bx + r * self.cx, q * self.by + r * self.cy, r * self.cz
            )
            best = min(best, distance)
        return best


def base_name(name):
    return name[1:] if len(name) == 4 and name[0] in {"N", "C"} else name


def check_restart(path, top, expected_time=None):
    state = read_restart(path)
    require(state.natom == len(top.atom_names), f"Wrong number of atoms: {path}")
    require(state.time is None or math.isfinite(state.time), f"Invalid restart time: {path}")
    cell = Cell(state.box)
    if expected_time is not None:
        require(state.velocities, f"Missing velocities: {path}")
        require(
            state.time is not None and abs(state.time - expected_time) < 0.01,
            f"Expected {expected_time} ps, found {state.time}: {path}",
        )
    else:
        require(not state.velocities, f"Unexpected velocities: {path}")
    return state, cell


def validate_amber_map(case, rows):
    """沿用早期步骤的序列和配对核验，逐位核对已确认的 Amber 模板。"""
    names = validate_map(case, rows)
    review = his_review()
    decisions = review.approved_states(case)
    for i, ((site, name), row) in enumerate(zip(names.items(), rows), 1):
        require(
            int(row["amber_resseq"]) == i
            and row["amber_resname"] == review.template(name, site, decisions),
            f"Wrong Amber residue: {site}",
        )
    return names


def masks(case, rows=None):
    if rows is not None:
        validate_amber_map(case, rows)
    # 上方已验证实际 Amber 编号为从 1 开始的连续序列。
    return planned_masks(case)


def check_topology(case, top, rows):
    names = validate_amber_map(case, rows)
    require(
        top.solute_nres == len(names)
        and [base_name(r) for r in top.residue_names[: top.solute_nres]]
        == [row["amber_resname"] for row in rows],
        "Solute label or size mismatch",
    )
    require(
        all(r.upper() in SOLVENT for r in top.residue_names[top.solute_nres :]),
        "Unexpected molecule after first solvent",
    )
    # Check all peptide links, including each C-NME bond, and no inter-chain peptide link.
    expected_cn, expected_ss = set(), set()
    mapping = {f"{ch}{n}": i for i, (ch, n) in enumerate(names)}
    for i, row in enumerate(rows):
        if i and row["pdb_chain"] == rows[i - 1]["pdb_chain"]:
            expected_cn.add(tuple(sorted((top.atom(i - 1, "C"), top.atom(i, "N")))))
        if row["resname"] == "NME":
            # In ff14SB the methyl atom of NME is named C. Its own C-N
            # bond is additional to the peptide link to the previous C.
            expected_cn.add(tuple(sorted((top.atom(i, "C"), top.atom(i, "N")))))
        if row["disulfide_partner_pdb"]:
            partner = mapping[row["disulfide_partner_pdb"]]
            expected_ss.add(tuple(sorted((top.atom(i, "SG"), top.atom(partner, "SG")))))
    actual_ss, actual_cn = set(), set()
    for a, b, _ in top.heavy_bonds:
        atoms = {top.atom_names[a], top.atom_names[b]}
        if atoms == {"SG"}:
            actual_ss.add(tuple(sorted((a, b))))
        if atoms == {"C", "N"}:
            actual_cn.add(tuple(sorted((a, b))))
    require(actual_ss == expected_ss, "Topology disulfide mismatch")
    require(actual_cn == expected_cn, "Missing or unexpected peptide/NME bond")


def load_build(case):
    record = verify(case, 4, "build")
    build = record.parent
    top = read_topology(build / "system.prmtop")
    rows = read_csv(build / "residue_map.csv")
    check_topology(case, top, rows)
    return top, rows, record
