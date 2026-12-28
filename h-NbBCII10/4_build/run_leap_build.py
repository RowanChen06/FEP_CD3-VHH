#!/usr/bin/env python3
"""第 4 步，根据 config/simulation_config.toml 为每份已确认的 LEaP PDB 建模。

先核对链、端基、HIS、二硫键与 LEaP 编号，再由试水盒体积确定背景盐对数。
正式建模后检查拓扑、离子、坐标和几何，保存逐体系证据，最后汇总本批复核项。
只用 CPU。并发上限由 environment/server.env 中的 FEP_CPU_JOBS 或 --jobs 指定。
"""

import math
import re
import shutil
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path[:0] = [str(HERE.parent), str(HERE.parents[1])]
from amber_io import base_name, check_restart, read_topology
from fep_common import (
    digest,
    his_review,
    input_template,
    main,
    publish,
    read_csv,
    require,
    verify,
    write_csv,
)
from fill_amber_resseq import fill_amber_resseq
from residues import disulfides, validate_map

from leap_build.config import CONFIG, final_commands, load_config, salt_pairs
from leap_build.leap import (
    box_volume,
    disulfide_commands,
    read_leap_unit,
    render,
    run_leap,
    site_label,
)
from leap_build.provenance import Trace
from leap_build.quality import (
    ION_FIELDS,
    check_view,
    expected_charge,
    image_gap,
    inspect_bath,
    ion_distances,
    protein_geometry,
    warning,
)
from leap_build.report import save_metrics, summarize

INSPECT = HERE / "inspect.leap.in"
BUILD = HERE / "build.leap.in"


@dataclass
class PdbResidue:
    name: str
    atoms: dict = field(default_factory=dict)
    zero_occupancy: list = field(default_factory=list)


def read_prepared_pdb(data, names, decisions):
    residues = {}
    chain_ends = {}
    annotations = set()
    terminated = set()
    last_site = None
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
        elif record == "TER":
            require(
                last_site is not None and last_site[0] not in terminated, "TER 重复或缺少前置原子"
            )
            require((line[21], int(line[22:26]), line[26]) == last_site, "TER 编号与链末端不符")
            terminated.add(last_site[0])
        elif record in {"ATOM", "HETATM"}:
            site = line[21], int(line[22:26]), line[26]
            name = line[17:20].strip()
            atom = line[12:16].strip()
            require(site[0] not in terminated, "TER 后不能继续同一链")
            if last_site and last_site[0] != site[0]:
                require(last_site[0] in terminated, "链间缺少 TER")
            last_site = site
            if site not in residues:
                residues[site] = PdbResidue(name)
            residue = residues[site]
            if residue.name != name or atom in residue.atoms:
                raise ValueError(f"{site_label(site)} 的坐标有重复或多个备选构象。")
            if site != chain_ends.get(site[0]) and residue.atoms:
                raise ValueError(f"{site_label(site)} 的原子记录未按残基连续排列。")
            residue.atoms[atom] = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            if line[54:60].strip() and float(line[54:60]) == 0:
                residue.zero_occupancy.append(atom)
            chain_ends[site[0]] = site

    expected = [(ch, number, " ") for ch, number in names]
    require(models <= 1 and list(residues) == expected, "Incorrect chain order or numbering")
    require(terminated == set(chain_ends), "PDB 缺少链末端 TER")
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


def verify_numbering(pdb, unit):
    numbers = [residue.number for residue in unit]
    if len(pdb) != len(unit) or len(set(numbers)) != len(numbers) or any(n < 1 for n in numbers):
        raise ValueError(f"输入 PDB 有 {len(pdb)} 个残基，LEaP 读入 {len(unit)} 个，编号校验失败。")
    matched = {}
    for (site, original), actual in zip(
        pdb.items(), sorted(unit, key=lambda residue: residue.number)
    ):
        label = site_label(site)
        if original.name != base_name(actual.name):
            raise ValueError(f"{label} 的模板为 {original.name}，LEaP 对应记录为 {actual.name}。")
        # 包括原预测中占有率为零的侧链原子。
        for name, origin in original.atoms.items():
            observed = actual.atoms.get(name)
            if observed is None or not math.dist(origin, observed[1]) <= 0.01:
                raise ValueError(f"{label} 的 {name} 坐标和 LEaP 编号 {actual.number} 无法对应。")
        added = {
            name
            for name in actual.atoms.keys() - original.atoms.keys()
            if not name.lstrip("0123456789").startswith("H")
        }
        if site == next(reversed(pdb)) and site[0] == "H":
            added.discard("OXT")
        require(not added, f"{label} 意外增加了重原子 {sorted(added)}")
        matched[site] = actual
    return matched


def prepare_batch(args):
    """预览和实际运行共用一次配置校验。预览不打开结构文件或调用 tleap。"""
    cfg = args.cfg = load_config()
    for path, required in (
        (INSPECT, {"PROTEIN_RC", "WATER_RC", "INPUT_PDB"}),
        (
            BUILD,
            {
                "PROTEIN_RC",
                "WATER_RC",
                "INPUT_PDB",
                "DISULFIDE_COMMANDS",
                "SOLVATION",
                "FINAL_COMMANDS",
            },
        ),
    ):
        text = input_template(path)
        markers = re.findall(r"@([A-Z0-9_]+)@", text)
        require(sorted(markers) == sorted(required), f"模板占位符缺失、重复或多余 {path}")
    print(
        f"{CONFIG.name}  {cfg.protein_force_field} / {cfg.water_model}  {cfg.solvation}  "
        f"中和后添加 {cfg.salt_molarity:g} M {cfg.salt}  {cfg.placement}"
    )
    if args.dry_run:
        print("仅预览。核对 TER、NME、HIS、二硫键，探测盒体积，再检查拓扑和离子。")
        print("正式运行后汇总至 4_build/build_summary*.csv 和 build_warnings*.csv。")


def build(case, args):
    if args.dry_run:
        return
    cfg = args.cfg
    pdb_path = case.directory(3) / "leap.pdb"
    table = case.directory(2) / "residue_map.csv"
    inputs = [verify(case, 3, "leap_pdb"), pdb_path, table, INSPECT, BUILD]
    outputs = [
        "system.prmtop",
        "system.inpcrd",
        "residue_map.csv",
        "solvated.pdb",
        "inspect/disulfide_map.csv",
        "inspect/inspect.log",
        "probe/probe.log",
        "build.log",
        "build_metrics.json",
        "build_warnings.csv",
        "initial_ions.csv",
        "build_provenance.json",
        CONFIG.name,
    ]
    with publish(case, 4, "build", inputs, outputs) as work:
        if work is None:
            return {"status": "SKIP"}
        shutil.copyfile(CONFIG, work / CONFIG.name)
        require(digest(work / CONFIG.name) == cfg.sha256, "批次启动后配置已变化")
        shutil.copyfile(pdb_path, work / "leap.pdb")
        rows = read_csv(table)
        pdb, pairs = read_prepared_pdb(
            (work / "leap.pdb").read_bytes(),
            validate_map(case, rows),
            his_review().approved_states(case),
        )
        trace = Trace(args.executable, cfg, digest)
        (work / "inspect").mkdir()
        (work / "probe").mkdir()

        def execute(text, commands, log):
            (work / commands).write_text(text, encoding="ascii")
            # LEaP 只接收相对路径，项目所在的父目录可以含空格。
            result = run_leap(args.executable, commands, work / log, work)
            trace.collect(result, log, work)
            return result

        markers = dict(cfg.markers, INPUT_PDB='"leap.pdb"')
        execute(
            render(input_template(INSPECT), **markers),
            "inspect/inspect.leap.in",
            "inspect/inspect.log",
        )
        unit, charge, existing = read_leap_unit(work / "inspected_unit.off")
        matched = verify_numbering(pdb, unit)
        expected = expected_charge(pdb)
        require(
            charge == expected,
            f"LEaP 溶质电荷 {charge:+d} e 和已确认模板、端基推算值 {expected:+d} e 不符",
        )
        markers["DISULFIDE_COMMANDS"] = disulfide_commands(
            matched, existing, work / "inspect/disulfide_map.csv", pairs
        )
        base = input_template(BUILD)
        probe = execute(
            render(base, **markers, FINAL_COMMANDS="# volume probe"),
            "probe/build.leap.in",
            "probe/probe.log",
        )
        volume = box_volume(probe)
        salt = salt_pairs(volume, cfg)
        log = execute(
            render(base, **markers, FINAL_COMMANDS=final_commands(charge, salt, cfg)),
            "build.leap.in",
            "build.log",
        )
        require(
            math.isclose(volume, box_volume(log), rel_tol=1e-6, abs_tol=0.01),
            "试盒和正式盒体积不同",
        )
        top = read_topology(work / "system.prmtop")
        state, cell = check_restart(work / "system.inpcrd", top)
        fill_amber_resseq(case, rows, pdb, matched, top, state, work / "residue_map.csv")
        check_view(work / "solvated.pdb", state.natom)
        ions, bath = inspect_bath(top, state, cell, cfg, charge, salt, volume)
        coords, distances, alerts = ion_distances(top, rows, ions, state, cell, cfg)
        write_csv(work / "initial_ions.csv", coords, ION_FIELDS)
        notices = trace.notices + alerts + protein_geometry(top, rows, state, cell, cfg)
        gap, first, second = image_gap(top, state, cell)
        if gap < 2 * cfg.buffer_angstrom:
            notices.append(
                warning(
                    "IMAGE_GAP",
                    f"溶质与周期镜像最近重原子 {first}、{second} 相距 {gap:.4f} Å，"
                    f"低于两倍建盒缓冲距离 {2 * cfg.buffer_angstrom:g} Å",
                )
            )
        zero = [f"{site_label(site)}.{a}" for site, r in pdb.items() for a in r.zero_occupancy]
        if zero:
            notices.append(warning("ZERO_OCCUPANCY", "保留原坐标 " + ", ".join(zero), "leap.pdb"))
        if state.natom > 99999 or len(top.residue_names) > 9999:
            notices.append(
                warning(
                    "PDB_NUMBERING",
                    "超出传统 PDB 编号范围，使用拓扑和 inpcrd 定位原子",
                    "solvated.pdb",
                    severity="INFO",
                )
            )
        ph = his_review().ph_value()
        signature = trace.save(work, ph)
        counts = Counter(r.name for r in pdb.values())
        metrics = dict(
            config_sha256=cfg.sha256,
            amber_inputs_sha256=signature,
            protein_force_field=cfg.protein_force_field,
            water_model=cfg.water_model,
            box_shape=cfg.box_shape,
            buffer_A=cfg.buffer_angstrom,
            salt=cfg.salt,
            placement=cfg.placement,
            target_salt_M=cfg.salt_molarity,
            his_ph=ph,
            min_image_gap_A=round(gap, 4),
            image_atom_1=first,
            image_atom_2=second,
            total_atoms=state.natom,
            solute_residues=len(rows),
            disulfides=len(pairs),
            nme_count=counts["NME"],
            hid=counts["HID"],
            hie=counts["HIE"],
            hip=counts["HIP"],
            zero_occupancy_atoms=len(zero),
            tleap_warnings=sum(trace.counts.values()),
            **dict(
                zip(
                    ("a_A", "b_A", "c_A", "alpha_deg", "beta_deg", "gamma_deg"),
                    state.box,
                    strict=True,
                )
            ),
            **bath,
            **distances,
        )
        save_metrics(work, metrics, notices, write_csv)
        summary = (
            f"{case.name} {case.system} {metrics['quality']}  V={volume:.3f} A^3  "
            f"Q={charge:+d} e  NaCl={salt} pairs ({bath['realized_salt_M']:.6f} M)  "
            f"WAT={bath['water_count']} Na+={bath['na_count']} Cl-={bath['cl_count']}  "
            f"net={top.total_charge:+.5f} e  SG-SG={len(pairs)}  reviews={metrics['review_count']}"
        )
        with (work / "build.log").open("a", encoding="utf-8") as handle:
            handle.write(f"\n[run_leap_build] {summary}\n")
    print(" ", summary)
    return {"status": "BUILT"}


def report_batch(selected, outcomes, args):
    summarize(HERE, selected, outcomes, args)


if __name__ == "__main__":
    sys.exit(main(4, build, __doc__, prepare_batch=prepare_batch, report_batch=report_batch))
