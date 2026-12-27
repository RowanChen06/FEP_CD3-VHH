#!/usr/bin/env python3
"""第 1 步，用同一份 RFD4 预测构建两支 CIF。
复合物保留 D/E/H，按原抗原编号恢复 D/E，并给两个截断端加 NME。
游离态直接复制 H 链。两支不重折叠、不优化坐标。"""

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fep_common import REFERENCE, Case, main, publish, stamp
from residues import CD3


# From trim_cd3_ecto.py. These RFD4 antigens end exactly at the two cuts,
# so no following residue is available to locate a C-terminal NME.
def unit(vector):
    length = vector.length()
    if not math.isfinite(length) or length < 1e-6:
        raise ValueError("Degenerate CD3 C-terminal geometry")
    return vector * (1.0 / length)


def planar_direction(axis, toward, angle_degrees):
    perpendicular = unit(toward - axis * axis.dot(toward))
    angle = math.radians(angle_degrees)
    return axis * math.cos(angle) - perpendicular * math.sin(angle)


def make_nme(last):
    import gemmi

    carbonyl = last["C"][0].pos
    oxygen = last["O"][0].pos
    alpha_carbon = last["CA"][0].pos
    direction = planar_direction(unit(oxygen - carbonyl), alpha_carbon - carbonyl, 123.0)
    nitrogen = carbonyl + direction * 1.33
    methyl = (
        nitrogen + planar_direction(unit(carbonyl - nitrogen), alpha_carbon - nitrogen, 121.7) * 1.45
    )
    cap = gemmi.Residue()
    cap.name = "NME"
    cap.seqid = gemmi.SeqId(last.seqid.num + 1, " ")
    cap.het_flag = "H"
    for name, element, position in (("N", "N", nitrogen), ("CH3", "C", methyl)):
        atom = gemmi.Atom()
        atom.name = name
        atom.element = gemmi.Element(element)
        atom.pos = position
        cap.add_atom(atom)
    return cap


def make_ecto(structure, bound):
    import gemmi

    # Create a new model so the free CIF cannot retain CD3 polymer tables.
    result = gemmi.Structure()
    result.name = "RFD4_CD3_VHH" if bound else "RFD4_VHH"
    model = gemmi.Model("1")
    for ch in ("D", "E", "H") if bound else ("H",):
        chain = structure[0][ch].clone()
        if ch in CD3:
            for number, res in enumerate(chain, CD3[ch][0]):
                res.seqid = gemmi.SeqId(number, " ")
            chain.add_residue(make_nme(chain[-1]))
        for position, res in enumerate(chain, 1):
            res.subchain = ch
            res.entity_id = ch
            res.entity_type = gemmi.EntityType.Polymer
            res.label_seq = position
            for atom in res:
                if not math.isfinite(atom.b_iso):
                    atom.b_iso = 0.0  # metadata only; no change to the predicted positions
        model.add_chain(chain)
    result.add_model(model)
    result.setup_entities()
    for entity in result.entities:
        entity.full_sequence = [r.name for r in result[0][entity.name]]
    result.assign_serial_numbers()
    return result


@lru_cache(maxsize=2)
def load_pair(path, file_stamp, reference_stamp, row, source, parent_hash):
    """两支共享一次 CIF 解析。make_ecto 复制需要的链，避免互相修改。"""
    from rfd4 import read_generated

    case = Case(dict(row), dict(source), parent_hash, "source")
    return read_generated(case, path.read_bytes())


def prepare(case, args):
    if args.dry_run:
        print("  generated.cif ->", "D22-105+NME E23-126+NME H" if case.bound else "H only")
        return
    with publish(case, 1, "ecto", [case.local, REFERENCE], ["structure.cif", "source.json"]) as work:
        if work is None:
            return
        raw, qc = load_pair(
            case.local,
            stamp(case.local),
            stamp(REFERENCE),
            tuple(case.row.items()),
            tuple(case.source.items()),
            case.parent_hash,
        )
        ecto = make_ecto(raw, case.bound)
        import gemmi

        groups = gemmi.MmcifOutputGroups(True)
        # 预测结构还没有实验晶胞或模拟盒，不能沿用 Gemmi 的默认 1 Å 晶胞。
        groups.cell = groups.symmetry = False
        groups.auth_all = True
        ecto.make_mmcif_document(groups).write_file(str(work / "structure.cif"))
        record = dict(case.identity, source=case.source, source_qc=qc, chains=[c.name for c in ecto[0]])
        (work / "source.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        print(f"  {len(qc['warnings'])} raw geometry notices, see source.json")


if __name__ == "__main__":
    sys.exit(main(1, prepare, __doc__))
