"""按原子、残基索引合并两套标准 Amber 力场项，不按空间距离猜测公共原子。
A 蛋白、B 的整套突变残基、A 浴依序写出。B 的所有跨残基键、角和二面角仍连接相应公共原子。
"""

import itertools
from copy import copy

import numpy as np
import parmed as pmd
from fep_common import require
from parmed.amber import AmberParm
from parmed.amber.mask import AmberMask


def slice_structure(parm, selection, coordinates):
    # 先转为普通 Structure，让 ParmEd 为所选原子重新组织 LJ 参数表。
    part = pmd.Structure.__getitem__(parm, selection).copy(pmd.Structure)
    part.box = None
    part.coordinates = coordinates
    return part


def combine(parts, box):
    result, *rest = parts
    for part in rest:
        result += part
    result.box = box
    return AmberParm.from_structure(result)


def reference_b(a, b, placement, removed):
    """独立的 λ=1 物理参考，由 B 原生蛋白与 A 的其余完整溶剂分子组成。"""
    keep = [i for i in range(a.solute, len(a.parm.atoms)) if i not in removed]
    protein = slice_structure(b.parm, slice(0, b.solute), placement.xyz)
    bath = slice_structure(a.parm, keep, a.xyz[keep])
    return combine([protein, bath], a.box.values)


def _copy_terms(target, source, index, changed=None):
    """公共项取 A 一份。对 B 只添加至少涉及一个变异残基的项。"""
    for name, arity in (("bond", 2), ("angle", 3), ("dihedral", 4)):
        params = {}
        types = getattr(target, name + "_types")
        terms = getattr(target, name + "s")
        for term in getattr(source, name + "s"):
            ids = tuple(getattr(term, f"atom{i}").idx for i in range(1, arity + 1))
            if changed is not None and changed.isdisjoint(ids):
                continue
            require(
                term.type is not None and all(i in index for i in ids), f"缺失 {name} 参数或连接 {ids}"
            )
            atoms = [target.atoms[index[i]] for i in ids]
            key = id(term.type)
            if key not in params:
                params[key] = copy(term.type)
                types.append(params[key])
            typ = params[key]
            if arity == 2:
                new = pmd.Bond(*atoms, type=typ, order=term.order)
            elif arity == 3:
                new = pmd.Angle(*atoms, type=typ)
            else:
                new = pmd.Dihedral(*atoms, type=typ, improper=term.improper, ignore_end=term.ignore_end)
            terms.append(new)
        types.claim()
        terms.claim()


def assemble(a, b, placement, coions):
    """建立成键项的并集与一对一投影。仅去耦离子没有 λ=1 对应原子。"""
    removed = {x["atom"] - 1 for x in coions}
    modified_a, modified_b = placement.changed_a, placement.changed_b
    matched = placement.matched
    to_b = {v: k for k, v in matched.items()}
    new_b = sorted(modified_b)
    shift = len(new_b)
    a_h = {i: i if i < a.solute else i + shift for i in range(len(a.parm.atoms))}
    b_h = {i: matched[i] for i in range(b.solute) if i not in modified_b}
    b_h.update({i: a.solute + j for j, i in enumerate(new_b)})
    require(
        set(b_h) == set(range(b.solute)) and len(set(b_h.values())) == b.solute,
        "B 端原子到混合拓扑的映射不完整",
    )
    hybrid = pmd.Structure()
    rows = []
    xyz = np.concatenate((a.xyz[: a.solute], placement.xyz[new_b], a.xyz[a.solute :]))
    bath_b = b.solute
    current = None
    resnum = 0
    for endpoint, indices in (
        ("a", range(a.solute)),
        ("b", new_b),
        ("a", range(a.solute, len(a.parm.atoms))),
    ):
        for i in indices:
            paired = None
            if endpoint == "a":
                original = a.parm.atoms[i]
                h = a_h[i]
                lam0 = i
                partner = to_b.get(i)
                role = "shared"
                if i in modified_a:
                    role = "a_softcore" if partner is None else "a_paired"
                    paired = b_h[partner] if partner is not None else None
                    lam1 = None
                elif i < a.solute:
                    lam1 = to_b[i]
                elif i in removed:
                    role = "a_coion"
                    lam1 = None
                else:
                    lam1 = bath_b
                    bath_b += 1
                source_a, source_b = i, partner
            else:
                original = b.parm.atoms[i]
                h = b_h[i]
                lam0 = None
                lam1 = i
                partner = matched.get(i)
                role = "b_softcore" if partner is None else "b_paired"
                paired = a_h[partner] if partner is not None else None
                source_a, source_b = partner, i
            require(h == len(rows), "混合拓扑索引顺序异常")
            residue = original.residue
            key = endpoint, residue.idx
            if key != current:
                current = key
                resnum += 1
            hybrid.add_atom(copy(original), residue.name, resnum)
            rows.append(
                dict(
                    hybrid_atom=h + 1,
                    hybrid_residue=resnum,
                    hybrid_resname=residue.name,
                    atom_name=original.name,
                    role=role,
                    paired_hybrid_atom=None if paired is None else paired + 1,
                    lambda0_atom=None if lam0 is None else lam0 + 1,
                    lambda1_atom=None if lam1 is None else lam1 + 1,
                    source_a_atom=None if source_a is None else source_a + 1,
                    source_b_atom=None if source_b is None else source_b + 1,
                    coordinate_source="B_local" if role == "b_softcore" else "A",
                )
            )
    _copy_terms(hybrid, a.parm, a_h)
    _copy_terms(hybrid, b.parm, b_h, modified_b)
    hybrid.coordinates = xyz
    hybrid.box = a.box.values
    parm = AmberParm.from_structure(hybrid)
    require(
        len(parm.atoms) == len(rows) and np.allclose(parm.coordinates, xyz, atol=1e-7, rtol=0),
        "合并后原子数、坐标或顺序变化",
    )
    return parm, rows


def compact(indices):
    blocks = []
    for _, group in itertools.groupby(enumerate(indices), lambda x: x[1] - x[0]):
        numbers = [value for _, value in group]
        blocks.append(f"{numbers[0]}-{numbers[-1]}" if len(numbers) > 1 else str(numbers[0]))
    require(blocks, "空的 TI 掩码")
    return "@" + ",".join(blocks)


def make_masks(parm, rows, plan):
    """逐个展开并验证掩码。去掉软核部分后，配对原子必须同序且坐标重合。"""
    require(len(parm.atoms) == len(rows), "映射表与原子数不匹配")
    for atom, row in zip(parm.atoms, rows, strict=True):
        require(
            (atom.idx + 1, atom.name, atom.residue.idx + 1, atom.residue.name)
            == (row["hybrid_atom"], row["atom_name"], row["hybrid_residue"], row["hybrid_resname"]),
            f"写出后原子或残基重排 {atom.idx + 1}",
        )
    groups = {}
    masks = {}
    for num, side in enumerate(("a", "b"), 1):
        groups[f"timask{num}"] = [r["hybrid_atom"] for r in rows if r["role"].startswith(side + "_")]
        groups[f"scmask{num}"] = [
            r["hybrid_atom"] for r in rows if r["role"] in (side + "_softcore", side + "_coion")
        ]
    for key, ids in groups.items():
        masks[key] = compact(ids)
        require(len(masks[key]) <= 256, f"{key} 超过 256 个字符，需拆分转换")
        expanded = [i + 1 for i, on in enumerate(AmberMask(parm, masks[key]).Selection()) if on]
        require(expanded == ids, f"AmberMask 展开不符 {key}")
    pairs = [[r["hybrid_atom"], r["paired_hybrid_atom"]] for r in rows if r["role"] == "a_paired"]
    ids_b = [r["hybrid_atom"] for r in rows if r["role"] == "b_paired"]
    require(pairs and [j for i, j in pairs] == ids_b, "两端非软核 TI 原子的配对顺序不一致")
    xyz = parm.coordinates
    for left, right in pairs:
        require(
            rows[right - 1]["paired_hybrid_atom"] == left
            and np.allclose(xyz[left - 1], xyz[right - 1], atol=1e-7, rtol=0),
            "对应 TI 原子坐标不重合",
        )
    return dict(
        masks,
        lambda0=plan.a.name,
        lambda1=plan.b.name,
        matched_pairs_1_based=pairs,
        atom_indices_1_based=groups,
    )
