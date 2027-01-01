"""第 10 步第一道确认。每条转换、每支一行，所有突变共同选一个候选。
候选明细只读，手填 manual_candidate（可选）、confirmed、note。BLOCK 永远不可放行。
"""

import json

from fep_common import require

from .config import FIELDS as CONFIG
from .ion_review import Tables, fingerprint, key
from .water_review import CONTEXT, context

TABLE = "sidechain_review.csv"
DETAILS = "sidechain_candidates.csv"
EDITABLE = ("manual_candidate", "confirmed", "note")
FIELDS = (
    *CONTEXT,
    "original_status",
    "original_worst",
    "suggested_candidate",
    "suggested_status",
    "method",
    "frame",
    "support",
    "offset",
    "neighbors",
    "max_lj_kcal",
    "candidates",
    *EDITABLE,
    "decision_id",
)
CANDIDATE_FIELDS = (
    *CONTEXT,
    "candidate",
    "method",
    "frame",
    "support",
    "offset",
    "neighbors",
    "status",
    "max_lj_kcal",
    "worst",
    "torsions_deg",
    "hits",
    "geometry_sha256",
    "source_id",
)


# 旧版把整个第 10 步脚本目录混入侧链指纹。仅复现 271d6df 的旧格式，
# 不信任 CSV 自报的来源，不读取 Git，不替换端点、轨迹、参数或构象筛选算法的摘要。
_V1 = {
    "build.py": "34febe4ced29fa109b01d396b244907dcba408b2ab12dff8b2940d072c8efe57",
    "cli.py": "101daee008843a525a95be5339ad11e37c05eb445f8a941c906a47f505ce76de",
    "config.py": "068149636fcf0e0add4b124b8531133f1cd2e0b3cf8674ed6e8bca29817e889b",
    "ion_pairs.py": "3f3731e2653cda40f1de7433818fcef5c29f0f155c95d5464c3d4d0264990205",
    "ion_review.py": "56e02ebeab6d39acd092b565b023f97772de47c719a70347316110ddd9d68ebf",
    "plan.py": "b94489877f20f7cabff5060911ebd0827627a9626b91b1f611b45314f2549f72",
    "records.py": "322bb9ac650b4bc144aef89719632426ad0daf97b990219677d65275c6e1460a",
    "sidechain_review.py": "3c5bac33005ad13ac2b7507564d14e861f0a9306d57e202ae2c71e25bbff9060",
    "water_history.py": "dfc6bf56cb98ff8432ef3e6db13f89baf80e88a5921fa40113dda1ce4ee4e73b",
    "water_review.py": "4266557167a361cb4fde96374f211cf7f813251d2ff771502fe7212afecd8289",
    "build_hybrid.py": "17d7186ea45039794a62ec306af74c82897b1c3bdd68ef5c25417e84a78eb561",
}
_NON_SIDE = {
    "assembly.py",
    "cli.py",
    "config.py",
    "ion_review.py",
    "records.py",
    "single_point.py",
    "water_contacts.py",
    "water_history.py",
    "water_review.py",
    "water_sites.py",
}


def _inputs(inputs, legacy):
    out = {}
    for path, digest in inputs.items():
        name = path.rsplit("/", 1)[-1]
        module = path.startswith("hybrid_topology/")
        launcher = path.endswith("/10_hybrid_topology/build_hybrid.py")
        if module and name.startswith("solvent_"):
            continue
        if legacy and (module or launcher):
            digest = _V1.get(name, digest)
        elif not legacy and (launcher or (module and name in _NON_SIDE)):
            continue
        out[path] = digest
    return out


def source_id(expected, previous=None):
    fields = CONFIG["sidechain"] | {
        "pair_beta_carbon",
        "bond_review_angstrom",
        "hard_hydrogen_A",
        "clash_review_angstrom",
    }

    def make(legacy):
        return fingerprint(
            [
                expected["batch"],
                expected["edge"],
                expected["task"],
                _inputs(expected["inputs"], legacy),
                {k: expected["settings"][k] for k in fields},
            ]
        )

    current = make(False)
    if previous and previous != current and previous == make(True):
        return previous
    return current


def evidence(plan, source, items):
    rows = []
    for i, item in enumerate(items):
        method = (
            "NEIGHBORS"
            if item["neighbors"]
            else "CHI1"
            if item["offset"]
            else "NPT"
            if item["frame"]
            else "END"
        )
        worst = max(
            item["hits"],
            key=lambda x: (x["severity"] == "BLOCK", x.get("lj_kcal", 0)),
            default=None,
        )
        row = dict(
            context(plan),
            **item,
            source_id=source,
            candidate=f"C{i:03d}",
            method=method,
            worst=(
                f"{worst['endpoint']} {worst['pair']} {worst['distance_A']} A {worst['cause']}"
                if worst
                else ""
            ),
        )
        for k in ("offset", "neighbors", "torsions_deg", "hits"):
            row[k] = json.dumps(
                row[k], sort_keys=True, allow_nan=False, separators=(",", ":"), ensure_ascii=False
            )
        rows.append({k: str(row[k]) for k in CANDIDATE_FIELDS})
    return rows


def _selection(row):
    return dict(
        frame=int(row["frame"]),
        support=int(row["support"]),
        max_lj_kcal=float(row["max_lj_kcal"]),
        status=row["status"],
        geometry_sha256=row["geometry_sha256"],
        **{k: json.loads(row[k]) for k in ("offset", "neighbors", "torsions_deg", "hits")},
    )


def suggestions(details):
    require(details and details[0]["method"] == "END", "缺少原始侧链投影")
    base = details[0]
    for i, item in enumerate(details):
        record = _selection(item)
        hits = record["hits"]
        require(
            item["candidate"] == f"C{i:03d}"
            and all(item[k] == base[k] for k in (*CONTEXT, "source_id"))
            and isinstance(hits, list)
            and all(h["severity"] in ("REVIEW", "BLOCK") for h in hits)
            and item["status"]
            == (
                "BLOCK"
                if any(h["severity"] == "BLOCK" for h in hits)
                else "REVIEW"
                if hits
                else "PASS"
            ),
            "侧链明细编号、来源或冲突状态不一致",
        )
    # 生成顺序固定。按安全等级、原投影、真实簇占比、微调、邻居依次考察。
    pick = next((r for status in ("PASS", "REVIEW") for r in details if r["status"] == status), {})
    row = {k: base[k] for k in CONTEXT}
    row.update(
        original_status=base["status"],
        original_worst=base["worst"],
        suggested_candidate=pick.get("candidate", ""),
        suggested_status=pick.get("status", "NO_VALID_SET"),
        candidates=str(len(details)),
        manual_candidate="",
        confirmed="PENDING",
        note="",
    )
    for k in ("method", "frame", "support", "offset", "neighbors", "max_lj_kcal"):
        row[k] = pick.get(k, "")
    row["decision_id"] = fingerprint([details, row])
    return [row]


class Review(Tables):
    label, table, detail = "侧链", TABLE, DETAILS
    fields, candidate_fields, editable = FIELDS, CANDIDATE_FIELDS, EDITABLE
    numbers = frozenset({"delta_charge_e", "frame", "support", "max_lj_kcal", "candidates"})
    suggest, context = staticmethod(suggestions), staticmethod(context)

    def source(self, plan, expected):
        previous = self.details.get(key(plan))
        return source_id(expected, previous[0]["source_id"] if previous else None)

    def approved(self, plan, source_id):
        task = key(plan)
        details = self.existing(plan, source_id)
        require(details, f"{task} 侧链候选缺失或已过期，请先 --suggest-sidechains")
        (row,) = self.rows[task]
        require(row["confirmed"].strip().upper() == "YES", f"{task} 未在 {TABLE} 确认侧链")
        choice = row["manual_candidate"].strip() or row["suggested_candidate"]
        picked = next((r for r in details if r["candidate"] == choice), None)
        require(
            picked and picked["status"] in ("PASS", "REVIEW"),
            f"{task} 无可用候选或选择了 BLOCK，禁止继续",
        )
        note = row["note"].strip()
        if (
            picked["status"] == "REVIEW"
            or choice != row["suggested_candidate"]
            or picked["method"] in {"CHI1", "NEIGHBORS"}
        ):
            require(note, f"{task} 请在 note 填写非默认选择、微调或残余风险的复核理由")
        return dict(
            source_id=source_id,
            decision_id=row["decision_id"],
            candidate=choice,
            method=picked["method"],
            selection=_selection(picked),
        )
