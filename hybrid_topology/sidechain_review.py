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


def source_id(expected):
    fields = CONFIG["sidechain"] | {
        "pair_beta_carbon",
        "bond_review_angstrom",
        "hard_hydrogen_A",
        "clash_review_angstrom",
    }
    return fingerprint(
        [
            expected["batch"],
            expected["edge"],
            expected["task"],
            expected["inputs"],
            {k: expected["settings"][k] for k in fields},
        ]
    )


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
