"""水分子建议与人工决定。每条转换、每支、每颗冲突水各占一行，无冲突也需确认 CLEAR。

只编辑 manual_action、manual_site、confirmed、note。普通水可以接受推荐位置。
受保护水必须明确决定并写理由。BLOCK 不允许 KEEP，HOLD 永不放行。
"""

import json

from fep_common import require

from .config import FIELDS as CONFIG
from .ion_review import KEY, Tables, fingerprint, key

TABLE = "water_review.csv"
DETAILS = "water_candidates.csv"
CONTEXT = (*KEY, "step_from", "step_to", "mutations", "delta_charge_e")
EDITABLE = ("manual_action", "manual_site", "confirmed", "note")
OVERVIEW = (
    *CONTEXT,
    "water_count",
    "oxygen",
    "water_residue",
    "severity",
    "closest_contact",
    "distance_A",
    "max_lj_kcal",
    "protected",
)
HISTORY = (
    "last",
    "frames",
    "resident",
    "occupied",
    "hbond",
    "water_bridge",
    "interface_bridge",
    "ion_shell",
    "site_bridge",
)
SUMMARY = (*OVERVIEW, *HISTORY)
FIELDS = (
    *OVERVIEW,
    "suggested_action",
    "suggested_site",
    "site_count",
    *EDITABLE,
    "candidate_oxygen_A",
    *HISTORY,
    "decision_id",
)
CANDIDATE_FIELDS = (*SUMMARY, "contacts", "sites_O_H1_H2_A", "source_id")
NUMBERS = set(SUMMARY + ("suggested_site", "site_count")) - {
    *CONTEXT,
    "severity",
    "closest_contact",
    "protected",
    "last",
}


def context(plan):
    return {k: str(v) for k, v in plan.identity.items()}


def source_id(expected):
    keys = CONFIG["water"] | {
        "pair_beta_carbon",
        "charge_tolerance_e",
        "clash_review_angstrom",
        "tail_ps",
        "min_frames",
    }
    return fingerprint(
        [
            expected["edge"],
            expected["task"],
            expected["inputs"],
            expected["sidechain_review"],
            expected.get("solvent_ion_review"),
            {k: expected["settings"][k] for k in keys},
        ]
    )


def evidence(plan, source, count, groups, sites, history, last=None):
    rows = []
    for oxygen, contacts in groups.items() if groups else [(None, [])]:
        row = dict(context(plan), water_count=count, source_id=source, severity="CLEAR")
        if contacts:
            hit = min(contacts, key=lambda c: c["distance_A"])
            row.update(
                oxygen=oxygen,
                water_residue=hit["water_residue"],
                severity="BLOCK" if any(c["severity"] == "BLOCK" for c in contacts) else "REVIEW",
                closest_contact=(
                    f"{hit['endpoint']}:{hit['resname']}{hit['residue']}."
                    f"{hit['atom_name']}–{hit['water_name']}"
                ),
                distance_A=hit["distance_A"],
                max_lj_kcal=max((r["lj_kcal"] for r in contacts if r["lj_kcal"] != ""), default=""),
                **(history.result(oxygen, last[oxygen]) if last else history.result(oxygen)),
            )
        for field, data in (("contacts", contacts), ("sites_O_H1_H2_A", sites.get(oxygen, []))):
            row[field] = json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":"))
        rows.append({k: str(row.get(k, "")) for k in CANDIDATE_FIELDS})
    return rows


def suggestions(details):
    require(
        details and len({r["oxygen"] for r in details}) == len(details), "冲突水编号重复或明细为空"
    )
    batch = fingerprint(details)
    rows = []
    for item in details:
        require(
            all(item[k] == details[0][k] for k in (*CONTEXT, "water_count", "source_id"))
            and int(item["water_count"]) > 0,
            "水分子明细的来源或水数不一致",
        )
        sites = json.loads(item["sites_O_H1_H2_A"])
        hits = json.loads(item["contacts"])
        require(isinstance(sites, list) and isinstance(hits, list), "水分子明细格式错误")
        if item["severity"] == "CLEAR":
            require(
                len(details) == 1 and not item["oxygen"] and not hits and not sites,
                "无重叠记录与明细矛盾",
            )
            action = "CLEAR"
        else:
            require(
                hits
                and item["severity"] in {"BLOCK", "REVIEW"}
                and int(item["oxygen"]) > 0
                and int(item["frames"]) > 0
                and all(str(c["oxygen"]) == item["oxygen"] for c in hits),
                "水分子编号、严重度或轨迹证据无效",
            )
            action = "MOVE" if sites else "NO_SITE"
        row = {k: item[k] for k in SUMMARY}
        row.update(
            suggested_action=action,
            suggested_site="1" if sites else "",
            site_count=str(len(sites)),
            candidate_oxygen_A=" | ".join(
                f"{i} ({xyz[0][0]:.3f}, {xyz[0][1]:.3f}, {xyz[0][2]:.3f})"
                for i, xyz in enumerate(sites, 1)
            ),
            manual_action="",
            manual_site="",
            confirmed="PENDING",
            note="",
        )
        row["decision_id"] = fingerprint([batch, row])
        rows.append(row)
    return rows


class Review(Tables):
    label, table, detail = "水分子", TABLE, DETAILS
    fields, candidate_fields, editable, numbers = FIELDS, CANDIDATE_FIELDS, EDITABLE, NUMBERS
    suggest, context = staticmethod(suggestions), staticmethod(context)

    def approved(self, plan, source_id):
        task = key(plan)
        details = self.existing(plan, source_id)
        require(details, f"{task} 移水建议缺失或输入已过期，请先 --suggest")
        result = dict(
            count=int(details[0]["water_count"]), clearance="", decisions=[], source_id=source_id
        )
        for row, item in zip(self.rows[task], details, strict=True):
            who = f"{task} 水氧 {row['oxygen'] or 'CLEAR'}"
            manual = row["manual_action"].strip().upper()
            site = row["manual_site"].strip()
            note = row["note"].strip()
            require(row["confirmed"].strip().upper() == "YES", f"{who} 未确认，请在 {TABLE} 填 YES")
            if row["severity"] == "CLEAR":
                require(manual in ("", "CLEAR") and not site, f"{who} 无需指定移水")
                result["clearance"] = row["decision_id"]
                continue
            action = manual or row["suggested_action"]
            require(action in ("MOVE", "KEEP"), f"{who} 仍为 {action}，请复核可用水位")
            if row["protected"]:
                require(manual and note, f"{who} 可能是结构水或配位水，需明确填写处理方式和理由")
            choice, xyz = None, None
            if action == "MOVE":
                raw = site or row["suggested_site"]
                sites = json.loads(item["sites_O_H1_H2_A"])
                require(
                    raw.isascii() and raw.isdecimal() and 1 <= int(raw) <= len(sites),
                    f"{who} 所选位置不在本水分子的候选中",
                )
                choice = int(raw)
                xyz = sites[choice - 1]
            else:
                require(
                    row["severity"] == "REVIEW" and not site and note,
                    f"{who} 仅可注明理由保留 REVIEW 水，不得保留 BLOCK 或填写位置",
                )
            result["decisions"].append(
                dict(
                    oxygen=int(row["oxygen"]),
                    action=action,
                    site=choice,
                    destination=xyz,
                    severity=row["severity"],
                    protected=row["protected"],
                    decision_id=row["decision_id"],
                    contact_id=fingerprint(json.loads(item["contacts"])),
                )
            )
        return result
