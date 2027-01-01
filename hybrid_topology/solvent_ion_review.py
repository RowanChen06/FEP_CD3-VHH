"""普通离子复核表。逐支确认 CLEAR 或逐颗决定 MOVE/KEEP。受保护离子禁止挪动。
手工只填 manual_action、manual_site、confirmed、note，固定证据、候选与来源不可编辑。
"""

import json
import math

from fep_common import require

from .config import FIELDS as CONFIG
from .ion_review import Tables, fingerprint, key
from .water_review import CONTEXT, context

TABLE = "solvent_ion_review.csv"
DETAILS = "solvent_ion_candidates.csv"
EDITABLE = ("manual_action", "manual_site", "confirmed", "note")
OVERVIEW = (
    *CONTEXT,
    "atom",
    "species",
    "severity",
    "closest_contact",
    "distance_A",
    "max_lj_kcal",
    "protected",
)
HISTORY = (
    "frames",
    "first_ps",
    "last_ps",
    "resident",
    "resident_ps",
    "occupied",
    "occupied_ps",
    "protein_fraction",
    "partner_fraction",
    "partner_atom",
    "partner_span_ps",
    "span_atom",
    "ligands",
    "stable_partners",
    "pair_fraction",
    "pair_span_ps",
)
FIELDS = (
    *OVERVIEW,
    "suggested_action",
    "suggested_site",
    "site_count",
    *EDITABLE,
    "candidate_xyz_A",
    *HISTORY,
    "decision_id",
)
CANDIDATE_FIELDS = (*OVERVIEW, *HISTORY, "contacts", "sites", "source_id")


def source_id(expected):
    fields = CONFIG["solvent_ion"] | CONFIG["ion_pair"] | {"charge_tolerance_e"}
    return fingerprint(
        [
            expected["batch"],
            expected["edge"],
            expected["task"],
            expected["inputs"],
            expected["sidechain_review"],
            {k: expected["settings"][k] for k in fields},
        ]
    )


def evidence(plan, source, groups, sites, history):
    rows = []
    for n, hits in groups.items() if groups else [(None, [])]:
        row = dict(context(plan), source_id=source, severity="CLEAR")
        if hits:
            hit = min(hits, key=lambda x: x["distance_A"])
            row.update(
                atom=n,
                species=hit["species"],
                severity=hits[0]["severity"],
                closest_contact=f"{hit['endpoint']}:{hit['resname']}{hit['residue']}.{hit['atom_name']}",
                distance_A=hit["distance_A"],
                max_lj_kcal=max(c["lj_kcal"] for c in hits),
                **history[n],
            )
        for name, values in (("contacts", hits), ("sites", sites.get(n, []))):
            row[name] = json.dumps(values, sort_keys=True, allow_nan=False, separators=(",", ":"))
        rows.append({k: str(row.get(k, "")) for k in CANDIDATE_FIELDS})
    return rows


def suggestions(details):
    require(
        details and len({r["atom"] for r in details}) == len(details), "普通离子明细为空或原子重复"
    )
    batch = fingerprint(details)
    numbers = []
    rows = []
    for item in details:
        require(
            all(item[k] == details[0][k] for k in (*CONTEXT, "source_id")),
            "普通离子明细的支路或来源不一致",
        )
        hits = json.loads(item["contacts"])
        sites = json.loads(item["sites"])
        require(isinstance(hits, list) and isinstance(sites, list), "普通离子候选格式异常")
        if item["severity"] == "CLEAR":
            require(
                len(details) == 1
                and not hits
                and not sites
                and not any(item[k] for k in (*HISTORY, "atom", "species", "protected")),
                "普通离子 CLEAR 与明细矛盾",
            )
            action = "CLEAR"
        else:
            n = int(item["atom"])
            numbers.append(n)
            require(
                n > 0
                and hits
                and item["species"] in {"Na+", "Cl-"}
                and int(item["frames"]) >= 2
                and float(item["last_ps"]) > float(item["first_ps"])
                and all(
                    c["ion"] == n
                    and c["species"] == item["species"]
                    and c["severity"] in {"BLOCK", "REVIEW"}
                    for c in hits
                )
                and item["severity"] == min(c["severity"] for c in hits),
                "普通离子编号、轨迹或冲突等级与明细不符",
            )
            for site in sites:
                point = site["xyz_A"]
                require(
                    len(point) == 3
                    and all(type(x) in (int, float) and math.isfinite(x) for x in point)
                    and int(site["waters"]) >= int(site["oriented"]) > 0,
                    "普通离子候选坐标或水合数无效",
                )
            require(not sites or not item["protected"], "受保护离子不得推荐体相位置")
            if item["protected"]:
                action = "HOLD" if item["severity"] == "BLOCK" else "KEEP"
            else:
                action = "MOVE" if sites else "NO_SITE"
        row = {k: item[k] for k in (*OVERVIEW, *HISTORY)}
        row.update(
            suggested_action=action,
            suggested_site="1" if sites else "",
            site_count=str(len(sites)),
            manual_action="",
            manual_site="",
            confirmed="PENDING",
            note="",
            candidate_xyz_A=" | ".join(
                f"{i} (" + ", ".join(f"{v:.3f}" for v in s["xyz_A"]) + ")"
                for i, s in enumerate(sites, 1)
            ),
        )
        row["decision_id"] = fingerprint([batch, row])
        rows.append(row)
    require(numbers == sorted(set(numbers)), "普通离子编号顺序或唯一性异常")
    return rows


class Review(Tables):
    label, table, detail = "普通离子", TABLE, DETAILS
    fields, candidate_fields, editable = FIELDS, CANDIDATE_FIELDS, EDITABLE
    numbers = set(HISTORY) - {"ligands", "stable_partners"} | {
        "atom",
        "delta_charge_e",
        "distance_A",
        "max_lj_kcal",
        "site_count",
        "suggested_site",
    }
    suggest, context = staticmethod(suggestions), staticmethod(context)

    def approved(self, plan, source_id):
        task = key(plan)
        details = self.existing(plan, source_id)
        require(details, f"{task} 普通离子建议缺失或已过期，请先 --suggest-solvent-ions")
        result = dict(source_id=source_id, clearance="", decisions=[])
        for row, item in zip(self.rows[task], details, strict=True):
            who = f"{task} 普通离子 {row['atom'] or 'CLEAR'}"
            require(row["confirmed"].strip().upper() == "YES", f"{who} 未确认，请在 {TABLE} 填 YES")
            manual = row["manual_action"].strip().upper()
            site = row["manual_site"].strip()
            if row["severity"] == "CLEAR":
                require(manual in ("", "CLEAR") and not site, f"{who} 无需指定去向")
                result["clearance"] = row["decision_id"]
                continue
            require(row["note"].strip(), f"{who} 请记录复核理由")
            action = manual or row["suggested_action"]
            choice = destination = None
            if action == "MOVE":
                require(not row["protected"], f"{who} 疑似稳定配位，禁止移动")
                raw = site or row["suggested_site"]
                options = json.loads(item["sites"])
                require(
                    raw.isascii() and raw.isdecimal() and 1 <= int(raw) <= len(options),
                    f"{who} 请选本行候选位置",
                )
                choice = int(raw)
                destination = options[choice - 1]
            else:
                require(
                    manual == "KEEP" and row["severity"] == "REVIEW" and not site,
                    f"{who} 仅可明确保留 REVIEW，BLOCK、HOLD 或无有效位置不能放行",
                )
            result["decisions"].append(
                dict(
                    atom=int(item["atom"]),
                    species=item["species"],
                    action=action,
                    site=choice,
                    destination=destination,
                    severity=item["severity"],
                    protected=item["protected"],
                    decision_id=row["decision_id"],
                    contact_id=fingerprint(json.loads(item["contacts"])),
                )
            )
        return result
