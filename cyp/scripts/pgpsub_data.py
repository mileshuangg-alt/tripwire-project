"""P-gp substrate head (victim side): source table, hygiene reconciliation, review flags, overlap, split checks
(D072, Tripwire-CYP-017).

One endpoint (label key "PGPSUB"; 1 = P-gp substrate, 0 = non-substrate), one source: the Esposito et al. 2020
public dataset (J Chem Inf Model 60:4730, SI file si_002, public_dataset_human_pgp_1114_compounds.csv). No other
source is pooled. Labels come from the file's efflux ratio (ER): substrates have ER >= `er_substrate_min`,
non-substrates ER <= `er_nonsubstrate_max`; both limits are verified on the deposited rows, never applied to relabel.

Hygiene and split functions are the D055 ones from `sub_data`, reused unchanged: unparseable SMILES dropped; same
full InChIKey and same label collapsed; same full InChIKey and conflicting labels dropped together; identity for
grouping is the InChIKey connectivity block; groups are Bemis-Murcko scaffolds (no chirality); acyclic structures
are singleton groups; groups of at least `large_group_min` compounds go to development; the holdout is drawn from
small groups only. Nothing here reads a label to build a split.

Overlap checks use connectivity blocks only, from permitted structure manifests: SMILES columns of training pools,
the `compound_id` and `part` columns of other heads' `compounds.csv` (no labels), and the name and SMILES columns of
the candidate reference panel. No label column of any of them is read. Overlap is reported; this module never
drops or moves a compound because of it.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import sub_data as sd
import tdi_data as td

ENDPOINT = "PGPSUB"

STRUCTURE_COLUMNS = ("ik", "compound_id", "SMILES", "group", "in_pool", ENDPOINT, "name", "er")
FOLD_COLUMNS = sd.FOLD_COLUMNS
COMPOUND_COLUMNS = sd.COMPOUND_COLUMNS
FOLD_TABLE_COLUMNS = ("repetition", "fold", "n_compounds", "n_groups", "validation", "validation_pos",
                      "validation_neg", "train", "train_pos", "train_neg")

# Reference kinds for the overlap report. "protected" and "panel" matches need a decision before any use.
KIND_POOL = "training_pool"
KIND_MANIFEST_DEV = "manifest_development"
KIND_PROTECTED = "protected_sealed"
KIND_PANEL = "reference_panel"
KIND_RESERVED = "reserved_reference"           # independently supported candidate positives kept out of fit and holdout
KIND_TEST_STRUCTURES = "other_test_structures"  # a test set outside the protected list: reported, never purged
DECISION_KINDS = (KIND_PROTECTED, KIND_PANEL, KIND_RESERVED)
PURGE_KINDS = (KIND_PROTECTED, KIND_PANEL, KIND_RESERVED)   # an Esposito row in one of these is removed before the split


class PgpSubDataError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


# ------------------------------------------------------------------------------ source rows
def _float_or_none(text):
    text = (text or "").strip()
    if text == "":
        return None
    try:
        value = float(text)
    except ValueError as exc:
        raise PgpSubDataError(f"Efflux ratio {text!r} is not a number.") from exc
    if value != value or value in (float("inf"), float("-inf")):
        raise PgpSubDataError(f"Efflux ratio {text!r} is not finite.")
    return value


def read_esposito_rows(path, columns: dict, label_map: dict) -> list:
    """Rows of the Esposito CSV. `columns` maps id, smiles, label, er to header names; `label_map` maps the
    file's label text to 0 or 1. Unknown header names or label values stop the run."""
    need = ("id", "smiles", "label", "er")
    if not isinstance(columns, dict) or any(not columns.get(k) for k in need):
        raise PgpSubDataError("The config must name the id, smiles, label and er columns.")
    if not isinstance(label_map, dict) or not label_map or set(label_map.values()) != {0, 1}:
        raise PgpSubDataError("The config label_map must map the file's label values to 0 and 1.")
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = [columns[k] for k in need if columns[k] not in (reader.fieldnames or [])]
        if missing:
            raise PgpSubDataError(f"Source columns not found: {missing}; header is {reader.fieldnames}.")
        for row in reader:
            raw = row[columns["label"]].strip()
            if raw not in label_map:
                raise PgpSubDataError(f"Label {raw!r} is not in the config label_map.")
            rows.append({"name": row[columns["id"]].strip(), "SMILES": row[columns["smiles"]].strip(),
                         "label": int(label_map[raw]), "er": _float_or_none(row[columns["er"]]),
                         "source": "Esposito2020_si002"})
    return rows


def check_source(rows, expected_rows: int, er_substrate_min: float, er_nonsubstrate_max: float) -> dict:
    """Row count and ER-versus-label consistency of the deposited rows. Nothing is changed or dropped."""
    n_pos = sum(1 for r in rows if r["label"] == 1)
    no_er = [r["name"] for r in rows if r["er"] is None]
    sub_low = [(r["name"], r["er"]) for r in rows if r["label"] == 1 and r["er"] is not None and r["er"] < er_substrate_min]
    non_high = [(r["name"], r["er"]) for r in rows if r["label"] == 0 and r["er"] is not None and r["er"] > er_nonsubstrate_max]
    pos_er = [r["er"] for r in rows if r["label"] == 1 and r["er"] is not None]
    neg_er = [r["er"] for r in rows if r["label"] == 0 and r["er"] is not None]
    return {
        "n_rows": len(rows), "expected_rows": int(expected_rows), "rows_ok": len(rows) == int(expected_rows),
        "n_substrate": n_pos, "n_nonsubstrate": len(rows) - n_pos,
        "er_substrate_min": float(er_substrate_min), "er_nonsubstrate_max": float(er_nonsubstrate_max),
        "n_missing_er": len(no_er), "missing_er": no_er[:20],
        "substrates_below_min": sub_low, "nonsubstrates_above_max": non_high,
        "er_min_among_substrates": min(pos_er) if pos_er else None,
        "er_max_among_nonsubstrates": max(neg_er) if neg_er else None,
        "consistent": bool(len(rows) == int(expected_rows) and not no_er and not sub_low and not non_high),
    }


# --------------------------------------------------------------------------------- hygiene
def build_table(rows, info_fn=sd.structure_info):
    """(kept, drops_summary): one record per full InChIKey, via the D055 hygiene."""
    return sd.build_isoform_table(rows, info_fn)


def hygiene_detail(rows, info_fn=sd.structure_info) -> dict:
    """Names behind the hygiene counts, computed independently of `build_table` for reconciliation."""
    by_ik, unparseable = defaultdict(list), []
    for r in rows:
        info = info_fn(r["SMILES"])
        if info is None:
            unparseable.append(r["name"])
        else:
            by_ik[info["ik"]].append(r)
    collapsed, conflicts = [], []
    for ik in sorted(by_ik):
        group = by_ik[ik]
        if len({r["label"] for r in group}) > 1:
            conflicts.append({"ik": ik, "names": sorted(r["name"] for r in group),
                              "labels": [r["label"] for r in sorted(group, key=lambda x: x["name"])]})
        elif len(group) > 1:
            collapsed.append({"ik": ik, "names": sorted(r["name"] for r in group), "label": group[0]["label"]})
    return {"unparseable": sorted(unparseable), "collapsed": collapsed, "conflicts": conflicts,
            "n_collapsed_rows": sum(len(c["names"]) - 1 for c in collapsed),
            "n_conflict_rows": sum(len(c["names"]) for c in conflicts)}


def reconcile(expected: dict, source_rows: int, detail: dict, kept) -> list:
    """Discrepancies between the expected cleaning counts and the observed ones; an empty list reconciles."""
    pos = sum(r["label"] for r in kept)
    observed = {
        "source_rows": source_rows, "unparseable": len(detail["unparseable"]),
        "duplicates_collapsed": detail["n_collapsed_rows"], "conflict_rows": detail["n_conflict_rows"],
        "conflict_names": sorted(n for c in detail["conflicts"] for n in c["names"]),
        "kept": len(kept), "kept_substrates": pos, "kept_nonsubstrates": len(kept) - pos,
    }
    out = []
    for key, want in expected.items():
        have = observed.get(key, "<not computed>")
        if key == "conflict_names":
            want = sorted(want)
        if have != want:
            out.append(f"{key}: expected {want!r}, observed {have!r}")
    return out


def review_flags(rows, kept, review_ids, info_fn=sd.structure_info) -> list:
    """For each review id: the deposited rows and what hygiene did with them. Nothing is flipped or dropped."""
    kept_ik = {r["ik"]: r for r in kept}
    out = []
    for rid in review_ids:
        matches = [r for r in rows if r["name"] == rid]
        if not matches:
            out.append({"id": rid, "found": False})
            continue
        for r in matches:
            info = info_fn(r["SMILES"])
            status = "unparseable"
            if info is not None:
                status = "kept" if info["ik"] in kept_ik else "removed_by_hygiene"
                if status == "kept" and kept_ik[info["ik"]]["name"] != r["name"]:
                    status = f"collapsed_into:{kept_ik[info['ik']]['name']}"
            out.append({"id": rid, "found": True, "SMILES": r["SMILES"], "label": r["label"], "er": r["er"],
                        "ik": info["ik"] if info else None, "hygiene_status": status})
    return out


# ---------------------------------------------------------------------------- structures
def build_structures(kept, pool_ik14=frozenset()):
    """Return (structures, compounds) for the single endpoint. Same grouping rules as sd.build_union."""
    structures = []
    for rec in sorted(kept, key=lambda r: r["ik"]):
        structures.append({"ik": rec["ik"], "compound_id": rec["ik14"], "SMILES": rec["SMILES"],
                           "scaffold": rec["scaffold"], "name": rec["name"], "er": rec.get("er"),
                           "labels": {ENDPOINT: rec["label"]}})
    compounds = {}
    for st in structures:
        comp = compounds.setdefault(st["compound_id"], {"structures": [], "scaffolds": []})
        comp["structures"].append(st["ik"])
        comp["scaffolds"].append(st["scaffold"])
    for cid, comp in compounds.items():
        scaffold = sorted(comp.pop("scaffolds"))[0]
        comp["group"] = scaffold if scaffold != "" else f"acyclic:{cid}"
        comp["in_pool"] = 1 if cid in pool_ik14 else 0
    for st in structures:
        st["group"] = compounds[st["compound_id"]]["group"]
        st["in_pool"] = compounds[st["compound_id"]]["in_pool"]
    return structures, compounds


def structure_record(st) -> dict:
    return {"ik": st["ik"], "compound_id": st["compound_id"], "SMILES": st["SMILES"], "group": st["group"],
            "in_pool": st["in_pool"], ENDPOINT: st["labels"][ENDPOINT], "name": st["name"],
            "er": "" if st.get("er") is None else repr(float(st["er"]))}


def read_structures(path) -> list:
    out = []
    for row in td.read_csv_rows(path):
        if row[ENDPOINT] == "":
            raise PgpSubDataError("A structure row has no label.")
        out.append({"ik": row["ik"], "compound_id": row["compound_id"], "SMILES": row["SMILES"],
                    "group": row["group"], "in_pool": int(row["in_pool"]), "name": row["name"],
                    "er": None if row["er"] == "" else float(row["er"]),
                    "labels": {ENDPOINT: int(row[ENDPOINT])}})
    return out


# ------------------------------------------------------------------------- split verification
def verify_split(compounds, part_of: dict, folds_by_rep: dict, large_group_min: int, k: int) -> dict:
    """Structural checks of the split. Returns the violations (empty lists mean the check passed)."""
    group_parts, group_size = defaultdict(set), defaultdict(int)
    for cid, comp in compounds.items():
        group_parts[comp["group"]].add(part_of[cid])
        group_size[comp["group"]] += 1
    split_groups = sorted(g for g, parts in group_parts.items() if len(parts) > 1)
    large_in_holdout = sorted(g for g, n in group_size.items()
                              if n >= large_group_min and "holdout" in group_parts[g])
    dev_ids = {c for c, p in part_of.items() if p == "dev"}
    fold_violations = []
    for rep, assignment in sorted(folds_by_rep.items()):
        if set(assignment) != dev_ids:
            fold_violations.append(f"repetition {rep}: fold assignment does not cover exactly the development compounds")
            continue
        if not set(assignment.values()) <= set(range(1, k + 1)):
            fold_violations.append(f"repetition {rep}: fold index outside 1..{k}")
        group_folds = defaultdict(set)
        for cid, fold in assignment.items():
            group_folds[compounds[cid]["group"]].add(fold)
        broken = sorted(g for g, f in group_folds.items() if len(f) > 1)
        if broken:
            fold_violations.append(f"repetition {rep}: {len(broken)} groups span folds, e.g. {broken[:3]}")
    return {"groups_spanning_parts": split_groups, "large_groups_in_holdout": large_in_holdout,
            "fold_violations": fold_violations, "n_groups": len(group_parts),
            "n_large_groups": sum(1 for n in group_size.values() if n >= large_group_min),
            "n_groups_dev": sum(1 for p in group_parts.values() if "dev" in p),
            "n_groups_holdout": sum(1 for p in group_parts.values() if "holdout" in p)}


def class_counts(structures) -> dict:
    pos = sum(1 for s in structures if s["labels"][ENDPOINT] == 1)
    return {"n": len(structures), "substrates": pos, "nonsubstrates": len(structures) - pos}


def fold_table(structures, compounds, folds_by_rep: dict, k: int) -> list:
    """One row per (repetition, fold): validation and training class counts plus compound and group counts."""
    rows = []
    for rep, assignment in sorted(folds_by_rep.items()):
        for fold in range(1, k + 1):
            val = [s for s in structures if assignment.get(s["compound_id"]) == fold]
            trn = [s for s in structures if s["compound_id"] in assignment and assignment[s["compound_id"]] != fold]
            v, t = class_counts(val), class_counts(trn)
            ids = {s["compound_id"] for s in val}
            rows.append({"repetition": rep, "fold": fold, "n_compounds": len(ids),
                         "n_groups": len({compounds[c]["group"] for c in ids}),
                         "validation": v["n"], "validation_pos": v["substrates"], "validation_neg": v["nonsubstrates"],
                         "train": t["n"], "train_pos": t["substrates"], "train_neg": t["nonsubstrates"]})
    return rows


def class_support_failures(rows, holdout: dict) -> list:
    """Folds or the holdout that lack either class (these stop the split; the split is never altered)."""
    bad = [f"fold r{r['repetition']}f{r['fold']}: validation {r['validation_pos']}/{r['validation']} substrates, "
           f"training {r['train_pos']}/{r['train']}" for r in rows
           if r["validation_pos"] == 0 or r["validation_neg"] == 0 or r["train_pos"] == 0 or r["train_neg"] == 0]
    if holdout["substrates"] == 0 or holdout["nonsubstrates"] == 0:
        bad.append(f"holdout lacks a class: {holdout}")
    return bad


# -------------------------------------------------------------------------------- overlap
def blocks_from_smiles(smiles_iter, info_fn=sd.structure_info) -> dict:
    """{ik14: set(full InChIKey)} for the parseable SMILES, plus the count of unparseable ones under None."""
    out, bad = defaultdict(set), 0
    for smi in smiles_iter:
        info = info_fn(smi)
        if info is None:
            bad += 1
        else:
            out[info["ik14"]].add(info["ik"])
    return {"blocks": dict(out), "n_unparseable": bad}


def blocks_from_manifest(path) -> dict:
    """{ik14: part} from a `compounds.csv` (compound_id, group, part, ...). No label column exists in it."""
    out = {}
    for row in td.read_csv_rows(path):
        out[row["compound_id"]] = row["part"]
    return out


def make_reference(name: str, kind: str, blocks: dict, full: dict | None = None, labels_of: dict | None = None) -> dict:
    """blocks: set or dict of ik14; full: {ik14: set(full ik)} when stereo-exact comparison is possible;
    labels_of: {ik14: display name} for the panel."""
    if kind not in (KIND_POOL, KIND_MANIFEST_DEV, KIND_PROTECTED, KIND_PANEL, KIND_RESERVED, KIND_TEST_STRUCTURES):
        raise PgpSubDataError(f"Unknown reference kind {kind!r}.")
    return {"name": name, "kind": kind, "blocks": set(blocks), "full": full or {}, "display": labels_of or {}}


def overlap_report(structures, part_of: dict, references) -> dict:
    """Per reference: the new compounds (by part) whose connectivity block is in it, and the stereo-exact count.
    Report only: no compound is moved or removed."""
    by_cid = defaultdict(set)
    for st in structures:
        by_cid[st["compound_id"]].add(st["ik"])
    out, matched_any = {}, defaultdict(list)
    for ref in references:
        hits = sorted(c for c in by_cid if c in ref["blocks"])
        exact = sorted(c for c in hits if ref["full"] and by_cid[c] & ref["full"].get(c, set()))
        parts = defaultdict(int)
        for c in hits:
            parts[part_of[c]] += 1
        out[ref["name"]] = {"kind": ref["kind"], "n_reference_blocks": len(ref["blocks"]),
                            "n_new_compounds_overlapping": len(hits),
                            "by_part": {p: parts.get(p, 0) for p in ("dev", "holdout")},
                            "n_stereo_exact": len(exact) if ref["full"] else None,
                            "matched_display": sorted({ref["display"][c] for c in hits if c in ref["display"]})}
        for c in hits:
            matched_any[c].append(ref["name"])
    decision = {n: v["n_new_compounds_overlapping"] for n, v in out.items()
                if v["kind"] in DECISION_KINDS and v["n_new_compounds_overlapping"] > 0}
    return {"references": out, "decision_required": bool(decision), "decision_required_for": decision,
            "handling": "report only; no compound moved, dropped or relabeled", "by_compound": dict(matched_any)}


# ------------------------------------------------------------------- candidate substrate list
def read_candidate_list(path) -> list:
    """The supplied drug list (drug_name, smiles, label, label_basis, contested_notes columns). Its label column
    is a substrate-negative control label for P-gp INHIBITION, not a substrate-model label; it is recorded and
    never used as one."""
    rows = []
    for r in td.read_csv_rows(path):
        rows.append({"drug": r["drug_name"], "SMILES": r["smiles"], "inhibition_control_label": r["label"],
                     "contested": (r.get("contested_notes") or "").strip() != ""})
    return rows


def inspect_candidates(candidates, structures, part_of: dict, info_fn=sd.structure_info) -> dict:
    """Where each candidate positive sits against the clean Esposito set. A candidate in the sealed holdout is
    reported as such with no label read; a development match shows the Esposito label. Nothing is added."""
    by_cid = {}
    for st in structures:
        by_cid.setdefault(st["compound_id"], st)
    rows, tally = [], defaultdict(int)
    for c in candidates:
        info = info_fn(c["SMILES"])
        if info is None:
            status, label = "unparseable", None
        elif info["ik14"] not in by_cid:
            status, label = "absent_from_esposito_clean_set", None
        elif part_of[info["ik14"]] == "holdout":
            status, label = "in_sealed_holdout_label_not_read", None
        else:
            label = by_cid[info["ik14"]]["labels"][ENDPOINT]
            status = "in_dev_esposito_substrate" if label == 1 else "in_dev_esposito_nonsubstrate_conflict"
        tally[status] += 1
        rows.append({"drug": c["drug"], "status": status, "esposito_label_dev_only": label,
                     "contested": c["contested"]})
    return {"n": len(candidates), "tally": dict(tally), "rows": rows,
            "use": "inspection only; not added to any training or evaluation set"}


# ------------------------------------------------------------------ purge and reference check
def _label_counts(rows) -> dict:
    n_pos = sum(int(r["label"]) for r in rows)
    return {"n": len(rows), "substrates": n_pos, "nonsubstrates": len(rows) - n_pos}


def purge_by_blocks(kept, references) -> tuple:
    """Remove every kept row whose connectivity block is in a protected, panel or reserved reference.

    Returns (remaining, report). Per source: unique blocks and rows (a block shared by several sources is counted
    under each); the union counts every block once. Pool and development-manifest matches are never purged."""
    refs = [r for r in references if r["kind"] in PURGE_KINDS]
    rows_by_block = defaultdict(list)
    for r in kept:
        rows_by_block[r["ik14"]].append(r)
    per_source, union = {}, defaultdict(list)
    for ref in refs:
        hits = sorted(b for b in rows_by_block if b in ref["blocks"])
        rows = [r for b in hits for r in rows_by_block[b]]
        per_source[ref["name"]] = {"kind": ref["kind"], "unique_blocks": len(hits), **_label_counts(rows)}
        for b in hits:
            union[b].append(ref["name"])
    removed = [r for b in sorted(union) for r in rows_by_block[b]]
    remaining = [r for r in kept if r["ik14"] not in union]
    detail = [{"block": b, "sources": ";".join(union[b]),
               "esposito_ids": ";".join(sorted(r["name"] for r in rows_by_block[b])),
               **{k: v for k, v in _label_counts(rows_by_block[b]).items()}} for b in sorted(union)]
    sum_blocks = sum(v["unique_blocks"] for v in per_source.values())
    report = {"rule": "rows matching a protected sealed partition, a protected structure file, the reference panel or "
                      "a reserved reference compound are removed before the split; pool and development-manifest "
                      "matches are reported, never purged",
              "before": _label_counts(kept), "after": _label_counts(remaining),
              "union_unique_blocks": len(union), "rows_removed": _label_counts(removed),
              "sum_of_per_source_blocks": sum_blocks, "shared_blocks_counted_once": sum_blocks - len(union),
              "per_source": per_source, "n_purged_sources": len(refs)}
    return remaining, {"summary": report, "detail": detail}


EVIDENCE_TIERS = ("headline", "secondary", "not_supported", "unverified")


def read_candidate_evidence(path, candidates) -> dict:
    """{drug: row} from the verified-evidence table; every candidate must be present with a known tier."""
    rows = {r["drug_name"]: r for r in td.read_csv_rows(path)}
    missing = [c["drug"] for c in candidates if c["drug"] not in rows]
    bad = sorted({r["tier"] for r in rows.values()} - set(EVIDENCE_TIERS))
    if missing or bad:
        raise PgpSubDataError(f"Evidence table: missing drugs {missing}; unknown tiers {bad}.")
    return rows


def reserved_candidate_blocks(candidates, evidence, info_fn=sd.structure_info) -> tuple:
    """Blocks of the candidates whose evidence tier is 'headline' (a checked source states P-gp substrate status
    without hedging). Returns ({ik14: {full ik}}, {ik14: drug})."""
    blocks, display = {}, {}
    for c in candidates:
        if evidence[c["drug"]]["tier"] != "headline":
            continue
        info = info_fn(c["SMILES"])
        if info is None:
            continue
        blocks.setdefault(info["ik14"], set()).add(info["ik"])
        display[info["ik14"]] = c["drug"]
    return blocks, display


def reference_check_set(candidates, kept, evidence, info_fn=sd.structure_info) -> dict:
    """Where each candidate sits against the cleaned Esposito table before the purge.

    Headline-tier candidates found in Esposito are reserved (they leave fit and holdout). Where Esposito's label
    disagrees, the drug is reported under `disagreements`, kept out of the headline positive panel and never
    relabeled. Other tiers are not used for the reference check and, if present in Esposito, their Esposito label
    is not printed. Nothing is added to any set."""
    by_block = {r["ik14"]: r for r in kept}
    rows, tally = [], defaultdict(int)
    for c in candidates:
        info = info_fn(c["SMILES"])
        tier = evidence[c["drug"]]["tier"]
        label = None
        if info is None:
            status = "unparseable"
        elif tier != "headline":
            status = (f"{tier}_not_used_present_in_esposito_label_not_printed" if info["ik14"] in by_block
                      else f"{tier}_not_used_absent_from_esposito")
        elif info["ik14"] in by_block:
            label = by_block[info["ik14"]]["label"]
            status = ("headline_reserved_esposito_agrees" if label == 1 else "headline_reserved_esposito_disagrees")
        else:
            status = "headline_outside_esposito"
        tally[status] += 1
        rows.append({"drug": c["drug"], "tier": tier, "status": status, "esposito_label": label})
    panel = [r["drug"] for r in rows if r["status"] in ("headline_outside_esposito", "headline_reserved_esposito_agrees")]
    disagreements = [r["drug"] for r in rows if r["status"] == "headline_reserved_esposito_disagrees"]
    return {"n": len(candidates), "tally": dict(tally), "rows": rows, "headline_positive_panel": panel,
            "disagreements_reported_separately": disagreements,
            "use": "reference check only; the list's inhibition-control label is not a substrate label; nothing "
                   "is added to training or evaluation"}
