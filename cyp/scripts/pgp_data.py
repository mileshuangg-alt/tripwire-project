"""P-glycoprotein inhibition head: source table, split, threshold rule (D056, Tripwire-CYP-015).

One endpoint (label key "PGP"), one canonical source (TDC Pgp_Broccatelli, tab-delimited Drug_ID, Drug, Y).
The structure-level hygiene and the split functions are the D055 ones from `sub_data`, reused unchanged:
unparseable SMILES dropped; same full InChIKey and same label collapsed; same full InChIKey and
conflicting labels dropped together; identity for grouping is the InChIKey connectivity block; groups are
Bemis-Murcko scaffolds (no chirality), acyclic structures are singleton groups, groups of at least
`large_group_min` compounds go to development, and nothing here reads a label to build a split.

The threshold rule (D056 section 6) is a pure function of development out-of-fold scores: the lowest
score threshold whose pooled precision on the inhibitor call is at least the target; recall is reported;
if recall falls below the floor the function reports an escalation and never relaxes the rule.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import numpy as np

import sub_data as sd
import tdi_data as td

ENDPOINT = "PGP"

STRUCTURE_COLUMNS = ("ik", "compound_id", "SMILES", "group", "in_pool", ENDPOINT, "name")
FOLD_COLUMNS = sd.FOLD_COLUMNS
COMPOUND_COLUMNS = sd.COMPOUND_COLUMNS


class PgpDataError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


def read_pgp_rows(path) -> list:
    """TDC Pgp_Broccatelli table (tab-delimited: Drug_ID, Drug, Y); the label must be 0 or 1."""
    rows = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            label = int(row["Y"])
            if label not in (0, 1):
                raise PgpDataError(f"Label {row['Y']!r} is not 0 or 1.")
            rows.append({"name": row["Drug_ID"], "SMILES": row["Drug"], "label": label,
                         "source": "TDC_Pgp_Broccatelli"})
    return rows


def build_table(rows, info_fn=sd.structure_info):
    """(kept, drops_summary): one record per full InChIKey, via the D055 hygiene."""
    return sd.build_isoform_table(rows, info_fn)


def build_structures(kept, pool_ik14=frozenset()):
    """Return (structures, compounds) for the single endpoint. Same grouping rules as sd.build_union."""
    structures = []
    for rec in sorted(kept, key=lambda r: r["ik"]):
        structures.append({"ik": rec["ik"], "compound_id": rec["ik14"], "SMILES": rec["SMILES"],
                           "scaffold": rec["scaffold"], "name": rec["name"],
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
            "in_pool": st["in_pool"], ENDPOINT: st["labels"][ENDPOINT], "name": st["name"]}


def read_structures(path) -> list:
    out = []
    for row in td.read_csv_rows(path):
        if row[ENDPOINT] == "":
            raise PgpDataError("A structure row has no label.")
        out.append({"ik": row["ik"], "compound_id": row["compound_id"], "SMILES": row["SMILES"],
                    "group": row["group"], "in_pool": int(row["in_pool"]), "name": row["name"],
                    "labels": {ENDPOINT: int(row[ENDPOINT])}})
    return out


def fold_support(structures, folds_by_rep: dict, k: int) -> list:
    """One row per (repetition, fold): validation n and positives."""
    rows = []
    for rep, assignment in sorted(folds_by_rep.items()):
        for fold in range(1, k + 1):
            n = pos = 0
            for st in structures:
                if assignment.get(st["compound_id"]) == fold:
                    n += 1
                    pos += 1 if st["labels"][ENDPOINT] == 1 else 0
            rows.append({"repetition": rep, "fold": fold, "validation": n, "validation_pos": pos})
    return rows


def check_fold_support(rows) -> list:
    """Validation folds that lack either class (these stop the split)."""
    return [r for r in rows if r["validation_pos"] == 0 or r["validation_pos"] == r["validation"]]


def part_support(structures, part_of: dict) -> dict:
    out = {}
    for st in structures:
        entry = out.setdefault(part_of[st["compound_id"]], {"n": 0, "positives": 0})
        entry["n"] += 1
        entry["positives"] += 1 if st["labels"][ENDPOINT] == 1 else 0
    return out


# ------------------------------------------------------------------------- threshold rule
def oof_scores(pred_rows, arm_label: str, expected_members: int) -> dict:
    """ik -> (mean score over the members that held it out, label), for one arm label.

    pred_rows: dicts with arm, ik, label, p. Every development structure must be held out exactly
    `expected_members` times (D056: 15 = 5 repetitions x 3 seeds); anything else stops the rule.
    """
    scores, labels = defaultdict(list), {}
    for r in pred_rows:
        if r["arm"] != arm_label:
            continue
        scores[r["ik"]].append(float(r["p"]))
        label = int(r["label"])
        if labels.setdefault(r["ik"], label) != label:
            raise PgpDataError(f"Structure {r['ik']} carries two labels.")
    if not scores:
        raise PgpDataError(f"No predictions for arm label {arm_label!r}.")
    wrong = {ik: len(v) for ik, v in scores.items() if len(v) != expected_members}
    if wrong:
        raise PgpDataError(f"{len(wrong)} structures were not held out exactly {expected_members} times, "
                           f"for example {dict(list(wrong.items())[:3])}.")
    return {ik: (float(np.mean(v)), labels[ik]) for ik, v in scores.items()}


def choose_threshold(scores, labels, target_precision: float, recall_floor: float) -> dict:
    """The lowest score threshold with pooled precision on the inhibitor call >= target_precision.

    A structure is called an inhibitor when score >= threshold. Candidate thresholds are the observed
    scores. status: "ok", "escalate_target_unreachable" (no threshold reaches the target) or
    "escalate_recall_below_floor" (the rule's threshold exists but recall is below the floor); in either
    escalation no threshold value is returned and the rule is not relaxed.
    """
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    if s.shape != y.shape or s.ndim != 1 or len(s) == 0 or not np.isfinite(s).all():
        raise PgpDataError("Scores and labels must be equal-length, non-empty and finite.")
    total_pos = int(y.sum())
    if total_pos == 0 or total_pos == len(y):
        raise PgpDataError("The development scores lack a class.")
    out = {"target_precision": float(target_precision), "recall_floor": float(recall_floor),
           "n": int(len(y)), "n_pos": total_pos, "prevalence": total_pos / len(y),
           "rule": "lowest observed score threshold with pooled precision >= target; flag when score >= threshold",
           "threshold": None, "precision": None, "recall": None, "n_flagged": None, "tp": None}
    for t in np.unique(s):                      # ascending: the first hit is the lowest threshold
        called = s >= t
        n_called = int(called.sum())
        tp = int((called & (y == 1)).sum())
        precision = tp / n_called
        if precision >= target_precision:
            recall = tp / total_pos
            out.update({"precision": precision, "recall": recall, "n_flagged": n_called, "tp": tp})
            if recall < recall_floor:
                out["status"] = "escalate_recall_below_floor"
                return out
            out.update({"status": "ok", "threshold": float(t)})
            return out
    out["status"] = "escalate_target_unreachable"
    return out


def call_at(scores, labels, threshold: float) -> dict:
    """Precision, recall and flag count at a frozen threshold (flag when score >= threshold)."""
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    called = s >= float(threshold)
    n_called = int(called.sum())
    tp = int((called & (y == 1)).sum())
    pos = int(y.sum())
    return {"threshold": float(threshold), "n": int(len(y)), "n_pos": pos, "n_flagged": n_called, "tp": tp,
            "precision": (tp / n_called) if n_called else None, "recall": (tp / pos) if pos else None}
