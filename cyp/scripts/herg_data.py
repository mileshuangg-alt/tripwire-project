"""hERG blocker head: source table, partitions, assay-class slices, cutoff rule (D068, Tripwire-hERG-001).

One endpoint (label key "HERG"), one pinned source (Karim et al. combined hERG file, Harvard Dataverse
doi:10.7910/DVN/VPZUHM, tab-delimited Drug_ID, Drug, Y; Y = 1 is a blocker, IC50 below 10 uM). The file has no
partition column; `partition_assignment.csv` in the pin records the row-order partitions (training block and
external test sets I, II, III), verified against the CardioTox external-test files when the pin was built.

Only the training block is split (development matrix plus sealed internal holdout). The external sets are
hygiene-checked on their own and stay sealed. Hygiene and split functions are the D055 ones from `sub_data`,
reused unchanged. Nothing here reads a label to build a split.

Assay-class slices (D068 section 4) are report-only labels attached to structures; they never enter selection.

The cutoff rule (D068 section 5) is a pure function of development out-of-fold scores: maximize recall subject
to a precision floor and a minimum flagged count. The floor and count are not set in code or config; they come
from a separate decision entry after development results.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import numpy as np

import sub_data as sd
import tdi_data as td

ENDPOINT = "HERG"
TRAIN = "train"
EXTERNALS = ("external_test_I", "external_test_II", "external_test_III")
PARTITIONS = (TRAIN,) + EXTERNALS
SLICES = ("electrophysiology", "binding", "both", "unknown")
CLASSES = ("electrophysiology", "binding", "flux_fluorescence", "other_unspecified")

STRUCTURE_COLUMNS = ("ik", "compound_id", "SMILES", "group", "in_pool", "in_train_block", "slice", ENDPOINT, "name")
FOLD_COLUMNS = sd.FOLD_COLUMNS
COMPOUND_COLUMNS = sd.COMPOUND_COLUMNS


class HergDataError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


# ------------------------------------------------------------------------------------ source rows
def read_herg_rows(tab_path, partition_path) -> dict:
    """partition -> list of rows. The tab and the partition table must align row by row on Drug_ID."""
    with open(tab_path, newline="") as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    with open(partition_path, newline="") as handle:
        parts = list(csv.DictReader(handle))
    if len(table) != len(parts):
        raise HergDataError(f"Row count differs: {len(table)} source rows, {len(parts)} partition rows.")
    out = {p: [] for p in PARTITIONS}
    for row, part in zip(table, parts):
        if row["Drug_ID"] != part["Drug_ID"]:
            raise HergDataError(f"Drug_ID {row['Drug_ID']!r} is not aligned with partition row {part['Drug_ID']!r}.")
        label = int(row["Y"])
        if label not in (0, 1):
            raise HergDataError(f"Label {row['Y']!r} is not 0 or 1.")
        if part["partition"] not in out:
            raise HergDataError(f"Unknown partition {part['partition']!r}.")
        out[part["partition"]].append({"name": row["Drug_ID"], "SMILES": row["Drug"], "label": label,
                                       "source": "Karim_Dataverse_VPZUHM"})
    return out


def build_table(rows, info_fn=sd.structure_info):
    """(kept, drops_summary): one record per full InChIKey, via the D055 hygiene."""
    return sd.build_isoform_table(rows, info_fn)


def build_structures(kept, pool_ik14=frozenset(), train_ik14=frozenset(), slice_of=None):
    """Return (structures, compounds). Same grouping rules as sd.build_union.

    in_pool: connectivity block is in the CYP inhibition pool (diagnostic only).
    in_train_block: connectivity block also occurs in the training block (set only for external sets; diagnostic).
    slice: report-only assay-class slice by full InChIKey ("unknown" when absent from `slice_of`).
    """
    slice_of = slice_of or {}
    structures = []
    for rec in sorted(kept, key=lambda r: r["ik"]):
        structures.append({"ik": rec["ik"], "compound_id": rec["ik14"], "SMILES": rec["SMILES"],
                           "scaffold": rec["scaffold"], "name": rec["name"],
                           "slice": slice_of.get(rec["ik"], "unknown"),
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
        comp["in_train_block"] = 1 if cid in train_ik14 else 0
    for st in structures:
        st["group"] = compounds[st["compound_id"]]["group"]
        st["in_pool"] = compounds[st["compound_id"]]["in_pool"]
        st["in_train_block"] = compounds[st["compound_id"]]["in_train_block"]
    return structures, compounds


def structure_record(st) -> dict:
    return {"ik": st["ik"], "compound_id": st["compound_id"], "SMILES": st["SMILES"], "group": st["group"],
            "in_pool": st["in_pool"], "in_train_block": st["in_train_block"], "slice": st["slice"],
            ENDPOINT: st["labels"][ENDPOINT], "name": st["name"]}


def read_structures(path) -> list:
    out = []
    for row in td.read_csv_rows(path):
        if row[ENDPOINT] == "":
            raise HergDataError("A structure row has no label.")
        if row["slice"] not in SLICES:
            raise HergDataError(f"Unknown slice {row['slice']!r}.")
        out.append({"ik": row["ik"], "compound_id": row["compound_id"], "SMILES": row["SMILES"],
                    "group": row["group"], "in_pool": int(row["in_pool"]),
                    "in_train_block": int(row["in_train_block"]), "slice": row["slice"], "name": row["name"],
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


def slice_support(structures) -> dict:
    out = {s: {"n": 0, "positives": 0} for s in SLICES}
    for st in structures:
        out[st["slice"]]["n"] += 1
        out[st["slice"]]["positives"] += 1 if st["labels"][ENDPOINT] == 1 else 0
    return out


# ---------------------------------------------------------------------------------- assay-class slices
def classify_description(description, rules: dict) -> str:
    """Heuristic assay class of a ChEMBL assay description; the first matching rule wins, in rule order."""
    import re

    text = (description or "").lower() if isinstance(description, str) else ""
    for name in rules["classify_order"]:
        if re.search(rules["patterns"][name], text):
            return name
    return rules["default_class"]


def slice_from_classes(classes) -> str:
    """electrophysiology / binding when every exact value is in that class; both when both classes occur
    (other classes allowed); unknown otherwise (including no exact ChEMBL value)."""
    s = set(classes or ())
    if not s:
        return "unknown"
    if s == {"electrophysiology"}:
        return "electrophysiology"
    if s == {"binding"}:
        return "binding"
    if {"electrophysiology", "binding"} <= s:
        return "both"
    return "unknown"


# ---------------------------------------------------------------------------------- out-of-fold scores
def oof_scores(pred_rows, arm_label: str, expected_members: int) -> dict:
    """ik -> (mean score over the members that held it out, label, slice), for one arm label.

    Every development structure must be held out exactly `expected_members` times (15 = 5 repetitions x 3 seeds).
    """
    scores, labels, slices = defaultdict(list), {}, {}
    for r in pred_rows:
        if r["arm"] != arm_label:
            continue
        scores[r["ik"]].append(float(r["p"]))
        label = int(r["label"])
        if labels.setdefault(r["ik"], label) != label:
            raise HergDataError(f"Structure {r['ik']} carries two labels.")
        if slices.setdefault(r["ik"], r["slice"]) != r["slice"]:
            raise HergDataError(f"Structure {r['ik']} carries two slices.")
    if not scores:
        raise HergDataError(f"No predictions for arm label {arm_label!r}.")
    wrong = {ik: len(v) for ik, v in scores.items() if len(v) != expected_members}
    if wrong:
        raise HergDataError(f"{len(wrong)} structures were not held out exactly {expected_members} times, "
                            f"for example {dict(list(wrong.items())[:3])}.")
    return {ik: (float(np.mean(v)), labels[ik], slices[ik]) for ik, v in scores.items()}


# ---------------------------------------------------------------------------------- cutoff and precision
def adjusted_precision(recall, fpr, prior: float):
    """Precision at an assumed blocker rate `prior`, from sensitivity (recall) and false-positive rate.

    prior*recall / (prior*recall + (1-prior)*fpr). Assumes sensitivity and false-positive rate carry over to
    the new population (no covariate shift); report-only. None when nothing is flagged.
    """
    if recall is None or fpr is None or not 0 < prior < 1:
        return None
    flagged = prior * recall + (1 - prior) * fpr
    return None if flagged == 0 else (prior * recall) / flagged


def _check(scores, labels):
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    if s.shape != y.shape or s.ndim != 1 or len(s) == 0 or not np.isfinite(s).all():
        raise HergDataError("Scores and labels must be equal-length, non-empty and finite.")
    pos = int(y.sum())
    if pos == 0 or pos == len(y):
        raise HergDataError("The scores lack a class.")
    return s, y, pos, len(y) - pos


def call_at(scores, labels, threshold: float, priors=()) -> dict:
    """Precision, recall, false-positive rate and flag count at a threshold (flag when score >= threshold)."""
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    called = s >= float(threshold)
    n_called = int(called.sum())
    tp = int((called & (y == 1)).sum())
    fp = n_called - tp
    pos = int(y.sum())
    neg = int(len(y) - pos)
    recall = (tp / pos) if pos else None
    fpr = (fp / neg) if neg else None
    out = {"threshold": float(threshold), "n": int(len(y)), "n_pos": pos, "n_flagged": n_called, "tp": tp, "fp": fp,
           "precision": (tp / n_called) if n_called else None, "recall": recall, "false_positive_rate": fpr}
    out["adjusted_precision"] = {f"{p:g}": adjusted_precision(recall, fpr, p) for p in priors}
    return out


def _curve(s, y):
    """Distinct observed scores (descending) with the flagged count and true positives at score >= threshold."""
    order = np.argsort(-s, kind="mergesort")
    ss, yy = s[order], y[order]
    last = np.r_[np.where(np.diff(ss) != 0)[0], len(ss) - 1]
    return ss[last], last + 1, np.cumsum(yy)[last]


def threshold_table(scores, labels, priors=()) -> list:
    """One row per observed score, ascending: the call at that threshold (no rule applied, no model)."""
    s, y, pos, neg = _check(scores, labels)
    thr, n_fl, tp = _curve(s, y)
    rows = []
    for t, n, k in zip(thr[::-1], n_fl[::-1], tp[::-1]):
        recall, fpr = k / pos, (n - k) / neg
        row = {"threshold": float(t), "n_flagged": int(n), "tp": int(k), "fp": int(n - k),
               "precision": float(k / n), "recall": float(recall), "false_positive_rate": float(fpr)}
        for p in priors:
            row[f"adjusted_precision_at_{p:g}"] = adjusted_precision(recall, fpr, p)
        rows.append(row)
    return rows


def choose_cutoff(scores, labels, precision_floor: float, min_flagged: int, priors=()) -> dict:
    """Maximize pooled development recall subject to precision >= floor and flagged >= min_flagged.

    A structure is flagged when score >= cutoff. Candidates are the observed scores. Recall never rises with the
    cutoff, so ties in recall go to the lowest cutoff; precision is not monotone, so every candidate is checked.
    If none qualifies the status is "research_only" and no cutoff is returned; the rule is never relaxed.
    """
    if not 0 < float(precision_floor) < 1 or int(min_flagged) < 1:
        raise HergDataError("precision_floor must lie in (0, 1) and min_flagged must be at least 1.")
    s, y, pos, neg = _check(scores, labels)
    out = {"precision_floor": float(precision_floor), "min_flagged": int(min_flagged), "n": int(len(y)),
           "n_pos": pos, "prevalence": pos / len(y), "cutoff": None, "call": None, "status": "research_only",
           "rule": "highest pooled recall with precision >= floor and flagged >= min_flagged; flag when score >= cutoff"}
    thr, n_fl, tp = _curve(s, y)
    ok = (n_fl >= int(min_flagged)) & (tp / n_fl >= float(precision_floor))
    if ok.any():
        recall = np.where(ok, tp / pos, -1.0)
        best = recall.max()
        cutoff = float(thr[np.where(recall == best)[0]].min())
        out.update({"cutoff": cutoff, "call": call_at(s, y, cutoff, priors), "status": "ok"})
    return out
