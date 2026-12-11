"""TDI label tables, PXR purge, fold routing and metrics (Tripwire-CYP-013, D038).

Pure Python plus numpy. No torch, no chemprop; RDKit and scikit-learn are imported lazily and
only by the two functions that need them, so everything else is testable without a model.

Label rule (D038 item 3). A compound is a TDI label for an isoform only if its is_TDI value is
True or False AND both the TDI-condition pIC50 and the direct-inhibition pIC50 are present
(a "paired" compound). Everything else is dropped with a recorded reason and is never used for
supervision or metrics. A one-arm row that defaults to TDI-negative is therefore never a label.
The label is a single-window (30-minute preincubation) endpoint, not a kinetic quantity.

PXR purge (D038 item 4). Compounds that match the held-out PXR challenge structures are removed
from TDI head TRAINING only. They stay in the table with purged=1 so evaluation rows can be
recomputed with or without them. The frozen inhibition output is not touched by anything here.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

ISOFORMS = ("CYP2D6", "CYP3A4")
REPETITIONS = tuple(range(1, 6))
FOLDS = tuple(range(1, 11))

DROP_NO_LABEL = "no_label"
DROP_BAD_LABEL = "invalid_label_value"
DROP_MISSING_TDI = "one_arm_missing_tdi_pic50"
DROP_MISSING_DIRECT = "one_arm_missing_direct_pic50"
DROP_MISSING_BOTH = "missing_both_pic50"

TABLE_COLUMNS = ("Molecule_Name", "SMILES", "label", "purged", "purge_match")


class TdiDataError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


# ------------------------------------------------------------------------------- basics
def sha256_file(path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_csv_rows(path) -> list:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def read_json(path):
    with open(path) as handle:
        return json.load(handle)


def write_csv_exclusive(path, columns, records) -> None:
    with open(path, "x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def write_json_exclusive(path, payload) -> None:
    with open(path, "x") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def present(value) -> bool:
    return value is not None and str(value).strip().lower() not in ("", "nan", "none", "null")


def parse_label(value):
    text = str(value).strip().lower()
    if text == "true":
        return 1
    if text == "false":
        return 0
    return None


# ------------------------------------------------------------------------ paired table
def build_paired_table(rows, isoform: str):
    """Return (kept, drops) for one isoform.

    kept:  [{"Molecule_Name", "SMILES", "label"}] for paired compounds only.
    drops: [{"Molecule_Name", "reason", "label"}] for every other row (label is 0, 1 or None).
    Duplicate Molecule_Name values stop the run.
    """
    if isoform not in ISOFORMS:
        raise TdiDataError(f"Unsupported isoform {isoform}.")
    label_col = f"{isoform}_is_TDI"
    tdi_col = f"{isoform}_pIC50_TDI_condition"
    direct_col = f"{isoform}_pIC50_direct_inhibition"
    kept, drops, seen = [], [], set()
    for row in rows:
        name = row["Molecule_Name"]
        if name in seen:
            raise TdiDataError(f"Duplicate Molecule_Name {name}.")
        seen.add(name)
        raw = row.get(label_col, "")
        if not present(raw):
            drops.append({"Molecule_Name": name, "reason": DROP_NO_LABEL, "label": None})
            continue
        label = parse_label(raw)
        if label is None:
            drops.append({"Molecule_Name": name, "reason": DROP_BAD_LABEL, "label": None})
            continue
        has_tdi, has_direct = present(row.get(tdi_col)), present(row.get(direct_col))
        if has_tdi and has_direct:
            kept.append({"Molecule_Name": name, "SMILES": row["SMILES"], "label": label})
        else:
            reason = (
                DROP_MISSING_BOTH if not (has_tdi or has_direct)
                else DROP_MISSING_TDI if not has_tdi else DROP_MISSING_DIRECT
            )
            drops.append({"Molecule_Name": name, "reason": reason, "label": label})
    return kept, drops


def summarize_drops(drops) -> dict:
    out = {}
    for drop in drops:
        entry = out.setdefault(drop["reason"], {"n": 0, "positives": 0})
        entry["n"] += 1
        entry["positives"] += 1 if drop["label"] == 1 else 0
    return out


def count_labels(records) -> dict:
    n = len(records)
    pos = sum(1 for r in records if r["label"] == 1)
    return {"n": n, "positives": pos}


# --------------------------------------------------------------------------- PXR purge
def inchikey_full(smiles: str):
    """Full Standard InChIKey, or None if the structure does not parse. RDKit is imported lazily."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    key = Chem.MolToInchiKey(mol)
    return key or None


def purge_key_set(smiles_list, key_fn):
    """(set of keys, number of structures with no key)."""
    keys, failed = set(), 0
    for smiles in smiles_list:
        key = key_fn(smiles)
        if key is None:
            failed += 1
        else:
            keys.add(key)
    return keys, failed


def flag_purge(records, purge_smiles, purge_keys=None, key_fn=None):
    """Return new records with purged (0/1) and purge_match ('exact', 'inchikey' or '').

    exact: the SMILES string equals a held-out PXR SMILES. inchikey: the full Standard InChIKey
    equals one of purge_keys (and the SMILES did not match exactly).
    """
    exact = set(purge_smiles)
    flagged = []
    for record in records:
        match = ""
        if record["SMILES"] in exact:
            match = "exact"
        elif key_fn is not None and purge_keys:
            key = key_fn(record["SMILES"])
            if key is not None and key in purge_keys:
                match = "inchikey"
        flagged.append(dict(record, purged=1 if match else 0, purge_match=match))
    return flagged


def purge_summary(flagged) -> dict:
    by_kind = {"exact": [0, 0], "inchikey": [0, 0]}
    for record in flagged:
        if record["purged"]:
            by_kind[record["purge_match"]][0] += 1
            by_kind[record["purge_match"]][1] += 1 if record["label"] == 1 else 0
    kept = [r for r in flagged if not r["purged"]]
    return {
        "before": count_labels(flagged),
        "purged_exact": {"n": by_kind["exact"][0], "positives": by_kind["exact"][1]},
        "purged_inchikey_additional": {"n": by_kind["inchikey"][0], "positives": by_kind["inchikey"][1]},
        "after": count_labels(kept),
    }


# ---------------------------------------------------------------------- fold routing
def manifest_path(manifest_root, repetition: int, fold: int) -> Path:
    return Path(manifest_root) / f"rep_{repetition:02d}_fold_{fold:02d}.json"


def route_records(records, manifest) -> dict:
    """Split labelled records by a pinned D007 fold manifest.

    Records in neither the fold's training names nor its validation names (the protected
    internal test rows, or anything outside the pinned pool) are counted and not used.
    """
    training = set(manifest["training_names"])
    validation = set(manifest["validation_names"])
    if training & validation:
        raise TdiDataError("Training and validation names overlap in the split manifest.")
    train = [r for r in records if r["Molecule_Name"] in training]
    val = [r for r in records if r["Molecule_Name"] in validation]
    return {"train": train, "validation": val, "unrouted": len(records) - len(train) - len(val)}


def training_eligible(train_records) -> list:
    """Training rows that survive the PXR purge."""
    return [r for r in train_records if not r["purged"]]


# --------------------------------------------------------------------------- metrics
def binary_metrics(labels, scores) -> dict:
    """AUPRC (average precision, primary) and AUROC (secondary). None when a class is absent."""
    y = np.asarray(labels, dtype=int)
    p = np.asarray(scores, dtype=np.float64)
    if y.shape != p.shape or y.ndim != 1:
        raise TdiDataError("labels and scores must be one-dimensional and equal in length.")
    if not np.isfinite(p).all():
        raise TdiDataError("Non-finite scores.")
    n, pos = int(len(y)), int(y.sum())
    out = {"n": n, "n_pos": pos, "prevalence": (pos / n) if n else None, "auprc": None, "auroc": None}
    if n == 0 or pos == 0 or pos == n:
        return out
    from sklearn.metrics import average_precision_score, roc_auc_score

    out["auprc"] = float(average_precision_score(y, p))
    out["auroc"] = float(roc_auc_score(y, p))
    return out


def mean_sd(values) -> dict:
    """Descriptive mean and SD (ddof=1) over defined values; the number undefined is reported."""
    defined = [v for v in values if v is not None]
    out = {"n_defined": len(defined), "n_undefined": len(values) - len(defined), "mean": None, "sd": None}
    if defined:
        out["mean"] = float(np.mean(defined))
        out["sd"] = float(np.std(defined, ddof=1)) if len(defined) > 1 else None
    return out
