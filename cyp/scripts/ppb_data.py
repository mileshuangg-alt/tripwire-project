"""Plasma protein binding (PPB) head: source table, target transform, split, metrics (D059, Tripwire-CYP-016).

One endpoint (key "PPB"), one canonical source: TDC PPBR_AstraZeneca (Harvard Dataverse file 6413140), a
tab-delimited table Drug_ID, Drug, Y, Species where Y is PERCENT BOUND in plasma by equilibrium dialysis (ChEMBL
assay CHEMBL3301365 for human: whole human plasma, 37 C, defined range 10 to 99.95 percent bound). The pinned
file holds five species; only Homo sapiens rows are used, the rest are counted and dropped.

Target. fu = (100 - percent_bound) / 100 and y = log10(fu). fu multiplies Cmax in the exposure formula, so an
error in y is a fold error in unbound concentration. A percent-bound value outside the defined range stops the
run; nothing is clipped, floored or repaired. Values at the upper limit of the defined range are kept as
observed and flagged (`ceiling`); the file carries no relation qualifier, so censoring is not modeled.

Hygiene is the D055 rule for a continuous label: unparseable SMILES dropped; rows with the same full InChIKey and
the same value collapse to one; rows with the same full InChIKey and different values are dropped together. The
unit of identity for grouping is the InChIKey connectivity block; groups are Bemis-Murcko scaffolds (no
chirality), acyclic structures are singleton groups, groups of at least `large_group_min` compounds go to
development, and nothing here reads a label to build a split. The split functions are `sub_data`'s, unchanged.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict

import numpy as np

import sub_data as sd
import tdi_data as td

ENDPOINT = "PPB"
HUMAN = "Homo sapiens"

DROP_UNPARSEABLE = sd.DROP_UNPARSEABLE
DROP_CONFLICT = "different_value_same_inchikey"
DROP_DUPLICATE = "duplicate_same_value_collapsed"
DROP_SPECIES = "not_human_species"

STRUCTURE_COLUMNS = ("ik", "compound_id", "SMILES", "group", "in_pool", "PB", "ceiling", ENDPOINT, "name")
FOLD_COLUMNS = sd.FOLD_COLUMNS
COMPOUND_COLUMNS = sd.COMPOUND_COLUMNS


class PpbDataError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


# ------------------------------------------------------------------------------ target transform
def fu_from_percent_bound(pb: float) -> float:
    return (100.0 - float(pb)) / 100.0


def log10_fu(pb: float) -> float:
    fu = fu_from_percent_bound(pb)
    if not fu > 0:
        raise PpbDataError(f"Percent bound {pb} gives fu {fu}; the log10 target is undefined.")
    return math.log10(fu)


def percent_bound_from_log10_fu(y) -> np.ndarray:
    return 100.0 * (1.0 - np.power(10.0, np.asarray(y, dtype=np.float64)))


# -------------------------------------------------------------------------------- source and table
def read_ppb_rows(path, defined_range) -> tuple:
    """(human rows, counts). Every row must carry a numeric Y inside the defined percent-bound range.

    Returns rows of {"name","SMILES","pb","source"} for Homo sapiens only, and
    {"source_rows", "by_species", "non_human_dropped"}.
    """
    lo, hi = float(defined_range[0]), float(defined_range[1])
    rows, by_species, total = [], defaultdict(int), 0
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            total += 1
            species = row["Species"]
            by_species[species] += 1
            try:
                pb = float(row["Y"])
            except ValueError as err:
                raise PpbDataError(f"Y {row['Y']!r} is not numeric.") from err
            if not (lo <= pb <= hi):
                raise PpbDataError(f"Percent bound {pb} ({row['Drug_ID']}) is outside the defined range [{lo}, {hi}].")
            if species != HUMAN:
                continue
            rows.append({"name": row["Drug_ID"], "SMILES": row["Drug"], "pb": pb, "source": "TDC_PPBR_AZ"})
    counts = {"source_rows": total, "by_species": dict(sorted(by_species.items())),
              "non_human_dropped": total - len(rows)}
    return rows, counts


def build_table(rows, info_fn=sd.structure_info):
    """(kept, drops_summary): one record per full InChIKey. Drops are {reason: {"n"}}."""
    parsed, drops = [], defaultdict(int)
    for row in rows:
        info = info_fn(row["SMILES"])
        if info is None:
            drops[DROP_UNPARSEABLE] += 1
            continue
        parsed.append(dict(row, **info))
    by_ik = defaultdict(list)
    for rec in parsed:
        by_ik[rec["ik"]].append(rec)
    kept = []
    for ik in sorted(by_ik):
        group = sorted(by_ik[ik], key=lambda r: (r["SMILES"], r["name"]))
        if len({r["pb"] for r in group}) > 1:
            drops[DROP_CONFLICT] += len(group)
            continue
        kept.append(group[0])
        drops[DROP_DUPLICATE] += len(group) - 1
    return kept, {k: {"n": v} for k, v in sorted(drops.items())}


def build_structures(kept, pool_ik14=frozenset(), ceiling_pb: float = None):
    """Return (structures, compounds). Same grouping rules as sub_data.build_union.

    ceiling_pb: percent-bound value at the upper end of the defined range; rows at or above it are flagged.
    """
    structures = []
    for rec in sorted(kept, key=lambda r: r["ik"]):
        structures.append({
            "ik": rec["ik"], "compound_id": rec["ik14"], "SMILES": rec["SMILES"], "scaffold": rec["scaffold"],
            "name": rec["name"], "pb": rec["pb"],
            "ceiling": int(ceiling_pb is not None and rec["pb"] >= ceiling_pb),
            "labels": {ENDPOINT: log10_fu(rec["pb"])},
        })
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
            "in_pool": st["in_pool"], "PB": repr(st["pb"]), "ceiling": st["ceiling"],
            ENDPOINT: repr(st["labels"][ENDPOINT]), "name": st["name"]}


def read_structures(path) -> list:
    out = []
    for row in td.read_csv_rows(path):
        if row[ENDPOINT] == "" or row["PB"] == "":
            raise PpbDataError("A structure row has no target.")
        pb, y = float(row["PB"]), float(row[ENDPOINT])
        if abs(log10_fu(pb) - y) > 1e-9:
            raise PpbDataError(f"Structure {row['ik']}: target {y} is not log10(fu) of percent bound {pb}.")
        out.append({"ik": row["ik"], "compound_id": row["compound_id"], "SMILES": row["SMILES"],
                    "group": row["group"], "in_pool": int(row["in_pool"]), "name": row["name"],
                    "pb": pb, "ceiling": int(row["ceiling"]), "labels": {ENDPOINT: y}})
    return out


def fold_support(structures, folds_by_rep: dict, k: int) -> list:
    """One row per (repetition, fold): validation n and ceiling rows."""
    rows = []
    for rep, assignment in sorted(folds_by_rep.items()):
        for fold in range(1, k + 1):
            n = ceil = 0
            for st in structures:
                if assignment.get(st["compound_id"]) == fold:
                    n += 1
                    ceil += st["ceiling"]
            rows.append({"repetition": rep, "fold": fold, "validation": n, "validation_ceiling": ceil})
    return rows


def check_fold_support(rows) -> list:
    """Validation folds with no structure (these stop the split)."""
    return [r for r in rows if r["validation"] == 0]


def part_support(structures, part_of: dict) -> dict:
    out = {}
    for st in structures:
        entry = out.setdefault(part_of[st["compound_id"]], {"n": 0, "ceiling": 0, "in_pool": 0})
        entry["n"] += 1
        entry["ceiling"] += st["ceiling"]
        entry["in_pool"] += st["in_pool"]
    return out


# ------------------------------------------------------------------------------------- metrics
def regression_metrics(y, p) -> dict:
    """Errors on the training scale (log10 fu). Spearman is on the same values; None when undefined."""
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    if y.shape != p.shape or y.ndim != 1:
        raise PpbDataError("targets and predictions must be one-dimensional and equal in length.")
    if not np.isfinite(p).all():
        raise PpbDataError("Non-finite predictions.")
    n = int(len(y))
    out = {"n": n, "mae": None, "rmse": None, "r2": None, "spearman": None, "bias": None}
    if n == 0:
        return out
    err = p - y
    out["mae"] = float(np.mean(np.abs(err)))
    out["rmse"] = float(np.sqrt(np.mean(err ** 2)))
    out["bias"] = float(np.mean(err))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    out["r2"] = float(1.0 - np.sum(err ** 2) / ss_tot) if ss_tot > 0 else None
    if n > 2 and np.ptp(y) > 0 and np.ptp(p) > 0:
        from scipy.stats import spearmanr

        rho = float(spearmanr(y, p).statistic)
        out["spearman"] = rho if math.isfinite(rho) else None
    return out


def fu_metrics(y, p) -> dict:
    """Errors on the fu scale: absolute fu error and fold error 10**|p - y| (fold error 1 is exact)."""
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    if len(y) == 0:
        return {"n": 0, "mae_fu": None, "median_fold_error": None, "geometric_mean_fold_error": None,
                "max_fold_error": None}
    fold = np.power(10.0, np.abs(p - y))
    return {"n": int(len(y)), "mae_fu": float(np.mean(np.abs(np.power(10.0, p) - np.power(10.0, y)))),
            "median_fold_error": float(np.median(fold)),
            "geometric_mean_fold_error": float(np.power(10.0, np.mean(np.abs(p - y)))),
            "max_fold_error": float(np.max(fold))}


def bin_of(pb: float, edges) -> str:
    """Label of the measured-percent-bound bin: edges ascending, e.g. [90, 99, 99.9] gives
    '<90', '90-<99', '99-<99.9', '>=99.9'."""
    edges = [float(e) for e in edges]
    if pb < edges[0]:
        return f"<{edges[0]:g}"
    for lo, hi in zip(edges, edges[1:]):
        if lo <= pb < hi:
            return f"{lo:g}-<{hi:g}"
    return f">={edges[-1]:g}"


def bin_labels(edges) -> list:
    edges = [float(e) for e in edges]
    return [f"<{edges[0]:g}"] + [f"{lo:g}-<{hi:g}" for lo, hi in zip(edges, edges[1:])] + [f">={edges[-1]:g}"]


def bin_report(pb, y, p, edges) -> list:
    """Per measured-percent-bound bin: n, training-scale MAE, and the fu-scale errors. Reporting only."""
    pb = np.asarray(pb, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    which = np.array([bin_of(v, edges) for v in pb])
    rows = []
    for label in bin_labels(edges):
        sel = which == label
        reg = regression_metrics(y[sel], p[sel])
        fu = fu_metrics(y[sel], p[sel])
        rows.append({"bin": label, "n": reg["n"], "mae_log10fu": reg["mae"], "bias_log10fu": reg["bias"],
                     "mae_fu": fu["mae_fu"], "median_fold_error": fu["median_fold_error"],
                     "geometric_mean_fold_error": fu["geometric_mean_fold_error"],
                     "max_fold_error": fu["max_fold_error"]})
    return rows
