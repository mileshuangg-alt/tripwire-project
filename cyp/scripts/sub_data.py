"""CYP substrate classifier: source tables, union table, shared scaffold-grouped split (D052-D055).

Pure Python plus numpy. RDKit is imported lazily and only by the structure-key function.
No model, no torch. Nothing here reads labels to build a split: groups are assigned by
Bemis-Murcko scaffold (no chirality) and compound count only.

Identity. A structure is one full Standard InChIKey. A compound is the InChIKey connectivity
block (first 14 characters); structures that share a compound always share a split group and
therefore a partition. Acyclic structures (empty scaffold) are not analogs of each other, so each
is its own group. Groups of at least `large_group_min` compounds are assigned to development
(a rule of the D055 plan: the test holdout is drawn from small groups only).

Per isoform: unparseable SMILES are dropped; rows with the same full InChIKey and the same label
collapse to one; rows with the same full InChIKey and conflicting labels are dropped together.
Every drop is counted with its positives.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import numpy as np

import tdi_data as td

ISOFORMS = ("CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4")

DROP_UNPARSEABLE = "unparseable_smiles"
DROP_CONFLICT = "conflicting_label_same_inchikey"
DROP_DUPLICATE = "duplicate_same_label_collapsed"

STRUCTURE_COLUMNS = (
    "ik", "compound_id", "SMILES", "group", "in_pool",
    "CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4",
    "src_CYP1A2", "src_CYP2C9", "src_CYP2D6", "src_CYP3A4",
)
FOLD_COLUMNS = ("repetition", "compound_id", "fold")
COMPOUND_COLUMNS = ("compound_id", "group", "part", "n_structures", "in_pool")


class SubstrateDataError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


# ----------------------------------------------------------------------- source readers
def read_tdc_rows(path) -> list:
    """TDC Carbon-Mangels table (tab-delimited: Drug_ID, Drug, Y)."""
    rows = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows.append({"name": row["Drug_ID"], "SMILES": row["Drug"], "label": int(row["Y"]),
                         "source": "TDC_CarbonMangels"})
    return rows


def read_ni_rows(paths) -> list:
    """Ni et al. 2025 CYP1A2 files (Name, SMILES, Label, Source), pooled in the order given."""
    rows = []
    for path in paths:
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                rows.append({"name": row["Name"], "SMILES": row["SMILES"], "label": int(row["Label"]),
                             "source": "Ni2025:" + row.get("Source", "")})
    return rows


def structure_info(smiles: str):
    """{"ik", "ik14", "scaffold"} or None when the SMILES does not parse. RDKit imported lazily."""
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    ik = Chem.MolToInchiKey(mol)
    if not ik:
        return None
    return {"ik": ik, "ik14": ik[:14],
            "scaffold": MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)}


# ------------------------------------------------------------------------ per-isoform table
def build_isoform_table(rows, info_fn=structure_info):
    """Return (kept, drops_summary). kept: one record per full InChIKey."""
    parsed, drops = [], []
    for row in rows:
        info = info_fn(row["SMILES"])
        if info is None:
            drops.append({"reason": DROP_UNPARSEABLE, "label": row["label"]})
            continue
        parsed.append(dict(row, **info))
    by_ik = defaultdict(list)
    for rec in parsed:
        by_ik[rec["ik"]].append(rec)
    kept = []
    for ik in sorted(by_ik):
        group = sorted(by_ik[ik], key=lambda r: (r["SMILES"], r["name"]))
        labels = {r["label"] for r in group}
        if len(labels) > 1:
            drops.extend({"reason": DROP_CONFLICT, "label": r["label"]} for r in group)
            continue
        kept.append(group[0])
        drops.extend({"reason": DROP_DUPLICATE, "label": r["label"]} for r in group[1:])
    summary = {}
    for drop in drops:
        entry = summary.setdefault(drop["reason"], {"n": 0, "positives": 0})
        entry["n"] += 1
        entry["positives"] += 1 if drop["label"] == 1 else 0
    return kept, summary


# ----------------------------------------------------------------------------- union table
def build_union(tables, pool_ik14=frozenset()):
    """tables: iso -> kept records. Returns (structures, compounds).

    structures: list of dicts keyed by full InChIKey with one label per isoform that has it.
    compounds:  compound_id -> {"group", "in_pool", "structures": [ik, ...]}.
    """
    by_ik = {}
    for iso in ISOFORMS:
        for rec in tables[iso]:
            entry = by_ik.setdefault(rec["ik"], {"ik": rec["ik"], "compound_id": rec["ik14"],
                                                 "candidates": [], "labels": {}, "sources": {}})
            entry["candidates"].append((rec["SMILES"], rec["scaffold"]))
            entry["labels"][iso] = rec["label"]
            entry["sources"][iso] = rec["source"]
    structures = []
    for ik in sorted(by_ik):
        entry = by_ik[ik]
        smiles, scaffold = sorted(entry["candidates"])[0]
        structures.append({"ik": ik, "compound_id": entry["compound_id"], "SMILES": smiles,
                           "scaffold": scaffold, "labels": entry["labels"], "sources": entry["sources"]})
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


def group_members(compounds, ids=None) -> dict:
    """group -> sorted compound ids (restricted to ids when given)."""
    out = defaultdict(list)
    for cid in sorted(compounds):
        if ids is None or cid in ids:
            out[compounds[cid]["group"]].append(cid)
    return dict(out)


# ---------------------------------------------------------------------------------- split
def assign_test(compounds, test_fraction: float, large_group_min: int, seed: int) -> set:
    """Sealed test holdout: whole small groups, in a seeded random order, until the target count."""
    if not 0 < test_fraction < 1:
        raise SubstrateDataError("test_fraction must be in (0, 1).")
    groups = group_members(compounds)
    small = sorted(g for g, members in groups.items() if len(members) < large_group_min)
    order = np.random.default_rng(int(seed)).permutation(len(small))
    target = test_fraction * len(compounds)
    chosen, count = set(), 0
    for i in order:
        if count >= target:
            break
        chosen.update(groups[small[i]])
        count += len(groups[small[i]])
    return chosen


def assign_dev_folds(compounds, dev_ids, k: int, repetitions: int, seed_base: int) -> dict:
    """repetition (1-based) -> {compound_id: fold (1-based)}. Whole groups, compound count only."""
    groups = group_members(compounds, set(dev_ids))
    names = sorted(groups)
    out = {}
    for rep in range(1, repetitions + 1):
        order = np.random.default_rng(int(seed_base) + rep).permutation(len(names))
        sizes = [0] * k
        assignment = {}
        for i in order:
            fold = int(np.argmin(sizes))
            for cid in groups[names[i]]:
                assignment[cid] = fold + 1
            sizes[fold] += len(groups[names[i]])
        out[rep] = assignment
    return out


def inner_split(compounds, train_ids, fraction: float, seed: int) -> set:
    """Inner validation compounds for early stopping: whole groups of the training compounds."""
    groups = group_members(compounds, set(train_ids))
    names = sorted(groups)
    order = np.random.default_rng(int(seed)).permutation(len(names))
    target = fraction * len(train_ids)
    chosen, count = set(), 0
    for i in order:
        if count >= target:
            break
        chosen.update(groups[names[i]])
        count += len(groups[names[i]])
    return chosen


# -------------------------------------------------------------------------- support counts
def isoform_support(structures, part_of: dict) -> dict:
    """iso -> part -> {"n", "positives"} counted over structures with a label."""
    out = {iso: {} for iso in ISOFORMS}
    for st in structures:
        part = part_of[st["compound_id"]]
        for iso, label in st["labels"].items():
            entry = out[iso].setdefault(part, {"n": 0, "positives": 0})
            entry["n"] += 1
            entry["positives"] += 1 if label == 1 else 0
    return out


def fold_support(structures, folds_by_rep: dict, k: int) -> list:
    """One row per (repetition, fold, isoform): validation n and positives."""
    rows = []
    for rep, assignment in sorted(folds_by_rep.items()):
        for fold in range(1, k + 1):
            for iso in ISOFORMS:
                n = pos = 0
                for st in structures:
                    if assignment.get(st["compound_id"]) == fold and iso in st["labels"]:
                        n += 1
                        pos += 1 if st["labels"][iso] == 1 else 0
                rows.append({"repetition": rep, "fold": fold, "isoform": iso,
                             "validation": n, "validation_pos": pos})
    return rows


def check_fold_support(rows) -> list:
    """Validation folds that lack either class for an isoform (these would stop the race)."""
    return [r for r in rows if r["validation_pos"] == 0 or r["validation_pos"] == r["validation"]]


# --------------------------------------------------------------------------- table I/O
def structure_record(st) -> dict:
    rec = {"ik": st["ik"], "compound_id": st["compound_id"], "SMILES": st["SMILES"],
           "group": st["group"], "in_pool": st["in_pool"]}
    for iso in ISOFORMS:
        rec[iso] = st["labels"][iso] if iso in st["labels"] else ""
        rec["src_" + iso] = st["sources"].get(iso, "")
    return rec


def read_structures(path) -> list:
    """Read a written structure table back: labels become {iso: 0/1} (absent when blank)."""
    out = []
    for row in td.read_csv_rows(path):
        labels = {iso: int(row[iso]) for iso in ISOFORMS if row[iso] != ""}
        out.append({"ik": row["ik"], "compound_id": row["compound_id"], "SMILES": row["SMILES"],
                    "group": row["group"], "in_pool": int(row["in_pool"]), "labels": labels})
    return out


def read_folds(path) -> dict:
    out = defaultdict(dict)
    for row in td.read_csv_rows(path):
        out[int(row["repetition"])][row["compound_id"]] = int(row["fold"])
    return dict(out)
