"""P-gp substrate-negative supplement: dev-side re-pin and v2 panel input (D057 on top of D056).

`classify`   Cross-checks a supplement of labeled-negative drugs (substrate_negative) against the pinned P-gp
             split by InChIKey connectivity block (stereo-insensitive). Structure identity is matched through
             compounds.csv (compound_id, group, part: no labels). A label is read only for a match that sits in
             the development partition; a match in the sealed holdout is excluded without its label being read.
build        Adds the survivors as explicit negatives to the DEVELOPMENT side only, in a new directory:
             structures_dev.csv (original rows unchanged, survivors appended), dev_fold_assignments.csv (original
             rows unchanged, survivors assigned whole scaffold groups per repetition), compounds.csv (original
             rows, survivors appended), structures_test.csv (byte-identical copy of the sealed holdout table, hash
             checked), plus supplement_report.json (every supplement drug and its disposition), provenance and
             SHA256SUMS. The sealed holdout's membership is not changed and no model is run.
freeze       Writes pgp_winners_v2.json from the v2 race summary and threshold report (D057 step 6). Refuses if the
             fine-tune trigger fired or the threshold status is not ok. Authorizes no run and no test scoring.
panel-input  Removes from a panel scoring input the drugs that entered the supplement as survivors.

Disposition of a supplement drug: unparseable; duplicate_in_supplement (collapsed); in_sealed_holdout (excluded);
label_conflict_inhibitor_positive (the P-gp data label the compound an inhibitor: excluded, reported);
already_negative_in_dev (already a negative in the data: nothing added); scaffold_group_in_sealed_holdout (a
new compound whose scaffold group is a sealed-holdout group would split that group across partitions, which
breaks the D055 whole-group rule: excluded, reported); added.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import pgp_data as pd  # noqa: E402
import sub_data as sd  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

SUPPLEMENT_LABEL = "substrate_negative"
ADDED, UNPARSEABLE, DUPLICATE = "added", "unparseable", "duplicate_in_supplement"
IN_TEST, CONFLICT = "in_sealed_holdout", "label_conflict_inhibitor_positive"
ALREADY_NEG, TEST_GROUP = "already_negative_in_dev", "scaffold_group_in_sealed_holdout"


class SuppError(RuntimeError):
    """A condition that stops the run; nothing is substituted or repaired."""


def read_supplement(path) -> list:
    """name and smiles per row; every label must be substrate_negative. Other columns are not read onward."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        missing = {"drug_name", "smiles", "label"} - set(reader.fieldnames or ())
        if missing:
            raise SuppError(f"Supplement is missing columns {sorted(missing)}.")
        rows = [{"name": r["drug_name"].strip(), "smiles": r["smiles"].strip(), "label": r["label"].strip()}
                for r in reader]
    if not rows or any(r["label"] != SUPPLEMENT_LABEL for r in rows):
        raise SuppError(f"Every supplement label must be {SUPPLEMENT_LABEL!r}.")
    if any(not r["name"] or not r["smiles"] for r in rows):
        raise SuppError("Supplement names and SMILES must be non-empty.")
    return [{"name": r["name"], "smiles": r["smiles"]} for r in rows]


def read_compounds(path) -> dict:
    """compound_id -> {"group", "part", "in_pool"}; this table carries no label column."""
    out = {}
    for row in td.read_csv_rows(path):
        out[row["compound_id"]] = {"group": row["group"], "part": row["part"], "in_pool": int(row["in_pool"]),
                                   "n_structures": int(row["n_structures"])}
    return out


def classify(supp_rows, compounds: dict, dev_structures, info_fn=sd.structure_info) -> list:
    """One disposition per supplement row, in input order. See the module docstring."""
    dev_labels = defaultdict(set)
    for st in dev_structures:
        dev_labels[st["compound_id"]].add(st["labels"][pd.ENDPOINT])
    test_groups = {c["group"] for c in compounds.values() if c["part"] == "test"}
    out, seen = [], {}
    for row in supp_rows:
        info = info_fn(row["smiles"])
        rec = {"name": row["name"], "smiles": row["smiles"], "ik": None, "ik14": None, "group": None}
        if info is None:
            out.append(dict(rec, disposition=UNPARSEABLE))
            continue
        rec.update(ik=info["ik"], ik14=info["ik14"])
        group = info["scaffold"] if info["scaffold"] != "" else f"acyclic:{info['ik14']}"
        if info["ik"] in seen:
            out.append(dict(rec, group=group, disposition=DUPLICATE, duplicate_of=seen[info["ik"]]))
            continue
        seen[info["ik"]] = row["name"]
        match = compounds.get(info["ik14"])
        if match is not None and match["part"] == "test":
            out.append(dict(rec, group=match["group"], disposition=IN_TEST))
        elif match is not None:
            disposition = CONFLICT if 1 in dev_labels[info["ik14"]] else ALREADY_NEG
            out.append(dict(rec, group=match["group"], disposition=disposition))
        elif group in test_groups:
            out.append(dict(rec, group=group, disposition=TEST_GROUP))
        else:
            out.append(dict(rec, group=group, disposition=ADDED))
    return out


def assign_new_folds(new_compounds: dict, dev_assignment: dict, dev_groups: dict, seed: int) -> dict:
    """Folds for new compounds in one repetition: whole groups.

    new_compounds: compound_id -> group. dev_assignment: existing compound_id -> fold (1-based).
    dev_groups: existing compound_id -> group. A new compound whose group already has development members
    joins that group's fold; a new group goes to the currently smallest fold (seeded group order).
    """
    group_fold = {}
    for cid, fold in dev_assignment.items():
        group_fold.setdefault(dev_groups[cid], fold)
    sizes = defaultdict(int)
    for fold in dev_assignment.values():
        sizes[fold] += 1
    k = max(dev_assignment.values())
    members = defaultdict(list)
    for cid, group in sorted(new_compounds.items()):
        members[group].append(cid)
    out = {}
    names = sorted(members)
    for i in np.random.default_rng(int(seed)).permutation(len(names)):
        group = names[i]
        if group not in group_fold:
            group_fold[group] = min(range(1, k + 1), key=lambda f: (sizes[f], f))
        for cid in members[group]:
            out[cid] = group_fold[group]
            sizes[group_fold[group]] += 1
    return out


def _sha_check(role, path, expected):
    actual = td.sha256_file(path)
    if actual != expected:
        raise SuppError(f"{role} hash mismatch: {actual} != {expected}")
    return actual


def run_build(args, info_fn=sd.structure_info) -> dict:
    cfg = td.read_json(args.config)
    split_dir = Path(args.base_split_dir)
    hashes = {
        "supplement": _sha_check("supplement", args.supplement, args.supplement_sha256),
        "base_structures_dev": _sha_check("structures_dev", split_dir / "structures_dev.csv", args.base_structures_dev_sha256),
        "base_folds": _sha_check("dev_fold_assignments", split_dir / "dev_fold_assignments.csv", args.base_folds_sha256),
        "base_structures_test": _sha_check("structures_test", split_dir / "structures_test.csv", args.base_structures_test_sha256),
        "base_compounds": _sha_check("compounds", split_dir / "compounds.csv", args.base_compounds_sha256),
        "pool": _sha_check("pool", args.pool_csv, cfg["pool_overlap_reference"]["sha256"]),
        "pgp_source": cfg["sources"]["pgp"]["sha256"],
    }
    out_dir = tr.new_output_dir(args.out_dir)
    supp = read_supplement(args.supplement)
    compounds = read_compounds(split_dir / "compounds.csv")
    dev = pd.read_structures(split_dir / "structures_dev.csv")
    dispositions = classify(supp, compounds, dev, info_fn)
    added = [d for d in dispositions if d["disposition"] == ADDED]
    if not added:
        raise SuppError("No supplement drug survives; nothing to add.")
    pool_ik14 = set()
    for row in td.read_csv_rows(args.pool_csv):
        info = info_fn(row["SMILES"])
        if info is not None:
            pool_ik14.add(info["ik14"])
    new_structs = [{"ik": d["ik"], "compound_id": d["ik14"], "SMILES": d["smiles"], "group": d["group"],
                    "in_pool": 1 if d["ik14"] in pool_ik14 else 0, "name": d["name"],
                    "labels": {pd.ENDPOINT: 0}} for d in sorted(added, key=lambda d: d["ik"])]
    if len({s["compound_id"] for s in new_structs}) != len(new_structs):
        raise SuppError("Two surviving supplement drugs share a connectivity block; resolve before adding.")
    dev_groups = {cid: c["group"] for cid, c in compounds.items() if c["part"] == "dev"}
    folds = sd.read_folds(split_dir / "dev_fold_assignments.csv")
    sp = cfg["split"]
    new_groups = {s["compound_id"]: s["group"] for s in new_structs}
    new_folds = {rep: assign_new_folds(new_groups, folds[rep], dev_groups, sp["dev_fold_seed_base"] + rep)
                 for rep in sorted(folds)}
    all_dev = dev + new_structs
    combined = {rep: {**folds[rep], **new_folds[rep]} for rep in folds}
    support = pd.fold_support(all_dev, combined, sp["dev_folds"])
    bad = pd.check_fold_support(support)
    if bad:
        raise SuppError(f"{len(bad)} development validation folds lack a class: {bad[:3]}")
    td.write_csv_exclusive(out_dir / "structures_dev.csv", pd.STRUCTURE_COLUMNS, [pd.structure_record(s) for s in all_dev])
    shutil.copyfile(split_dir / "structures_test.csv", out_dir / "structures_test.csv")
    if td.sha256_file(out_dir / "structures_test.csv") != hashes["base_structures_test"]:
        raise SuppError("The sealed holdout copy is not byte-identical.")
    td.write_csv_exclusive(
        out_dir / "dev_fold_assignments.csv", pd.FOLD_COLUMNS,
        [{"repetition": rep, "compound_id": cid, "fold": fold}
         for rep, assignment in sorted(combined.items()) for cid, fold in sorted(assignment.items())])
    rows = td.read_csv_rows(split_dir / "compounds.csv")
    for s in new_structs:
        rows.append({"compound_id": s["compound_id"], "group": s["group"], "part": "dev", "n_structures": 1,
                     "in_pool": s["in_pool"]})
    td.write_csv_exclusive(out_dir / "compounds.csv", sd.COMPOUND_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "dev_fold_support.csv", ("repetition", "fold", "validation", "validation_pos"), support)
    counts = defaultdict(int)
    for d in dispositions:
        counts[d["disposition"]] += 1
    n_pos = sum(s["labels"][pd.ENDPOINT] for s in all_dev)
    report = {"decision": "D057", "mode": "build", "n_supplement": len(supp), "counts": dict(counts),
              "dispositions": dispositions, "dev_before": {"n": len(dev), "positives": sum(s["labels"][pd.ENDPOINT] for s in dev)},
              "dev_after": {"n": len(all_dev), "positives": n_pos, "prevalence": n_pos / len(all_dev)},
              "fold_support": {"n_min": min(r["validation"] for r in support), "n_max": max(r["validation"] for r in support),
                               "pos_min": min(r["validation_pos"] for r in support), "pos_max": max(r["validation_pos"] for r in support)},
              "sealed_holdout": "membership unchanged; structures_test.csv is a byte-identical copy",
              "provenance": hashes,
              "script_sha256": td.sha256_file(__file__), "data_script_sha256": td.sha256_file(SCRIPT_DIR / "pgp_data.py")}
    td.write_json_exclusive(out_dir / "supplement_report.json", report)
    sums = {n: td.sha256_file(out_dir / n) for n in (
        "structures_dev.csv", "structures_test.csv", "dev_fold_assignments.csv", "compounds.csv",
        "dev_fold_support.csv", "supplement_report.json")}
    with open(out_dir / "SHA256SUMS", "x") as handle:
        for name, digest in sums.items():
            handle.write(f"{digest}  {name}\n")
    report["output_sha256"] = sums
    return report


def run_panel_input(args, info_fn=sd.structure_info) -> dict:
    report = td.read_json(args.report)
    _sha_check("supplement_report", args.report, args.report_sha256)
    entered = {d["ik14"]: d["name"] for d in report["dispositions"] if d["disposition"] == ADDED}
    prev = pd_read_panel(args.panel_csv)
    keep, removed = [], []
    for row in prev:
        info = info_fn(row["smiles"])
        if info is not None and info["ik14"] in entered:
            removed.append({"panel_name": row["name"], "supplement_name": entered[info["ik14"]]})
        else:
            keep.append(row)
    if not keep:
        raise SuppError("No panel drug remains.")
    out = Path(args.out_csv)
    td.write_csv_exclusive(out, ("name", "smiles"), keep)
    return {"kept": [r["name"] for r in keep], "removed": removed, "out_sha256": td.sha256_file(out)}


ARM_MODEL = {
    "B": "LightGBM classifier on Morgan ECFP4 fingerprints, radius 2, 2048 bits (TDI arm 3 parameters, 300 trees)",
    "C": "LightGBM classifier on the 600-dimensional frozen updated-T121 encoder embedding (TDI arm 2 parameters, 300 trees)",
    "D": "Single-output Chemprop-style head (one live output, three masked) on the frozen updated-T121 encoder embedding",
}


def run_freeze(args) -> dict:
    """pgp_winners_v2.json: winner, arm-to-model mapping, frozen threshold and provenance hashes."""
    cfg = td.read_json(args.config)
    cfg_sha = _sha_check("config", args.config, args.config_sha256)
    race_dir = Path(args.race_dir)
    race_sha = _sha_check("race summary", race_dir / "pgp_race_summary.json", args.race_summary_sha256)
    race = td.read_json(race_dir / "pgp_race_summary.json")
    thr_sha = _sha_check("threshold report", args.threshold_report, args.threshold_report_sha256)
    thr = td.read_json(args.threshold_report)
    rep_sha = _sha_check("supplement report", args.supplement_report, args.supplement_report_sha256)
    split_dir = Path(args.pgp_split_dir)
    split_hashes = {name: td.sha256_file(split_dir / name) for name in
                    ("structures_dev.csv", "dev_fold_assignments.csv", "compounds.csv", "structures_test.csv")}
    if race["fine_tune_trigger"]["triggered"]:
        raise SuppError("The fine-tune trigger fired; report and stop, nothing is frozen.")
    result = thr["result"]
    if result["status"] != "ok":
        raise SuppError(f"Threshold status is {result['status']!r}; nothing is frozen.")
    winner = race["selection"]["label"]
    if thr["arm_label"] != winner:
        raise SuppError(f"The threshold was chosen for arm {thr['arm_label']!r}, not the race winner {winner!r}.")
    if race["test_file_loaded"] is not False:
        raise SuppError("The race summary does not state that the test file was never loaded.")
    l2 = race["summary"]["A"]["l2"]
    models = {"A": f"Logistic regression (L2, balanced class weights, selected l2 = {l2:g}) on the 600-dimensional "
                   "frozen updated-T121 encoder embedding", **ARM_MODEL}
    out = {
        "config_version": "pgp_winners_v2", "decision": "D057",
        "status": ("winner and development threshold frozen from the 75-member development matrix with the "
                   "substrate-negative supplement; this file authorizes no run and no test scoring"),
        "winner": winner, "arm_to_model": models,
        "winner_model": f"Arm {winner}: {models[winner]}; scored as the mean over the 75 development-matrix members",
        "lightgbm_params": cfg["arms"]["C"]["params"],
        "threshold": {
            "value": result["threshold"], "status": "ok", "rule": result["rule"],
            "target_precision": result["target_precision"], "recall_floor": result["recall_floor"],
            "development_precision": result["precision"], "development_recall": result["recall"],
            "n_flagged": result["n_flagged"], "tp": result["tp"], "n": result["n"], "n_pos": result["n_pos"],
            "score": f"mean over the 15 members that held a development structure out, arm {winner}",
            "report": str(args.threshold_report), "report_sha256": thr_sha,
            "note": "flag an inhibitor when the score is at or above the value; chosen on development data only (D056 section 6)"},
        "supplement": {"report": str(args.supplement_report), "report_sha256": rep_sha,
                       "file_sha256": td.sha256_file(args.supplement) if args.supplement else None},
        "development_data": {"directory": str(split_dir), "sha256": split_hashes},
        "race": {
            "directory": str(race_dir), "summary_file": "pgp_race_summary.json", "summary_sha256": race_sha,
            "member_metrics_sha256": td.sha256_file(race_dir / "pgp_race_member_metrics.csv"),
            "val_predictions_sha256": td.sha256_file(race_dir / "pgp_race_val_predictions.csv"),
            "config_sha256": cfg_sha, "script_sha256": td.sha256_file(SCRIPT_DIR / "pgp_run.py"),
            "freeze_script_sha256": td.sha256_file(__file__), "n_members": race["n_members"],
            "rule": "highest mean per-member validation AUPRC; an exact tie goes to the earlier (simpler) arm in the order A, B, C, D",
            "mean_auprc_selection_biased": race["selection"]["all_candidate_means"],
            "mean_prevalence": race["selection"]["mean_prevalence"],
            "arm_a_l2_selected_not_a_winner": l2, "fine_tune_trigger": race["fine_tune_trigger"],
            "note": "development-matrix numbers are selection-biased; the sealed test score is the unbiased figure; the test partition was never loaded"},
    }
    td.write_json_exclusive(Path(args.out_json), out)
    return {"winner": winner, "threshold": result["threshold"], "precision": result["precision"],
            "recall": result["recall"], "n_flagged": result["n_flagged"], "out_sha256": td.sha256_file(args.out_json)}


def pd_read_panel(path) -> list:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != ("name", "smiles"):
            raise SuppError("The panel input must have exactly the columns name and smiles.")
        return [{"name": r["name"], "smiles": r["smiles"]} for r in reader]


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    build = sub.add_parser("build", help="add surviving supplement negatives to the development side; no model")
    for name in ("config", "supplement", "supplement-sha256", "base-split-dir", "base-structures-dev-sha256",
                 "base-folds-sha256", "base-structures-test-sha256", "base-compounds-sha256", "pool-csv", "out-dir"):
        build.add_argument(f"--{name}", required=True)
    frz = sub.add_parser("freeze", help="write pgp_winners_v2.json from the v2 race and threshold outputs")
    for name in ("config", "config-sha256", "race-dir", "race-summary-sha256", "threshold-report",
                 "threshold-report-sha256", "supplement-report", "supplement-report-sha256", "supplement",
                 "pgp-split-dir", "out-json"):
        frz.add_argument(f"--{name}", required=True)
    panel = sub.add_parser("panel-input", help="drop panel drugs that entered the supplement from a panel input")
    for name in ("panel-csv", "report", "report-sha256", "out-csv"):
        panel.add_argument(f"--{name}", required=True)
    args = parser.parse_args(argv)
    if args.mode == "build":
        result = run_build(args)
        print(json.dumps({"counts": result["counts"], "dev_after": result["dev_after"], "fold_support": result["fold_support"],
                          "excluded": [{"name": d["name"], "why": d["disposition"]} for d in result["dispositions"]
                                       if d["disposition"] != ADDED],
                          "output_sha256": result["output_sha256"]}))
    elif args.mode == "freeze":
        print(json.dumps(run_freeze(args)))
    else:
        print(json.dumps(run_panel_input(args)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
