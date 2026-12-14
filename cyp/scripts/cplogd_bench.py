"""cpLogD v2.0 offline benchmark on the frozen PPB development structures (Tripwire-CYP-016, feasibility pass).

No PPB model is fitted here and no sealed-test file is read. Three modes:

  prepare        Reads the hash-verified frozen development structures (`ppb_data.read_structures`) and writes the
                 inference input (ik, SMILES; no labels) plus a manifest. Only development structures are written.
  audit-overlap  Classifies each development structure against the cpLogD repo's published training and validation
                 sets (read-only inputs, hash-verified). Confirmed overlap needs the full InChIKey in the training
                 set; a connectivity-block-only or parent-fragment-only match is reported as unknown; absence from the
                 training set is non-overlap, up to the reported number of unparsed training rows.
  score          Reads the CoreHPC predictions (ik, http code, JSON body; every failure is kept), the pinned AstraZeneca
                 logD records (CHEMBL3301363) and the overlap table. Reports coverage and failures by binding band,
                 and the benchmark of predicted against measured logD on matched development structures.

Matching rule (measured logD): InChIKey connectivity block (first 14 characters), the same identity used elsewhere in
D059. Duplicate rule: the median of all AstraZeneca records that share a block; blocks whose records spread by more
than 0.5 are flagged and results are also given without them (descriptive, not a gate). Values at the documented
assay limits (-1.5, 4.5) are flagged and results are also given without them. Predictor intervals are descriptive
and are not assay error bars. The published 0.315 RMSEP is against calculated logD, not these measurements.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import ppb_data as pd  # noqa: E402
import ppb_run as pr  # noqa: E402
import ppb_weighted as pw  # noqa: E402
import tdi_data as td  # noqa: E402

AZ_LIMITS = (-1.5, 4.5)           # documented assay range
CONFLICT_SPREAD = 0.5             # descriptive flag, not a gate
TOP_MISSES = 10
CLASSES = ("exact_in_training", "unknown_block_only", "unknown_parent_only", "non_overlap_confirmed")


class BenchStop(RuntimeError):
    pass


# ---------------------------------------------------------------------------------------- loading
def verify(role: str, path, expected: str) -> str:
    actual = td.sha256_file(path)
    if actual != expected:
        raise BenchStop(f"{role} hash mismatch: {actual} != {expected}")
    return actual


def load_dev(split_dir, expected_sha256: str) -> list:
    path = Path(split_dir) / "structures_dev.csv"
    verify("structures_dev", path, expected_sha256)
    dev = pd.read_structures(path)
    if any(s["compound_id"] != s["ik"][:14] for s in dev):
        raise BenchStop("A development structure's compound_id is not its InChIKey connectivity block.")
    if len({s["ik"] for s in dev}) != len(dev):
        raise BenchStop("Duplicate development InChIKeys.")
    return dev


def band_of(pb: float, edges) -> int:
    return pw.band_index(pb, edges)


def group_of(s: dict, edges) -> str:
    """Reporting group: the four D059 bands; the >=99.9 band is split into below-ceiling and at-ceiling rows."""
    label = pd.bin_labels(edges)[band_of(s["pb"], edges)]
    if label == pd.bin_labels(edges)[-1]:
        return label + (" at ceiling" if s["ceiling"] else " below ceiling")
    return label


def verify_sums(directory) -> dict:
    d = Path(directory)
    sums = {}
    for line in (d / "SHA256SUMS").read_text().splitlines():
        if line.strip():
            h, name = line.split(None, 1)
            sums[name.strip().lstrip("*")] = h
    for name, h in sums.items():
        verify(name, d / name, h)
    return sums


# ------------------------------------------------------------------------------------- prepare mode
def prepare(args) -> dict:
    dev = load_dev(args.ppb_split_dir, args.structures_dev_sha256)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    for s in dev:
        if any(ch in s["SMILES"] for ch in "\t\r\n") or not s["SMILES"]:
            raise BenchStop(f"Structure {s['ik']}: SMILES is empty or has a tab or newline.")
    with open(out / "dev_input.tsv", "x", newline="") as h:
        for s in dev:
            h.write(f"{s['ik']}\t{s['SMILES']}\n")
    manifest = {"n_structures": len(dev), "source": "structures_dev.csv (frozen D059 development structures only)",
                "structures_dev_sha256": args.structures_dev_sha256,
                "dev_input_sha256": td.sha256_file(out / "dev_input.tsv"),
                "columns": ["ik", "SMILES"], "labels_included": False, "sealed_test_file_read": False,
                "script_sha256": td.sha256_file(__file__)}
    td.write_json_exclusive(out / "dev_input_manifest.json", manifest)
    return manifest


# ----------------------------------------------------------------------------------- AZ measurements
def az_records(directory) -> list:
    from rdkit import Chem

    d = Path(directory)
    verify_sums(d)
    out = []
    for f in sorted(d.glob("act_*.json")):
        for a in json.loads(f.read_text())["activities"]:
            if a["standard_type"] != "LogD7.4" or a["standard_units"] is not None or a["standard_relation"] is not None:
                raise BenchStop(f"Unexpected type, unit or relation on activity {a.get('activity_id')}.")
            if a["standard_value"] is None or not a.get("canonical_smiles"):
                raise BenchStop(f"Activity {a.get('activity_id')} has no value or structure.")
            mol = Chem.MolFromSmiles(a["canonical_smiles"])
            if mol is None:
                raise BenchStop(f"Activity {a.get('activity_id')}: SMILES does not parse.")
            ik = Chem.MolToInchiKey(mol)
            if not ik:
                raise BenchStop(f"Activity {a.get('activity_id')}: no InChIKey.")
            out.append({"molecule": a["molecule_chembl_id"], "ik": ik, "ik14": ik[:14], "value": float(a["standard_value"])})
    if not out:
        raise BenchStop("No AstraZeneca logD records.")
    return out


def collapse_by_block(records) -> dict:
    """ik14 -> median logD of all records in the block, with the count, spread and descriptive flags."""
    groups = {}
    for r in records:
        groups.setdefault(r["ik14"], []).append(r["value"])
    out = {}
    for k, v in groups.items():
        med = float(np.median(v))
        spread = float(max(v) - min(v))
        out[k] = {"median": med, "n": len(v), "spread": spread, "conflict": spread > CONFLICT_SPREAD,
                  "at_limit": med <= AZ_LIMITS[0] or med >= AZ_LIMITS[1]}
    return out


# ------------------------------------------------------------------------------------ predictions
def parse_prediction(http, body) -> dict:
    """{"ok", "mid", "lower", "upper", "reason"}; a failure keeps its reason and is never dropped."""
    fail = lambda why: {"ok": False, "mid": None, "lower": None, "upper": None, "reason": why}  # noqa: E731
    if str(http) != "200":
        return fail(f"http {http}")
    try:
        j = json.loads(body)
    except (TypeError, ValueError):
        return fail("body is not JSON")
    mid = j.get("predictionMidpoint") if isinstance(j, dict) else None
    if isinstance(mid, bool) or not isinstance(mid, (int, float)) or not math.isfinite(mid):
        return fail("no finite predictionMidpoint")
    lo, hi = j.get("lower"), j.get("upper")
    num = lambda x: float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) else None  # noqa: E731
    return {"ok": True, "mid": float(mid), "lower": num(lo), "upper": num(hi), "reason": ""}


def read_predictions(path, expected_iks) -> dict:
    rows = {}
    with open(path, newline="") as h:
        for line in h:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t", 2)
            if len(parts) != 3:
                raise BenchStop(f"Malformed predictions line: {line[:60]!r}")
            ik, http, body = parts
            if ik in rows:
                raise BenchStop(f"Duplicate prediction row for {ik}.")
            rows[ik] = parse_prediction(http, body)
    if set(rows) != set(expected_iks):
        raise BenchStop(f"Predictions cover {len(rows)} structures; the frozen development set has {len(set(expected_iks))}.")
    return rows


# ------------------------------------------------------------------------------------ overlap audit
def mol_keys(smiles: str):
    """Whole- and parent-fragment InChIKeys and formulas, or None when the SMILES does not parse."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    ik = Chem.MolToInchiKey(mol)
    if not ik:
        return None
    formula = rdMolDescriptors.CalcMolFormula(mol)
    frags = Chem.GetMolFrags(mol, asMols=True)
    if len(frags) > 1:
        parent = max(frags, key=lambda m: (m.GetNumHeavyAtoms(), Chem.MolToSmiles(m)))
        pik = Chem.MolToInchiKey(parent) or ik
        pformula = rdMolDescriptors.CalcMolFormula(parent)
    else:
        pik, pformula = ik, formula
    return {"ik": ik, "formula": formula, "parent_ik": pik, "parent_formula": pformula, "multi": len(frags) > 1}


def dev_key_table(dev) -> list:
    out = []
    for s in dev:
        k = mol_keys(s["SMILES"])
        if k is None or k["ik"] != s["ik"]:
            raise BenchStop(f"Structure {s['ik']}: SMILES does not reproduce its InChIKey.")
        out.append(k)
    return out


def scan_extract(path, smiles_column: str, keys: list, progress=None) -> dict:
    """Stream a gzip TSV; return the development keys found in it. Formula is a cheap prefilter; InChIKeys are
    computed only for rows whose whole or parent formula equals some development formula."""
    formulas = {k["formula"] for k in keys} | {k["parent_formula"] for k in keys}
    want_full = {k["ik"] for k in keys}
    want_block = {k["ik"][:14] for k in keys}
    want_pfull = {k["parent_ik"] for k in keys}
    want_pblock = {k["parent_ik"][:14] for k in keys}
    found = {"full": set(), "block": set(), "parent_full": set(), "parent_block": set()}
    n = bad = cand = 0
    with gzip.open(path, "rt", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        if smiles_column not in (reader.fieldnames or []):
            raise BenchStop(f"Column {smiles_column!r} not in {reader.fieldnames}.")
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdMolDescriptors

        RDLogger.DisableLog("rdApp.*")
        for row in reader:
            n += 1
            if progress and n % 250000 == 0:
                progress(n)
            mol = Chem.MolFromSmiles(row[smiles_column])
            if mol is None:
                bad += 1
                continue
            f = rdMolDescriptors.CalcMolFormula(mol)
            pf, pmol = f, mol
            if "." in row[smiles_column]:
                frags = Chem.GetMolFrags(mol, asMols=True)
                if len(frags) > 1:
                    pmol = max(frags, key=lambda m: (m.GetNumHeavyAtoms(), Chem.MolToSmiles(m)))
                    pf = rdMolDescriptors.CalcMolFormula(pmol)
            if f not in formulas and pf not in formulas:
                continue
            cand += 1
            ik = Chem.MolToInchiKey(mol)
            if ik:
                if ik in want_full:
                    found["full"].add(ik)
                if ik[:14] in want_block:
                    found["block"].add(ik[:14])
            pik = Chem.MolToInchiKey(pmol) if pmol is not mol else ik
            if pik:
                if pik in want_pfull:
                    found["parent_full"].add(pik)
                if pik[:14] in want_pblock:
                    found["parent_block"].add(pik[:14])
    return {"found": found, "n_rows": n, "n_unparsed": bad, "n_formula_candidates": cand}


def classify(key: dict, found: dict) -> str:
    """Training-set class of one development structure (found: the sets returned by scan_extract on the training set)."""
    if key["ik"] in found["full"]:
        return "exact_in_training"
    if key["ik"][:14] in found["block"]:
        return "unknown_block_only"
    if key["parent_ik"] in found["parent_full"] or key["parent_ik"][:14] in found["parent_block"]:
        return "unknown_parent_only"
    return "non_overlap_confirmed"


def audit_overlap(args) -> dict:
    dev = load_dev(args.ppb_split_dir, args.structures_dev_sha256)
    verify("training_set", args.training_set, args.training_set_sha256)
    verify("validation_set", args.validation_set, args.validation_set_sha256)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    keys = dev_key_table(dev)
    t0 = time.time()
    tr = scan_extract(args.training_set, args.smiles_column, keys,
                      progress=lambda n: print(f"  training rows scanned: {n}", file=sys.stderr, flush=True))
    va = scan_extract(args.validation_set, args.smiles_column, keys)
    rows, counts = [], {c: 0 for c in CLASSES}
    for s, k in zip(dev, keys):
        c = classify(k, tr["found"])
        counts[c] += 1
        rows.append({"ik": s["ik"], "class_training": c, "multi_fragment": int(k["multi"]),
                     "in_validation_exact": int(k["ik"] in va["found"]["full"]),
                     "in_validation_block": int(k["ik"][:14] in va["found"]["block"])})
    td.write_csv_exclusive(out / "overlap_by_structure.csv",
                           ("ik", "class_training", "multi_fragment", "in_validation_exact", "in_validation_block"), rows)
    summary = {"n_dev": len(dev), "class_counts": counts,
               "training": {k: tr[k] for k in ("n_rows", "n_unparsed", "n_formula_candidates")},
               "validation": {k: va[k] for k in ("n_rows", "n_unparsed", "n_formula_candidates")},
               "validation_exact_matches": sum(r["in_validation_exact"] for r in rows),
               "input_sha256": {"structures_dev": args.structures_dev_sha256, "training_set": args.training_set_sha256,
                                "validation_set": args.validation_set_sha256},
               "scan_seconds": time.time() - t0, "script_sha256": td.sha256_file(__file__),
               "caveats": ["Confirmed overlap means the full InChIKey of the development structure is in the published "
                           "training_set.csv.gz; the deployed model.jar is not proven to have been trained from that exact file.",
                           "Non-overlap is up to the unparsed training rows reported above.",
                           "unknown_* classes: same connectivity block or parent fragment, but a different stereo/charge "
                           "layer or a salt form; the model's own standardization is not stated."],
               "sealed_test_file_read": False}
    td.write_json_exclusive(out / "overlap_summary.json", summary)
    return summary


# ---------------------------------------------------------------------------------------- scoring
def metrics(y, p) -> dict:
    return pd.regression_metrics(y, p)


def spearman(a, b):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    if len(a) < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return None
    from scipy.stats import spearmanr

    r = float(spearmanr(a, b).statistic)
    return r if math.isfinite(r) else None


def coverage_table(dev, preds, edges) -> list:
    groups = {}
    for s in dev:
        g = groups.setdefault(group_of(s, edges), {"n": 0, "n_predicted": 0, "failures": {}})
        g["n"] += 1
        p = preds[s["ik"]]
        if p["ok"]:
            g["n_predicted"] += 1
        else:
            g["failures"][p["reason"]] = g["failures"].get(p["reason"], 0) + 1
    order = [lab for lab in pd.bin_labels(edges)]
    top = order[-1]
    ordered = order[:-1] + [top + " below ceiling", top + " at ceiling"]
    return [{"group": k, **groups[k]} for k in ordered if k in groups]


def matched_rows(dev, preds, az, overlap, edges) -> list:
    rows = []
    for s in dev:
        p, m = preds[s["ik"]], az.get(s["compound_id"])
        if not p["ok"] or m is None:
            continue
        rows.append({"ik": s["ik"], "name": s["name"], "pb": s["pb"], "ceiling": s["ceiling"], "group": group_of(s, edges),
                     "measured": m["median"], "n_az_records": m["n"], "az_spread": m["spread"], "az_conflict": m["conflict"],
                     "az_at_limit": m["at_limit"], "predicted": p["mid"], "lower": p["lower"], "upper": p["upper"],
                     "error": p["mid"] - m["median"], "overlap_class": overlap[s["ik"]]["class_training"],
                     "in_validation_exact": overlap[s["ik"]]["in_validation_exact"], "log10_fu": s["labels"][pd.ENDPOINT]})
    return rows


def summarize_matched(rows) -> dict:
    def block(sel):
        if not sel:
            return {"n": 0}
        m = metrics([r["measured"] for r in sel], [r["predicted"] for r in sel])
        m["n_blocks"] = len({r["ik"][:14] for r in sel})
        return m

    out = {"all": block(rows)}
    out["without_conflict_blocks"] = block([r for r in rows if not r["az_conflict"]])
    out["without_values_at_assay_limits"] = block([r for r in rows if not r["az_at_limit"]])
    out["without_both"] = block([r for r in rows if not r["az_conflict"] and not r["az_at_limit"]])
    out["by_group"] = {g: block([r for r in rows if r["group"] == g]) for g in sorted({r["group"] for r in rows})}
    out["by_overlap_class"] = {c: block([r for r in rows if r["overlap_class"] == c]) for c in CLASSES
                               if any(r["overlap_class"] == c for r in rows)}
    return out


def largest_misses(rows, k: int = TOP_MISSES) -> list:
    return sorted(rows, key=lambda r: -abs(r["error"]))[:k]


def signal_check(dev, preds, az, edges) -> dict:
    """Descriptive only: rank correlation of predicted and of measured logD with log10 fu on the development
    structures, overall and per group. Not a selection gate; no threshold is set from it."""
    def rho(sel, key):
        return spearman([r[key] for r in sel], [r["y"] for r in sel])

    pred_rows = [{"g": group_of(s, edges), "y": s["labels"][pd.ENDPOINT], "pred": preds[s["ik"]]["mid"]}
                 for s in dev if preds[s["ik"]]["ok"]]
    meas_rows = [{"g": group_of(s, edges), "y": s["labels"][pd.ENDPOINT], "meas": az[s["compound_id"]]["median"]}
                 for s in dev if s["compound_id"] in az]
    return {"predicted_logd_vs_log10fu_spearman": {"all": rho(pred_rows, "pred"),
            **{g: rho([r for r in pred_rows if r["g"] == g], "pred") for g in sorted({r["g"] for r in pred_rows})}},
            "measured_logd_vs_log10fu_spearman": {"all": rho(meas_rows, "meas"),
            **{g: rho([r for r in meas_rows if r["g"] == g], "meas") for g in sorted({r["g"] for r in meas_rows})}},
            "n_predicted": len(pred_rows), "n_measured": len(meas_rows)}


MATCHED_COLUMNS = ("ik", "name", "pb", "ceiling", "group", "measured", "n_az_records", "az_spread", "az_conflict",
                   "az_at_limit", "predicted", "lower", "upper", "error", "overlap_class", "in_validation_exact", "log10_fu")


def score(args) -> dict:
    dev = load_dev(args.ppb_split_dir, args.structures_dev_sha256)
    cfg = pr.load_config(args.config, args.config_sha256)
    edges = cfg["reporting"]["bins_percent_bound"]
    verify("predictions", args.predictions, args.predictions_sha256)
    verify("overlap_csv", args.overlap_csv, args.overlap_csv_sha256)
    preds = read_predictions(args.predictions, [s["ik"] for s in dev])
    sums = verify_sums(args.az_dir)
    az = collapse_by_block(az_records(args.az_dir))
    overlap = {r["ik"]: r for r in td.read_csv_rows(args.overlap_csv)}
    if set(overlap) != {s["ik"] for s in dev}:
        raise BenchStop("The overlap table does not cover exactly the development structures.")
    for r in overlap.values():
        r["in_validation_exact"] = int(r["in_validation_exact"])
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)
    cov = coverage_table(dev, preds, edges)
    rows = matched_rows(dev, preds, az, overlap, edges)
    az_cov = []
    for g in [c["group"] for c in cov]:
        sel = [s for s in dev if group_of(s, edges) == g]
        az_cov.append({"group": g, "n": len(sel), "with_measured_logd": sum(1 for s in sel if s["compound_id"] in az),
                       "matched_with_prediction": sum(1 for s in sel if s["compound_id"] in az and preds[s["ik"]]["ok"])})
    tail = [r for r in rows if r["group"].startswith(">=")]
    width = {}
    for g in sorted({r["group"] for r in rows}):
        w = [r["upper"] - r["lower"] for r in rows if r["group"] == g and r["lower"] is not None and r["upper"] is not None]
        width[g] = float(np.mean(w)) if w else None
    td.write_csv_exclusive(out / "cplogd_benchmark_matched.csv", MATCHED_COLUMNS, rows)
    summary = {"n_dev": len(dev), "band_edges": edges, "coverage_by_group": cov, "measured_logd_coverage_by_group": az_cov,
               "n_matched": len(rows), "n_az_blocks": len(az),
               "benchmark": summarize_matched(rows), "largest_misses": largest_misses(rows),
               "tail_rows_with_measured_logd": tail, "mean_interval_width_by_group_descriptive": width,
               "signal_check_descriptive": signal_check(dev, preds, az, edges),
               "failed_structures": [{"ik": k, "reason": v["reason"]} for k, v in preds.items() if not v["ok"]],
               "input_sha256": {"structures_dev": args.structures_dev_sha256, "predictions": args.predictions_sha256,
                                "overlap_csv": args.overlap_csv_sha256, "config": args.config_sha256, "az_logd": sums},
               "script_sha256": td.sha256_file(__file__), "sealed_test_file_read": False,
               "note": "Published MAE and RMSE (0.18, 0.315) are against calculated logD; the benchmark here is against "
                       "assay measurements. Predictor intervals are descriptive, not assay error bars. Five tail rows can "
                       "expose a problem but cannot establish tail reliability."}
    td.write_json_exclusive(out / "cplogd_benchmark_summary.json", summary)
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    common = [("ppb-split-dir", str), ("structures-dev-sha256", str), ("out-dir", str)]
    p = sub.add_parser("prepare")
    a = sub.add_parser("audit-overlap")
    s = sub.add_parser("score")
    for sp in (p, a, s):
        for name, typ in common:
            sp.add_argument(f"--{name}", required=True, type=typ)
    for name in ("training-set", "training-set-sha256", "validation-set", "validation-set-sha256", "smiles-column"):
        a.add_argument(f"--{name}", required=True)
    for name in ("config", "config-sha256", "predictions", "predictions-sha256", "az-dir", "overlap-csv", "overlap-csv-sha256"):
        s.add_argument(f"--{name}", required=True)
    args = parser.parse_args(argv)
    result = {"prepare": prepare, "audit-overlap": audit_overlap, "score": score}[args.mode](args)
    print(json.dumps(result, default=str)[:6000])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
