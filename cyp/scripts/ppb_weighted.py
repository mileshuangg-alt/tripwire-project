"""Band-weighted arm C for the PPB head: a paired development-only comparison (D060, Tripwire-CYP-016).

Question. Arm C (LightGBM regression on the frozen updated-T121 embedding, D059 winner of the race) overpredicts fu
for strongly bound compounds. Does inverse-band-frequency weighting of the training rows help, judged on paired
held-out development predictions? This module changes nothing frozen: `ppb_data.py`, `ppb_head.py`, `ppb_run.py`, the
config and the race outputs are untouched and are only read or imported.

Weights. For each member, on that member's training fold only: rows are placed in the four D059 reporting bands by
their measured percent bound, and a row's weight is N / (K * n_band), N the training-fold size, K = 4 the number of
bands, n_band the number of training rows in its band. The weights sum to N. A band that is empty in a training fold
stops the run. Weights use measured values of training rows only; held-out rows are never weighted or looked at.
LightGBM receives them as `sample_weight`; every frozen parameter is as in the race (300 trees, same seed, no early
stopping), and validation is scored unweighted exactly as in the race.

Control. The same run refits unweighted C and requires it to reproduce the saved race predictions of arm C within
the command-line tolerance; otherwise it stops, because the pairing would not be sound.

Judgment (D060). Per member, weighted minus unweighted validation MAE on log10 fu, overall and per band. Weighted C
is preferred only if (a) the mean paired overall MAE is lower, (b) the mean paired MAE is lower in both the 99-<99.9
and the >=99.9 bands, and (c) the mean paired MAE in the 90-<99 band is no worse. Otherwise unweighted C stays. A
band with no held-out structure in a member is left out of that band's mean (the count is reported). This is
a development result and is selection-biased; it opens no sealed-test file and scores nothing sealed.
"""
from __future__ import annotations

import argparse
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import ppb_data as pd  # noqa: E402
import ppb_head as ph  # noqa: E402
import ppb_run as pr  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

WStop = sr.SubStop
ARM = "C"
N_BANDS = 4

MEMBER_COLUMNS = ("cell_index", "repetition", "fold", "seed", "variant", "n_train", "n_val", "mae", "rmse", "r2",
                  "spearman", "bias", "mae_b0", "n_b0", "mae_b1", "n_b1", "mae_b2", "n_b2", "mae_b3", "n_b3")
PRED_COLUMNS = ("cell_index", "ik", "pb", "y", "p_weighted", "p_unweighted_refit", "p_saved_c")
NOTE = ("Development result, selection-biased, from 26 structures in the >=99.9 band; it is not a sealed-test "
        "score. SDs are descriptive across members; folds overlap.")


# ---------------------------------------------------------------------------------------- weights
def band_index(pb: float, edges) -> int:
    return pd.bin_labels(edges).index(pd.bin_of(pb, edges))


def band_weights(pb_values, edges):
    """Inverse band frequency over the training rows: w = N / (4 * n_band). Returns (weights, info)."""
    if len(pd.bin_labels(edges)) != N_BANDS:
        raise WStop(f"The weighting is defined for {N_BANDS} bands; got {len(pd.bin_labels(edges))}.")
    idx = np.array([band_index(v, edges) for v in pb_values], dtype=int)
    n = len(idx)
    counts = np.bincount(idx, minlength=N_BANDS)
    if n == 0 or (counts == 0).any():
        raise WStop(f"A band is empty in the training fold: counts {counts.tolist()}.")
    per_band = n / (N_BANDS * counts.astype(np.float64))
    w = per_band[idx]
    if not (np.isfinite(w).all() and (w > 0).all()) or abs(float(w.sum()) - n) > 1e-8 * n:
        raise WStop("Weights must be positive, finite and sum to N.")
    ess = float(w.sum() ** 2 / np.sum(w ** 2))
    labels = pd.bin_labels(edges)
    return w, {"n_train": n, "band_counts": dict(zip(labels, counts.tolist())),
               "band_weights": dict(zip(labels, [float(x) for x in per_band])),
               "weight_sum": float(w.sum()), "effective_sample_size": ess}


def fit_weighted_lgbm(params: dict, x, y, w, seed: int, n_jobs) -> dict:
    """Arm C's LightGBM regression with sample weights; weights of one reproduce `ph.fit_lgbm_regressor` to rounding."""
    ta.validate_spec({"kind": "lgbm_embedding", "params": params})
    if params.get("objective") != "regression":
        raise WStop("The weighted arm needs objective 'regression'.")
    if n_jobs is None or int(n_jobs) < 1:
        raise WStop("LightGBM heads need an explicit positive thread count.")
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    if x.ndim != 2 or y.shape != (x.shape[0],) or w.shape != y.shape:
        raise WStop("Bad shapes for the weighted fit.")
    if not (np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(w).all()) or (w <= 0).any():
        raise WStop("Non-finite inputs or non-positive weights.")
    import lightgbm as lgb

    model = lgb.LGBMRegressor(**params, random_state=int(seed), n_jobs=int(n_jobs), verbose=-1)
    model.fit(x, y, sample_weight=w)

    def predict(f):
        f = np.asarray(f, dtype=np.float64)
        if f.ndim != 2 or f.shape[1] != x.shape[1]:
            raise WStop(f"Feature shape {f.shape} does not match the fitted head ({x.shape[1]}).")
        return model.predict(f).astype(np.float64)

    return {"predict": predict}


# --------------------------------------------------------------------------- metrics and judgment
def band_maes(pb, y, p, edges) -> dict:
    """band index -> {"n", "mae"} (mae None when the band is empty)."""
    pb, y, p = (np.asarray(a, dtype=np.float64) for a in (pb, y, p))
    idx = np.array([band_index(v, edges) for v in pb], dtype=int) if len(pb) else np.array([], dtype=int)
    out = {}
    for b in range(N_BANDS):
        sel = idx == b
        out[b] = {"n": int(sel.sum()), "mae": float(np.mean(np.abs(p[sel] - y[sel]))) if sel.any() else None}
    return out


def check_refit(saved: dict, refit: dict, tolerance: float) -> float:
    """The unweighted refit must reproduce the saved arm-C predictions; returns the maximum absolute difference."""
    if set(saved) != set(refit):
        raise WStop(f"Refit covers {len(refit)} structures; the saved predictions cover {len(saved)}.")
    worst = max((abs(saved[k] - refit[k]) for k in saved), default=0.0)
    if worst > tolerance:
        raise WStop(f"The unweighted refit differs from the saved arm-C predictions by {worst} (> {tolerance}).")
    return float(worst)


def paired_summary(members) -> dict:
    """members: dicts with cell_index, mae_w, mae_u and bands {b: {"n", "mae_w", "mae_u"}}. Differences are
    weighted minus unweighted, so a negative value means weighted C is better."""
    if not members:
        raise WStop("No members.")

    def stats(diffs):
        s = td.mean_sd(diffs)
        s["members_better"] = sum(1 for d in diffs if d < 0)
        return s

    overall = stats([m["mae_w"] - m["mae_u"] for m in members])
    bands = {}
    for b in range(N_BANDS):
        diffs = [m["bands"][b]["mae_w"] - m["bands"][b]["mae_u"] for m in members if m["bands"][b]["n"] > 0]
        bands[b] = stats(diffs) if diffs else {"n_defined": 0, "mean": None, "sd": None, "members_better": 0}
    return {"overall": overall, "bands": bands}


def preference(paired: dict) -> dict:
    """D060 rule: (a) lower overall; (b) lower in the 99-<99.9 and >=99.9 bands; (c) 90-<99 band no worse."""
    o, b = paired["overall"]["mean"], paired["bands"]
    a_ok = o is not None and o < 0
    b_ok = all(b[i]["mean"] is not None and b[i]["mean"] < 0 for i in (2, 3))
    c_ok = b[1]["mean"] is not None and b[1]["mean"] <= 0
    return {"a_overall_lower": bool(a_ok), "b_both_high_bands_lower": bool(b_ok), "c_bulk_band_no_worse": bool(c_ok),
            "weighted_preferred": bool(a_ok and b_ok and c_ok),
            "rule": "weighted C is preferred only if all three clauses hold; otherwise unweighted C stays"}


# ----------------------------------------------------------------------------------------- the run
def read_saved_c(path, expected_sha256) -> dict:
    sr.verify_hash("saved race predictions", path, expected_sha256)
    out = {}
    for r in td.read_csv_rows(path):
        if r["arm"] == ARM:
            out[(int(r["cell_index"]), r["ik"])] = float(r["p"])
    if not out:
        raise WStop("The saved race predictions hold no arm-C rows.")
    return out


def run_weighted(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise WStop("The weighted-C comparison on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = pr.load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = pr.load_dev(args, cfg)
    saved = read_saved_c(args.saved_predictions, args.saved_predictions_sha256)
    hashes["saved_race_predictions"] = args.saved_predictions_sha256
    edges = cfg["reporting"]["bins_percent_bound"]
    params = cfg["arms"][ARM]["params"]
    members = sr.select_members(args, cfg, tp)
    if args.timing_only_cell is not None:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise WStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
    ops = tp.load_ops() if ops is None else ops
    ordered = sorted({s["SMILES"] for s in dev})
    import lightgbm

    rows, preds, paired_in, weight_records, worst_refit, started = [], [], [], [], 0.0, time.time()
    seconds = []
    for member in members:
        t0 = time.time()
        emb = sr.embed_member(ops, builder, member, args, ordered, tp)
        train, val = sr.split_by_fold(dev, folds, member)
        look = sr.make_lookup(ordered, emb["matrix"])
        x_tr, x_va = look([s["SMILES"] for s in train]), look([s["SMILES"] for s in val])
        y_tr, y_va = pr.y_of(train), pr.y_of(val)
        w, winfo = band_weights([s["pb"] for s in train], edges)
        p_w = fit_weighted_lgbm(params, x_tr, y_tr, w, member["seed"], args.lgbm_threads)["predict"](x_va)
        p_u = ph.fit_lgbm_regressor(params, x_tr, y_tr, member["seed"], args.lgbm_threads)["predict"](x_va)   # the race path, unweighted
        cell = member["cell_index"]
        refit = {s["ik"]: float(p) for s, p in zip(val, p_u)}
        saved_cell = {k[1]: v for k, v in saved.items() if k[0] == cell}
        worst_refit = max(worst_refit, check_refit(saved_cell, refit, args.refit_tolerance))
        pb_va = [s["pb"] for s in val]
        bw, bu = band_maes(pb_va, y_va, p_w, edges), band_maes(pb_va, y_va, p_u, edges)
        paired_in.append({"cell_index": cell, "mae_w": pd.regression_metrics(y_va, p_w)["mae"],
                          "mae_u": pd.regression_metrics(y_va, p_u)["mae"],
                          "bands": {b: {"n": bw[b]["n"], "mae_w": bw[b]["mae"], "mae_u": bu[b]["mae"]} for b in range(N_BANDS)}})
        for variant, p, bands in (("weighted", p_w, bw), ("unweighted_refit", p_u, bu)):
            reg = pd.regression_metrics(y_va, p)
            row = {"cell_index": cell, "repetition": member["repetition"], "fold": member["fold"], "seed": member["seed"],
                   "variant": variant, "n_train": len(train), "n_val": reg["n"], "mae": reg["mae"], "rmse": reg["rmse"],
                   "r2": reg["r2"], "spearman": reg["spearman"], "bias": reg["bias"]}
            for b in range(N_BANDS):
                row[f"mae_b{b}"], row[f"n_b{b}"] = bands[b]["mae"], bands[b]["n"]
            rows.append(row)
        for s, a, b in zip(val, p_w, p_u):
            preds.append({"cell_index": cell, "ik": s["ik"], "pb": repr(s["pb"]), "y": f"{s['labels'][pd.ENDPOINT]:.8f}",
                          "p_weighted": f"{a:.8f}", "p_unweighted_refit": f"{b:.8f}", "p_saved_c": f"{saved_cell[s['ik']]:.8f}"})
        weight_records.append({"cell_index": cell, **winfo})
        seconds.append(time.time() - t0)
    if args.timing_only_cell is not None:
        record = {"mode": "weighted_timing_only", "decision": "D060", "cell_index": args.timing_only_cell,
                  "per_member_seconds": seconds[0], "n_members": 75, "extrapolated_total_seconds": seconds[0] * 75,
                  "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
                  "weights": weight_records[0], "max_abs_refit_difference": worst_refit,
                  "refit_tolerance": args.refit_tolerance, "lgbm_threads": args.lgbm_threads,
                  "lightgbm_version": lightgbm.__version__, "accelerator": args.accelerator,
                  "hostname": socket.gethostname(), "input_sha256": hashes, "test_file_loaded": False}
        td.write_json_exclusive(out_dir / f"ppb_weighted_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    if len(members) != cfg["members"]["n_members"]:
        raise WStop(f"{len(members)} members ran; expected {cfg['members']['n_members']}.")
    paired = paired_summary(paired_in)
    pb_all = np.array([float(r["pb"]) for r in preds])
    y_all = np.array([float(r["y"]) for r in preds])
    pooled = {v: pd.bin_report(pb_all, y_all, np.array([float(r[col]) for r in preds]), edges)
              for v, col in (("weighted", "p_weighted"), ("unweighted_refit", "p_unweighted_refit"))}
    td.write_csv_exclusive(out_dir / "ppb_weighted_member_metrics.csv", MEMBER_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "ppb_weighted_val_predictions.csv", PRED_COLUMNS, preds)
    summary = {
        "decision": "D060", "mode": "weighted_paired", "n_members": len(members), "input_sha256": hashes,
        "test_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "run_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_run.py"),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_data.py"),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_head.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
        "accelerator": args.accelerator, "hostname": socket.gethostname(),
        "refit_tolerance": args.refit_tolerance, "max_abs_refit_difference": worst_refit,
        "band_labels": pd.bin_labels(edges), "paired_weighted_minus_unweighted": paired,
        "preference": preference(paired), "pooled_band_report": pooled, "weights_per_member": weight_records,
        "mean_effective_sample_size": float(np.mean([w["effective_sample_size"] for w in weight_records])),
        "member_seconds_total": float(sum(seconds)), "note": NOTE,
        "outputs": ["ppb_weighted_member_metrics.csv", "ppb_weighted_val_predictions.csv"],
    }
    td.write_json_exclusive(out_dir / "ppb_weighted_summary.json", summary)
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("config", "config-sha256", "ppb-split-dir", "structures-dev-sha256", "folds-sha256", "run-root",
                 "dataset", "dataset-sha256", "original-split", "original-split-sha256", "reference-dir",
                 "executor-source-dir", "executor-source-sha256", "cells", "split-manifest-root", "out-dir",
                 "saved-predictions", "saved-predictions-sha256"):
        parser.add_argument(f"--{name}", required=True)
    parser.add_argument("--trial-index", required=True, type=int)
    parser.add_argument("--reference-tolerance", required=True, type=float)
    parser.add_argument("--refit-tolerance", required=True, type=float)
    parser.add_argument("--batch-size", required=True, type=int)
    parser.add_argument("--lgbm-threads", required=True, type=int)
    parser.add_argument("--torch-threads", required=True, type=int)
    parser.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    parser.add_argument("--authorize-inference", action="store_true")
    parser.add_argument("--timing-only-cell", type=int, default=None)
    args = parser.parse_args(argv)
    result = run_weighted(args)
    print(json.dumps(result if "mode" in result and result["mode"] == "weighted_timing_only"
                     else {"paired": result["paired_weighted_minus_unweighted"], "preference": result["preference"]},
                     default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
