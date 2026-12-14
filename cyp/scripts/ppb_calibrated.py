"""One linear calibration of unweighted PPB arm C: a paired development-only comparison (D061, Tripwire-CYP-016).

Question. Does one positive-slope linear map on log10(fu), fitted only on inner out-of-fold predictions generated inside
each outer member's training partition, improve arm C's held-out predictions? Nothing frozen changes: this module
imports `ppb_data`, `ppb_head`, `ppb_run` and `ppb_weighted` and reads their outputs; the config, split and race
outputs are untouched.

Per outer member (75). The member's training partition is split into 5 inner folds of whole scaffold groups with the
D055 grouped-fold assigner (one repetition, seed base = the member seed). Unweighted arm C (frozen parameters, the
member's frozen encoder) is fitted on 4 inner folds and predicts the fifth, so every training structure receives one
out-of-fold prediction from models that never saw it or its scaffold group. The calibration y = a + b * p is fitted by
closed-form least squares on those predictions (2 parameters, no tuning; a slope that is not positive stops the run,
with no clipping and no floor). It is applied to the saved outer arm-C predictions of that member. Neither the inner
base fits nor the calibration see the outer validation groups; the outer validation rows are used only to score.

Control. The member also refits unweighted C on its full training partition; it must reproduce the saved race
predictions within the command-line tolerance or the run stops.

Judgment (D061), identical in form to D060: paired per member, calibrated minus uncalibrated, on identical outer
held-out rows. Calibrated C is preferred only if (a) the mean overall MAE on log10 fu is lower, (b) the mean MAE is
lower in both the 99-<99.9 and >=99.9 bands, and (c) the 90-<99 band is no worse. A pass is development evidence
only; a failure means unweighted C stays. No sealed-test file is read and nothing sealed is scored.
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
import ppb_weighted as pw  # noqa: E402
import sub_data as sd  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

CStop = sr.SubStop
ARM = "C"
INNER_FOLDS = 5          # D061: matches the outer design; not tuned

MEMBER_COLUMNS = ("cell_index", "repetition", "fold", "seed", "variant", "n_train", "n_val", "mae", "rmse", "r2",
                  "spearman", "bias", "mae_b0", "n_b0", "mae_b1", "n_b1", "mae_b2", "n_b2", "mae_b3", "n_b3",
                  "bias_b0", "bias_b1", "bias_b2", "bias_b3")
PRED_COLUMNS = ("cell_index", "ik", "pb", "y", "p_saved_c", "p_calibrated", "p_unweighted_refit")
OOF_COLUMNS = ("cell_index", "ik", "inner_fold", "y", "p_oof")
CAL_COLUMNS = ("cell_index", "a", "b", "n_oof", "oof_mae_before", "oof_mae_after", "inner_fold_sizes")
NOTE = ("Development result, selection-biased, from 26 structures in the >=99.9 band; it is not a sealed-test "
        "score. SDs are descriptive across members; folds overlap.")


# --------------------------------------------------------------------------------- inner folds
def inner_folds(compounds, train_ids, seed: int, k: int = INNER_FOLDS) -> dict:
    """compound_id -> inner fold (1..k): whole scaffold groups of the training compounds, D055 assigner."""
    train_ids = set(train_ids)
    if not train_ids:
        raise CStop("Empty training partition.")
    assignment = sd.assign_dev_folds(compounds, train_ids, k, 1, int(seed))[1]
    if set(assignment) != train_ids:
        raise CStop("Inner folds do not cover exactly the training compounds.")
    if set(assignment.values()) != set(range(1, k + 1)):
        raise CStop(f"Inner folds are not all non-empty: {sorted(set(assignment.values()))}.")
    by_group = {}
    for cid, fold in assignment.items():
        by_group.setdefault(compounds[cid]["group"], set()).add(fold)
    if any(len(v) != 1 for v in by_group.values()):
        raise CStop("A scaffold group was split across inner folds.")
    return assignment


def inner_oof(train, assignment, x_train, y_train, fit_predict, k: int = INNER_FOLDS):
    """Out-of-fold predictions over the training structures; every row is predicted once by a model that did not
    see its inner fold. fit_predict(x_fit, y_fit, x_pred) -> predictions. Returns (p_oof, inner_fold_per_row)."""
    fold = np.array([assignment[s["compound_id"]] for s in train], dtype=int)
    p = np.full(len(train), np.nan)
    for f in range(1, k + 1):
        hold = fold == f
        if not hold.any() or hold.all():
            raise CStop(f"Inner fold {f} is empty or covers everything.")
        p[hold] = np.asarray(fit_predict(x_train[~hold], y_train[~hold], x_train[hold]), dtype=np.float64)
    if not np.isfinite(p).all():
        raise CStop("Some training structures received no finite out-of-fold prediction.")
    return p, fold


# --------------------------------------------------------------------------------- calibration
def fit_calibration(p, y):
    """y = a + b * p by closed-form least squares. A non-positive or non-finite slope stops the run."""
    p, y = np.asarray(p, dtype=np.float64), np.asarray(y, dtype=np.float64)
    if p.shape != y.shape or p.ndim != 1 or len(p) < 3:
        raise CStop("Calibration needs matching one-dimensional arrays of at least 3 points.")
    if not (np.isfinite(p).all() and np.isfinite(y).all()):
        raise CStop("Non-finite values in the calibration data.")
    pc = p - p.mean()
    denom = float(np.sum(pc ** 2))
    if denom <= 0:
        raise CStop("The out-of-fold predictions have no variance; the slope is undefined.")
    b = float(np.sum(pc * (y - y.mean())) / denom)
    a = float(y.mean() - b * p.mean())
    if not (np.isfinite(a) and np.isfinite(b)) or b <= 0:
        raise CStop(f"The fitted slope is not positive (b = {b}); no clipping or substitute is applied.")
    return a, b


def apply_calibration(p, a: float, b: float):
    return a + b * np.asarray(p, dtype=np.float64)


# ---------------------------------------------------------------------------------- reporting
def band_signed(pb, y, p, edges) -> dict:
    """band index -> signed mean error (predicted minus measured, log10 fu); None for an empty band."""
    pb, y, p = (np.asarray(a, dtype=np.float64) for a in (pb, y, p))
    idx = np.array([pw.band_index(v, edges) for v in pb], dtype=int) if len(pb) else np.array([], dtype=int)
    return {b: (float(np.mean(p[idx == b] - y[idx == b])) if (idx == b).any() else None) for b in range(pw.N_BANDS)}


def tail_counts(pb, y, p, edges) -> list:
    """Descriptive per-band counts: n, signed bias, median fold error, within 2x and 10x or more (not gates)."""
    pb, y, p = (np.asarray(a, dtype=np.float64) for a in (pb, y, p))
    labels = pd.bin_labels(edges)
    idx = np.array([pw.band_index(v, edges) for v in pb], dtype=int) if len(pb) else np.array([], dtype=int)
    out = []
    for b, label in enumerate(labels):
        sel = idx == b
        fe = 10.0 ** np.abs(p[sel] - y[sel])
        out.append({"band": label, "n": int(sel.sum()),
                    "bias_log10fu": float(np.mean(p[sel] - y[sel])) if sel.any() else None,
                    "median_fold_error": float(np.median(fe)) if sel.any() else None,
                    "within_2x": int((fe <= 2).sum()), "ten_x_or_more": int((fe >= 10).sum())})
    return out


def structure_level(rows, col_u: str, col_c: str):
    """Mean over the members that held each structure out: (pb, y, p_uncalibrated, p_calibrated) per structure."""
    acc = {}
    for r in rows:
        acc.setdefault(r["ik"], []).append((float(r["pb"]), float(r["y"]), float(r[col_u]), float(r[col_c])))
    pb = np.array([v[0][0] for v in acc.values()])
    y = np.array([v[0][1] for v in acc.values()])
    pu = np.array([np.mean([a[2] for a in v]) for v in acc.values()])
    pc = np.array([np.mean([a[3] for a in v]) for v in acc.values()])
    return pb, y, pu, pc


# ----------------------------------------------------------------------------------------- run
def run_calibrated(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise CStop("The calibration comparison on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = pr.load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = pr.load_dev(args, cfg)
    saved = pw.read_saved_c(args.saved_predictions, args.saved_predictions_sha256)
    hashes["saved_race_predictions"] = args.saved_predictions_sha256
    edges = cfg["reporting"]["bins_percent_bound"]
    params = cfg["arms"][ARM]["params"]
    members = sr.select_members(args, cfg, tp)
    if args.timing_only_cell is not None:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise CStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
    ops = tp.load_ops() if ops is None else ops
    ordered = sorted({s["SMILES"] for s in dev})
    compounds = sr.compounds_from(dev)
    import lightgbm

    def make_fit_predict(seed):
        def fit_predict(xf, yf, xp):
            return ph.fit_lgbm_regressor(params, xf, yf, seed, args.lgbm_threads)["predict"](xp)
        return fit_predict

    rows, preds, oof_rows, cal_rows, paired_in = [], [], [], [], []
    worst_refit, seconds, timing_detail = 0.0, [], None
    for member in members:
        t0 = time.time()
        emb = sr.embed_member(ops, builder, member, args, ordered, tp)
        t_emb = time.time() - t0
        train, val = sr.split_by_fold(dev, folds, member)
        look = sr.make_lookup(ordered, emb["matrix"])
        x_tr, x_va = look([s["SMILES"] for s in train]), look([s["SMILES"] for s in val])
        y_tr, y_va = pr.y_of(train), pr.y_of(val)
        cell = member["cell_index"]
        # the outer validation structures must be disjoint from the training partition, by compound and by group
        val_c, train_c = {s["compound_id"] for s in val}, {s["compound_id"] for s in train}
        if val_c & train_c or {compounds[c]["group"] for c in val_c} & {compounds[c]["group"] for c in train_c}:
            raise CStop(f"Cell {cell}: the outer validation set overlaps the training partition.")
        assignment = inner_folds(compounds, train_c, member["seed"])
        t1 = time.time()
        p_oof, ifold = inner_oof(train, assignment, x_tr, y_tr, make_fit_predict(member["seed"]))
        t_inner = time.time() - t1
        a, b = fit_calibration(p_oof, y_tr)
        t2 = time.time()
        p_refit = ph.fit_lgbm_regressor(params, x_tr, y_tr, member["seed"], args.lgbm_threads)["predict"](x_va)
        t_refit = time.time() - t2
        saved_cell = {k[1]: v for k, v in saved.items() if k[0] == cell}
        worst_refit = max(worst_refit, pw.check_refit(saved_cell, {s["ik"]: float(p) for s, p in zip(val, p_refit)},
                                                      args.refit_tolerance))
        p_saved = np.array([saved_cell[s["ik"]] for s in val])
        p_cal = apply_calibration(p_saved, a, b)
        pb_va = [s["pb"] for s in val]
        bc, bu = pw.band_maes(pb_va, y_va, p_cal, edges), pw.band_maes(pb_va, y_va, p_saved, edges)
        sc, su = band_signed(pb_va, y_va, p_cal, edges), band_signed(pb_va, y_va, p_saved, edges)
        paired_in.append({"cell_index": cell, "mae_w": pd.regression_metrics(y_va, p_cal)["mae"],
                          "mae_u": pd.regression_metrics(y_va, p_saved)["mae"],
                          "bands": {i: {"n": bc[i]["n"], "mae_w": bc[i]["mae"], "mae_u": bu[i]["mae"]}
                                    for i in range(pw.N_BANDS)}})
        for variant, p, bands, signed in (("calibrated", p_cal, bc, sc), ("uncalibrated_saved_c", p_saved, bu, su)):
            reg = pd.regression_metrics(y_va, p)
            row = {"cell_index": cell, "repetition": member["repetition"], "fold": member["fold"], "seed": member["seed"],
                   "variant": variant, "n_train": len(train), "n_val": reg["n"], "mae": reg["mae"], "rmse": reg["rmse"],
                   "r2": reg["r2"], "spearman": reg["spearman"], "bias": reg["bias"]}
            for i in range(pw.N_BANDS):
                row[f"mae_b{i}"], row[f"n_b{i}"], row[f"bias_b{i}"] = bands[i]["mae"], bands[i]["n"], signed[i]
            rows.append(row)
        for s, ps, pc_, pr_ in zip(val, p_saved, p_cal, p_refit):
            preds.append({"cell_index": cell, "ik": s["ik"], "pb": repr(s["pb"]), "y": f"{s['labels'][pd.ENDPOINT]:.8f}",
                          "p_saved_c": f"{ps:.8f}", "p_calibrated": f"{pc_:.8f}", "p_unweighted_refit": f"{pr_:.8f}"})
        for s, f, p in zip(train, ifold, p_oof):
            oof_rows.append({"cell_index": cell, "ik": s["ik"], "inner_fold": int(f),
                             "y": f"{s['labels'][pd.ENDPOINT]:.8f}", "p_oof": f"{p:.8f}"})
        cal_rows.append({"cell_index": cell, "a": f"{a:.10f}", "b": f"{b:.10f}", "n_oof": len(train),
                         "oof_mae_before": float(np.mean(np.abs(p_oof - y_tr))),
                         "oof_mae_after": float(np.mean(np.abs(apply_calibration(p_oof, a, b) - y_tr))),
                         "inner_fold_sizes": json.dumps([int((ifold == f).sum()) for f in range(1, INNER_FOLDS + 1)])})
        seconds.append(time.time() - t0)
        timing_detail = {"embedding_seconds": t_emb, "inner_fits_seconds": t_inner, "refit_seconds": t_refit}
    if args.timing_only_cell is not None:
        record = {"mode": "calibrated_timing_only", "decision": "D061", "cell_index": args.timing_only_cell,
                  "per_member_seconds": seconds[0], "detail": timing_detail, "n_members": 75,
                  "extrapolated_total_seconds": seconds[0] * 75,
                  "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
                  "calibration": {k: cal_rows[0][k] for k in ("a", "b", "n_oof", "oof_mae_before", "oof_mae_after",
                                                              "inner_fold_sizes")},
                  "max_abs_refit_difference": worst_refit, "refit_tolerance": args.refit_tolerance,
                  "lgbm_threads": args.lgbm_threads, "lightgbm_version": lightgbm.__version__,
                  "accelerator": args.accelerator, "hostname": socket.gethostname(), "input_sha256": hashes,
                  "test_file_loaded": False}
        td.write_json_exclusive(out_dir / f"ppb_calibrated_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    if len(members) != cfg["members"]["n_members"]:
        raise CStop(f"{len(members)} members ran; expected {cfg['members']['n_members']}.")
    paired = pw.paired_summary(paired_in)
    pb_all = np.array([float(r["pb"]) for r in preds])
    y_all = np.array([float(r["y"]) for r in preds])
    col = lambda name: np.array([float(r[name]) for r in preds])  # noqa: E731
    pooled = {"calibrated": tail_counts(pb_all, y_all, col("p_calibrated"), edges),
              "uncalibrated": tail_counts(pb_all, y_all, col("p_saved_c"), edges)}
    spb, sy, spu, spc = structure_level(preds, "p_saved_c", "p_calibrated")
    struct = {"n_structures": int(len(sy)), "calibrated": tail_counts(spb, sy, spc, edges),
              "uncalibrated": tail_counts(spb, sy, spu, edges),
              "mae_calibrated": float(np.mean(np.abs(spc - sy))), "mae_uncalibrated": float(np.mean(np.abs(spu - sy)))}
    keep = pb_all < 99.95
    no_ceiling = {"mae_calibrated": float(np.mean(np.abs(col("p_calibrated") - y_all)[keep])),
                  "mae_uncalibrated": float(np.mean(np.abs(col("p_saved_c") - y_all)[keep]))}
    slopes = np.array([float(r["b"]) for r in cal_rows])
    intercepts = np.array([float(r["a"]) for r in cal_rows])
    td.write_csv_exclusive(out_dir / "ppb_calibrated_member_metrics.csv", MEMBER_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "ppb_calibrated_val_predictions.csv", PRED_COLUMNS, preds)
    td.write_csv_exclusive(out_dir / "ppb_calibrated_inner_oof_predictions.csv", OOF_COLUMNS, oof_rows)
    td.write_csv_exclusive(out_dir / "ppb_calibrated_parameters.csv", CAL_COLUMNS, cal_rows)
    summary = {
        "decision": "D061", "mode": "calibrated_paired", "n_members": len(members), "inner_folds": INNER_FOLDS,
        "input_sha256": hashes, "test_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "weighted_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_weighted.py"),
        "run_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_run.py"),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_data.py"),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_head.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads, "accelerator": args.accelerator,
        "hostname": socket.gethostname(), "refit_tolerance": args.refit_tolerance,
        "max_abs_refit_difference": worst_refit, "band_labels": pd.bin_labels(edges),
        "paired_calibrated_minus_uncalibrated": paired, "preference": pw.preference(paired),
        "pooled_member_level": pooled, "structure_level": struct, "without_ceiling_rows": no_ceiling,
        "calibration_parameters": {"slope_mean": float(slopes.mean()), "slope_sd": float(slopes.std(ddof=1)),
                                   "slope_min": float(slopes.min()), "slope_max": float(slopes.max()),
                                   "intercept_mean": float(intercepts.mean()),
                                   "intercept_sd": float(intercepts.std(ddof=1))},
        "member_seconds_total": float(sum(seconds)), "note": NOTE,
        "outputs": ["ppb_calibrated_member_metrics.csv", "ppb_calibrated_val_predictions.csv",
                    "ppb_calibrated_inner_oof_predictions.csv", "ppb_calibrated_parameters.csv"],
    }
    td.write_json_exclusive(out_dir / "ppb_calibrated_summary.json", summary)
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
    result = run_calibrated(args)
    print(json.dumps(result if result.get("mode") == "calibrated_timing_only"
                     else {"paired": result["paired_calibrated_minus_uncalibrated"], "preference": result["preference"],
                           "calibration_parameters": result["calibration_parameters"]}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
