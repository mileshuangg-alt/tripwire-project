"""Arm C versus arm C plus predicted logD: a paired development-only comparison (Tripwire-CYP-016, decision entry D065).

Question. Arm C (LightGBM regression on the frozen updated-T121 600-dimensional embedding, the D059 race winner) is
refit with ONE extra input column, the cpLogD v2.0 predicted logD (`predictionMidpoint`), and compared with unweighted C
on identical held-out development rows. Nothing frozen changes: `ppb_data.py`, `ppb_head.py`, `ppb_run.py`,
`ppb_weighted.py`, the config and the race outputs are only read or imported.

Same as the race: the 75 members (repetition, fold, seed), the folds, target log10 fu, frozen encoder, and every
LightGBM parameter (300 trees, colsample_bytree 0.3, same seed, no early stopping). Validation is scored the same way.
The only difference between the two arms is the extra column; with colsample_bytree 0.3 each tree sees it about 30
percent of the time, and the parameters are deliberately not changed for it.

logD column. Read from the hash-verified cpLogD inference output (ik, HTTP code, JSON body). The run stops unless every
development structure has exactly one record with HTTP 200 and a finite `predictionMidpoint`. No row is dropped and no
value is imputed or clipped. The predictor is two-dimensional, so enantiomers share a value; folds keep compounds
together, so a pair is never split across training and validation. The cpLogD training labels are calculated logD, not
PPB values.

Control. The same run refits unweighted C and requires it to reproduce the saved race predictions of arm C within the
command-line tolerance; otherwise it stops, because the pairing would not be sound.

Judgment (the D060/D061 rule, reused). Per member, (C plus logD) minus C validation MAE on log10 fu, overall and per
band. C plus logD is preferred only if (a) the mean paired overall MAE is lower, (b) the mean paired MAE is lower in
both the 99-<99.9 and the >=99.9 bands, and (c) the mean paired MAE in the 90-<99 band is no worse. Otherwise
unweighted C stays. Also reported, descriptively: signed error (bias) and the count of 10-fold misses (an absolute
log10 fu error of at least 1) by band for both arms, pooled over members. This is a development result, selection-biased,
and opens no sealed-test file. A preferred result would not freeze anything and would need a cpLogD run on the sealed
structures before any sealed scoring; both need their own decisions.
"""
from __future__ import annotations

import argparse
import json
import math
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
import sub_run as sr  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

LStop = sr.SubStop
ARM = "C"
N_BANDS = pw.N_BANDS
TENFOLD = 1.0   # absolute log10 fu error that counts as a 10-fold miss
MEMBER_COLUMNS = ("cell_index", "repetition", "fold", "seed", "variant", "n_train", "n_val", "mae", "rmse", "r2",
                  "spearman", "bias", "mae_b0", "n_b0", "mae_b1", "n_b1", "mae_b2", "n_b2", "mae_b3", "n_b3")
PRED_COLUMNS = ("cell_index", "ik", "pb", "y", "logd", "p_c_logd", "p_c_refit", "p_saved_c")
NOTE = ("Development result, selection-biased, from 26 structures in the >=99.9 band; it is not a sealed-test "
        "score. SDs are descriptive across members; folds overlap.")


# ---------------------------------------------------------------------------------------- logD column
def read_logd(path, expected_sha256: str, expected_iks) -> dict:
    """ik -> predicted logD (`predictionMidpoint`). Stops on any hash, duplicate, missing, non-200 or non-finite record."""
    sr.verify_hash("cpLogD predictions", path, expected_sha256)
    out = {}
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            parts = line.rstrip("\n").split("\t", 2)
            if len(parts) != 3:
                raise LStop(f"cpLogD line {n} does not have three tab-separated fields.")
            ik, http, body = parts
            if ik in out:
                raise LStop(f"Duplicate cpLogD record for {ik}.")
            if http != "200":
                raise LStop(f"cpLogD record for {ik} has HTTP {http}.")
            try:
                value = float(json.loads(body)["predictionMidpoint"])
            except (ValueError, KeyError, TypeError) as exc:
                raise LStop(f"cpLogD record for {ik} has no readable predictionMidpoint ({type(exc).__name__}).")
            if not math.isfinite(value):
                raise LStop(f"cpLogD record for {ik} is not finite.")
            out[ik] = value
    expected = set(expected_iks)
    if set(out) != expected:
        raise LStop(f"cpLogD covers {len(out)} structures; the development set has {len(expected)} "
                    f"({len(expected - set(out))} missing, {len(set(out) - expected)} extra).")
    return out


def logd_column(structs, logd: dict) -> np.ndarray:
    """One value per structure, in the structures' own order."""
    return np.array([logd[s["ik"]] for s in structs], dtype=np.float64)


def augment(x, col) -> np.ndarray:
    """The embedding matrix with the logD column appended as the LAST column."""
    x = np.asarray(x, dtype=np.float64)
    col = np.asarray(col, dtype=np.float64)
    if x.ndim != 2 or col.shape != (x.shape[0],):
        raise LStop(f"Cannot append a column of shape {col.shape} to a matrix of shape {x.shape}.")
    return np.hstack([x, col[:, None]])


# ---------------------------------------------------------------------------------------- reporting
def tail_error_report(pb, y, p, edges) -> list:
    """Per band, pooled: n, bias (mean signed log10 fu error, predicted minus measured) and 10-fold misses."""
    pb, y, p = (np.asarray(a, dtype=np.float64) for a in (pb, y, p))
    idx = np.array([pw.band_index(v, edges) for v in pb], dtype=int)
    rows = []
    for b, label in enumerate(pd.bin_labels(edges)):
        sel = idx == b
        err = p[sel] - y[sel]
        rows.append({"band": label, "n": int(sel.sum()),
                     "bias_log10fu": float(err.mean()) if sel.any() else None,
                     "n_tenfold_misses": int((np.abs(err) >= TENFOLD).sum()),
                     "n_tenfold_overpredicted_fu": int((err >= TENFOLD).sum()),
                     "n_tenfold_underpredicted_fu": int((err <= -TENFOLD).sum())})
    return rows


# ---------------------------------------------------------------------------------------- the run
def run_logd(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise LStop("The C plus logD comparison on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = pr.load_config(args.config, args.config_sha256)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = pr.load_dev(args, cfg)
    saved = pw.read_saved_c(args.saved_predictions, args.saved_predictions_sha256)
    hashes["saved_race_predictions"] = args.saved_predictions_sha256
    logd = read_logd(args.logd_predictions, args.logd_predictions_sha256, [s["ik"] for s in dev])
    hashes["cplogd_predictions"] = args.logd_predictions_sha256
    edges = cfg["reporting"]["bins_percent_bound"]
    params = cfg["arms"][ARM]["params"]
    members = sr.select_members(args, cfg, tp)
    if args.timing_only_cell is not None:
        members = [m for m in members if m["cell_index"] == args.timing_only_cell]
        if not members:
            raise LStop(f"--timing-only-cell {args.timing_only_cell} is not a member cell.")
    ops = tp.load_ops() if ops is None else ops
    ordered = sorted({s["SMILES"] for s in dev})
    import lightgbm

    rows, preds, paired_in, worst_refit, seconds = [], [], [], 0.0, []
    for member in members:
        t0 = time.time()
        emb = sr.embed_member(ops, builder, member, args, ordered, tp)
        train, val = sr.split_by_fold(dev, folds, member)
        look = sr.make_lookup(ordered, emb["matrix"])
        x_tr, x_va = look([s["SMILES"] for s in train]), look([s["SMILES"] for s in val])
        y_tr, y_va = pr.y_of(train), pr.y_of(val)
        l_tr, l_va = logd_column(train, logd), logd_column(val, logd)
        p_c = ph.fit_lgbm_regressor(params, x_tr, y_tr, member["seed"], args.lgbm_threads)["predict"](x_va)   # the race path
        p_l = ph.fit_lgbm_regressor(params, augment(x_tr, l_tr), y_tr, member["seed"], args.lgbm_threads)["predict"](
            augment(x_va, l_va))
        cell = member["cell_index"]
        refit = {s["ik"]: float(p) for s, p in zip(val, p_c)}
        saved_cell = {k[1]: v for k, v in saved.items() if k[0] == cell}
        worst_refit = max(worst_refit, pw.check_refit(saved_cell, refit, args.refit_tolerance))
        pb_va = [s["pb"] for s in val]
        bl, bc = pw.band_maes(pb_va, y_va, p_l, edges), pw.band_maes(pb_va, y_va, p_c, edges)
        paired_in.append({"cell_index": cell, "mae_w": pd.regression_metrics(y_va, p_l)["mae"],
                          "mae_u": pd.regression_metrics(y_va, p_c)["mae"],
                          "bands": {b: {"n": bl[b]["n"], "mae_w": bl[b]["mae"], "mae_u": bc[b]["mae"]}
                                    for b in range(N_BANDS)}})
        for variant, p, bands in (("c_plus_logd", p_l, bl), ("c_refit", p_c, bc)):
            reg = pd.regression_metrics(y_va, p)
            row = {"cell_index": cell, "repetition": member["repetition"], "fold": member["fold"], "seed": member["seed"],
                   "variant": variant, "n_train": len(train), "n_val": reg["n"], "mae": reg["mae"], "rmse": reg["rmse"],
                   "r2": reg["r2"], "spearman": reg["spearman"], "bias": reg["bias"]}
            for b in range(N_BANDS):
                row[f"mae_b{b}"], row[f"n_b{b}"] = bands[b]["mae"], bands[b]["n"]
            rows.append(row)
        for s, a, c, lv in zip(val, p_l, p_c, l_va):
            preds.append({"cell_index": cell, "ik": s["ik"], "pb": repr(s["pb"]), "y": f"{s['labels'][pd.ENDPOINT]:.8f}",
                          "logd": f"{lv:.6f}", "p_c_logd": f"{a:.8f}", "p_c_refit": f"{c:.8f}",
                          "p_saved_c": f"{saved_cell[s['ik']]:.8f}"})
        seconds.append(time.time() - t0)
    if args.timing_only_cell is not None:
        record = {"mode": "logd_timing_only", "cell_index": args.timing_only_cell, "per_member_seconds": seconds[0],
                  "n_members": 75, "extrapolated_total_seconds": seconds[0] * 75,
                  "extrapolation_rule": "per-member seconds times 75; a straight multiple, not a guarantee",
                  "max_abs_refit_difference": worst_refit, "refit_tolerance": args.refit_tolerance,
                  "lgbm_threads": args.lgbm_threads, "lightgbm_version": lightgbm.__version__,
                  "accelerator": args.accelerator, "hostname": socket.gethostname(), "input_sha256": hashes,
                  "n_logd_values": len(logd), "test_file_loaded": False}
        td.write_json_exclusive(out_dir / f"ppb_logd_timing_cell_{args.timing_only_cell:03d}.json", record)
        return record
    if len(members) != cfg["members"]["n_members"]:
        raise LStop(f"{len(members)} members ran; expected {cfg['members']['n_members']}.")
    paired = pw.paired_summary(paired_in)
    pb_all = np.array([float(r["pb"]) for r in preds])
    y_all = np.array([float(r["y"]) for r in preds])
    cols = {"c_plus_logd": "p_c_logd", "c_refit": "p_c_refit"}
    pooled = {v: pd.bin_report(pb_all, y_all, np.array([float(r[c]) for r in preds]), edges) for v, c in cols.items()}
    tails = {v: tail_error_report(pb_all, y_all, np.array([float(r[c]) for r in preds]), edges) for v, c in cols.items()}
    td.write_csv_exclusive(out_dir / "ppb_logd_member_metrics.csv", MEMBER_COLUMNS, rows)
    td.write_csv_exclusive(out_dir / "ppb_logd_val_predictions.csv", PRED_COLUMNS, preds)
    summary = {
        "decision": "D065", "mode": "c_plus_logd_paired", "n_members": len(members), "input_sha256": hashes,
        "test_file_loaded": False, "script_sha256": td.sha256_file(__file__),
        "weighted_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_weighted.py"),
        "run_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_run.py"),
        "data_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_data.py"),
        "head_script_sha256": td.sha256_file(SCRIPT_DIR / "ppb_head.py"),
        "lightgbm_version": lightgbm.__version__, "lgbm_threads": args.lgbm_threads,
        "accelerator": args.accelerator, "hostname": socket.gethostname(),
        "refit_tolerance": args.refit_tolerance, "max_abs_refit_difference": worst_refit,
        "band_labels": pd.bin_labels(edges), "paired_c_plus_logd_minus_c": paired,
        "preference": pw.preference(paired), "pooled_band_report": pooled, "tail_error_report": tails,
        "tenfold_threshold_log10fu": TENFOLD, "member_seconds_total": float(sum(seconds)), "note": NOTE,
        "outputs": ["ppb_logd_member_metrics.csv", "ppb_logd_val_predictions.csv"],
    }
    td.write_json_exclusive(out_dir / "ppb_logd_summary.json", summary)
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("config", "config-sha256", "ppb-split-dir", "structures-dev-sha256", "folds-sha256", "run-root",
                 "dataset", "dataset-sha256", "original-split", "original-split-sha256", "reference-dir",
                 "executor-source-dir", "executor-source-sha256", "cells", "split-manifest-root", "out-dir",
                 "saved-predictions", "saved-predictions-sha256", "logd-predictions", "logd-predictions-sha256"):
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
    result = run_logd(args)
    print(json.dumps(result if result.get("mode") == "logd_timing_only"
                     else {"paired": result["paired_c_plus_logd_minus_c"], "preference": result["preference"],
                           "tails": result["tail_error_report"]}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
