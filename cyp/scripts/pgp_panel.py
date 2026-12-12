"""P-gp reference-panel face-validity read (D056 record): score external drugs with the frozen winner.

Scores a label-free table of drugs (columns exactly `name`, `smiles`) with the frozen winner of the
winners config: for each of the 75 development-matrix members the member's frozen encoder embeds the drug,
the member's winner head is fitted on that member's development training fold, exactly as in `pgp_run test`,
and the drugs' scores are averaged over the 75 members. Drugs are flagged when the score is at or above the
frozen threshold in the winners config. Nothing is chosen, tuned or re-picked here and the threshold is not
an input of this command: it is read from the hash-verified winners config.

This is a separate script so that `pgp_run.py` stays byte-identical to the version that ran the race and the
threshold step. It never loads the sealed test table (it has no path for it), and it takes no labels: the
input file must have exactly the columns `name` and `smiles`. The 75 head fits are the same deterministic
fits as in the test step (seeded per member); the encoder is never modified (state hash checked).
"""
from __future__ import annotations

import argparse
import csv
import json
import socket
import sys
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import pgp_data as pd  # noqa: E402
import pgp_run as pr  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

PanelStop = pr.PgpStop
PANEL_COLUMNS = ("name", "smiles")


def read_panel(path) -> list:
    """The label-free panel table: exactly name and smiles; unique non-empty names and SMILES."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != PANEL_COLUMNS:
            raise PanelStop(f"The panel input must have exactly the columns {PANEL_COLUMNS}; got {reader.fieldnames}.")
        rows = [{"name": r["name"].strip(), "smiles": r["smiles"].strip()} for r in reader]
    if not rows:
        raise PanelStop("The panel input is empty.")
    for key in PANEL_COLUMNS:
        values = [r[key] for r in rows]
        if any(not v for v in values) or len(set(values)) != len(values):
            raise PanelStop(f"Panel {key} values must be non-empty and unique.")
    return rows


def flag_at(scores, threshold: float) -> list:
    """True when the score is at or above the frozen threshold."""
    return [bool(s >= float(threshold)) for s in scores]


def run_panel(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PanelStop("Scoring on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    cfg = pr.load_config(args.config, args.config_sha256)
    winners = pr.load_winners(args.winners_config, args.winners_config_sha256, cfg)
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = pr.load_dev(args, cfg)
    hashes["winners_config"] = args.winners_config_sha256
    hashes["panel_input"] = pr.verify_hash("panel_input", args.panel_csv, args.panel_csv_sha256)
    panel = read_panel(args.panel_csv)
    extra = [{"ik": f"panel:{r['name']}", "compound_id": f"panel:{r['name']}", "SMILES": r["smiles"],
              "group": f"panel:{r['name']}", "in_pool": 0, "name": r["name"], "labels": {}} for r in panel]
    compounds = sr.compounds_from(dev)
    members = sr.select_members(args, cfg, tp)
    ops = tp.load_ops() if ops is None else ops
    fp_lookup = ta.make_fingerprint_lookup()
    winner = winners["winner"]
    stack, results = [], []
    for member in members:
        r = pr.run_member(ops, builder, member, args, cfg, tp, dev, folds, compounds, fp_lookup,
                          extra=extra, only=winner)
        results.append(r)
        stack.append(r["fitted"][winner]["pred"]["test"])
    stack = np.stack(stack, axis=0)
    mean_p = stack.mean(axis=0)
    sd_p = stack.std(axis=0, ddof=1)
    threshold = float(winners["threshold"]["value"])
    flags = flag_at(mean_p, threshold)
    td.write_csv_exclusive(
        out_dir / "pgp_panel_scores.csv", ("name", "p_mean", "p_sd_members", "p_min", "p_max", "flag", "threshold"),
        [{"name": r["name"], "p_mean": f"{m:.8f}", "p_sd_members": f"{s:.8f}", "p_min": f"{lo:.8f}",
          "p_max": f"{hi:.8f}", "flag": int(f), "threshold": f"{threshold:.16g}"}
         for r, m, s, lo, hi, f in zip(panel, mean_p, sd_p, stack.min(axis=0), stack.max(axis=0), flags)])
    with open(out_dir / "pgp_panel_member_probs.npy", "xb") as handle:
        np.save(handle, stack)
    manifest = {
        "decision": "D056", "mode": "panel", "n_members": len(results), "input_sha256": hashes,
        "winner": winner, "threshold": threshold, "n_panel": len(panel), "n_flagged": int(sum(flags)),
        "script_sha256": td.sha256_file(__file__), "pgp_run_sha256": td.sha256_file(SCRIPT_DIR / "pgp_run.py"),
        "hostname": socket.gethostname(), "test_file_loaded": False, "labels_read": False,
        "members": [{**r["member"], "state_sha256": r["state_sha256"], "gate": r["gate"]} for r in results],
        "note": ("face-validity read only; the frozen threshold is not changed by this result; scores are the "
                 "75-member ensemble mean of the frozen winner, as in the test step"),
        "outputs": ["pgp_panel_scores.csv", "pgp_panel_member_probs.npy"],
    }
    td.write_json_exclusive(out_dir / "pgp_panel_summary.json", manifest)
    return manifest


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("config", "config-sha256", "pgp-split-dir", "structures-dev-sha256", "folds-sha256",
                 "run-root", "dataset", "dataset-sha256", "original-split", "original-split-sha256",
                 "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                 "split-manifest-root", "out-dir", "winners-config", "winners-config-sha256",
                 "panel-csv", "panel-csv-sha256"):
        parser.add_argument(f"--{name}", required=True)
    parser.add_argument("--trial-index", required=True, type=int)
    parser.add_argument("--reference-tolerance", required=True, type=float)
    parser.add_argument("--batch-size", required=True, type=int)
    parser.add_argument("--lgbm-threads", required=True, type=int)
    parser.add_argument("--torch-threads", required=True, type=int)
    parser.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    parser.add_argument("--authorize-inference", action="store_true")
    result = run_panel(parser.parse_args(argv))
    print(json.dumps({k: result[k] for k in ("n_panel", "n_flagged", "threshold", "winner")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
