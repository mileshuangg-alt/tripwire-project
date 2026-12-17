"""hERG panel scores for the 15-drug GUI panel from the frozen rung 3 head (D070, D071). Display wiring only.

`score`    Scores a label-free table (columns exactly name, smiles) with the frozen rung 3 head as `herg_challenger.py test` does:
           per member, the frozen updated-T121 encoder embeds the structures, the rung 3 head is refit on that member's
           development training fold, the refit must reproduce the member's saved development predictions (the same gate as the
           sealed scoring), and the panel structures are scored. The sealed holdout and the three external sets are never
           opened (this script has no path for them) and no label is read.
`compose`  Combines the saved per-member probabilities into one score per drug (itraconazole: equal-weight mean of its four cis
           isomers per member, then the mean over the 75 members) and flags at or above the frozen cutoff.
The head, its configuration and the cutoff are read from the hash-verified frozen files and are not changed here.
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

import herg_challenger as hc  # noqa: E402
import herg_data as hd  # noqa: E402
import herg_run as hr  # noqa: E402
import panel_compose as pc  # noqa: E402
import pgp_panel as pp  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_arms as ta  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

PanelStop = hc.ChallengerStop


def run_score(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PanelStop("Scoring on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    base = hr.load_config(args.config, args.config_sha256)
    ch = hc.load_challenger_config(args.challenger_config, args.challenger_config_sha256, base)
    head = hc.load_head(args.head_config, args.head_config_sha256, ch, args.dev_threshold_table, args.dev_threshold_table_sha256)
    params, cutoff = head["head"]["params"], float(head["threshold"]["value"])
    out_dir = tr.new_output_dir(args.out_dir)
    dev, folds, hashes = hr.load_dev(args, base)
    hashes.update({"challenger_config": args.challenger_config_sha256, "head_config": args.head_config_sha256,
                   "dev_threshold_table": args.dev_threshold_table_sha256,
                   "panel_input": sr.verify_hash("panel_input", args.panel_csv, args.panel_csv_sha256)})
    run_dir = Path(args.dev_run_dir)
    state = td.read_json(run_dir / "run_state.json")
    for key, mine in (("challenger_config", args.challenger_config_sha256), ("structures_dev", hashes["structures_dev"]),
                      ("dev_fold_assignments", hashes["dev_fold_assignments"]), ("config", args.config_sha256)):
        if state["hashes"].get(key) != mine:
            raise PanelStop(f"The dev run directory was made with a different {key}.")
    panel = pp.read_panel(args.panel_csv)
    members = sorted(sr.select_members(args, base, tp), key=lambda m: m["cell_index"])
    ops = tp.load_ops() if ops is None else ops
    tol = ch["reproduction"]["tolerance"]
    ordered = sorted({s["SMILES"] for s in dev} | {r["smiles"] for r in panel})
    spec = {"kind": "lgbm_embedding", "params": params}
    started, stack, member_rows = time.time(), [], []
    for member in members:
        emb = sr.embed_member(ops, builder, member, args, ordered, tp)
        lookup = sr.make_lookup(ordered, emb["matrix"])
        train, val = sr.split_by_fold(dev, folds, member)
        y_train = np.array([s["labels"][hd.ENDPOINT] for s in train], dtype=int)
        head_fit = ta.fit_head(spec, lookup([s["SMILES"] for s in train]), y_train, member["seed"], args.lgbm_threads, {})
        dev_pred = head_fit["predict"](lookup([s["SMILES"] for s in val]))
        saved = np.load(run_dir / "members" / f"cell_{member['cell_index']:03d}" / "arrays.npz", allow_pickle=False)
        if list(saved["ik_val"]) != [s["ik"] for s in val]:
            raise PanelStop(f"Cell {member['cell_index']}: validation order differs from the saved dev run.")
        diff = float(np.max(np.abs(dev_pred - saved["outer"][2])))
        if diff > tol:
            raise PanelStop(f"Cell {member['cell_index']}: rung 3 differs from the saved dev predictions by {diff:.3e} (> {tol}); "
                            "stopped before scoring the panel.")
        stack.append(head_fit["predict"](lookup([r["smiles"] for r in panel])))
        member_rows.append({**member, "state_sha256": emb["state_sha256"], "gate": emb["gate"],
                            "rung3_vs_saved_dev_max_abs_diff": diff})
        print(f"cell {member['cell_index']}: done, rung 3 vs saved dev max |diff| {diff:.2e}", flush=True)
    stack = np.stack(stack, axis=0)
    mean_p, sd_p = stack.mean(axis=0), stack.std(axis=0, ddof=1)
    td.write_csv_exclusive(out_dir / "herg_panel_scores.csv", ("name", "p_mean", "p_sd_members", "p_min", "p_max", "flag", "threshold"),
                           [{"name": r["name"], "p_mean": f"{m:.8f}", "p_sd_members": f"{s:.8f}", "p_min": f"{lo:.8f}",
                             "p_max": f"{hi:.8f}", "flag": int(m >= cutoff), "threshold": f"{cutoff:.16g}"}
                            for r, m, s, lo, hi in zip(panel, mean_p, sd_p, stack.min(axis=0), stack.max(axis=0))])
    with open(out_dir / "herg_panel_member_probs.npy", "xb") as handle:
        np.save(handle, stack)
    manifest = {"decision": "D070/D071", "mode": "herg_panel", "n_members": len(member_rows), "input_sha256": hashes,
                "cutoff": cutoff, "n_panel": len(panel), "n_flagged": int((mean_p >= cutoff).sum()),
                "script_sha256": td.sha256_file(__file__), "challenger_script_sha256": td.sha256_file(SCRIPT_DIR / "herg_challenger.py"),
                "hostname": socket.gethostname(), "sealed_files_loaded": False, "labels_read": False,
                "seconds": time.time() - started, "members": member_rows,
                "note": "display wiring only; the frozen head and cutoff are unchanged by this scoring; each member's refit reproduced its saved dev predictions",
                "outputs": ["herg_panel_scores.csv", "herg_panel_member_probs.npy"]}
    td.write_json_exclusive(out_dir / "herg_panel_summary.json", manifest)
    return manifest


def run_compose(args) -> dict:
    sr.verify_hash("head config", args.head_config, args.head_config_sha256)
    cutoff = float(td.read_json(args.head_config)["threshold"]["value"])
    for label, path, want in (("panel_scores", args.panel_scores, args.panel_scores_sha256),
                              ("structures_map", args.structures_map, args.structures_map_sha256),
                              ("member_probs", args.member_probs, args.member_probs_sha256)):
        sr.verify_hash(label, path, want)
    scores = td.read_csv_rows(args.panel_scores)
    rows = pc.compose([r["name"] for r in scores], np.load(args.member_probs), [float(r["p_mean"]) for r in scores],
                      td.read_csv_rows(args.structures_map), cutoff, "rung3")
    return {"n_drugs": len(rows), "flagged": [r["drug"] for r in rows if r["flag"]], "cutoff": cutoff,
            "out_sha256": pc.write_panel_csv(args.out_csv, rows)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    score = sub.add_parser("score")
    for name in ("config", "config-sha256", "challenger-config", "challenger-config-sha256", "herg-split-dir",
                 "structures-dev-sha256", "folds-sha256", "run-root", "dataset", "dataset-sha256", "original-split",
                 "original-split-sha256", "reference-dir", "executor-source-dir", "executor-source-sha256", "cells",
                 "split-manifest-root", "head-config", "head-config-sha256", "dev-threshold-table",
                 "dev-threshold-table-sha256", "dev-run-dir", "panel-csv", "panel-csv-sha256", "out-dir"):
        score.add_argument(f"--{name}", required=True)
    score.add_argument("--trial-index", required=True, type=int)
    score.add_argument("--reference-tolerance", required=True, type=float)
    score.add_argument("--batch-size", required=True, type=int)
    score.add_argument("--lgbm-threads", required=True, type=int)
    score.add_argument("--torch-threads", required=True, type=int)
    score.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    score.add_argument("--authorize-inference", action="store_true")
    com = sub.add_parser("compose")
    for name in ("head-config", "head-config-sha256", "panel-scores", "panel-scores-sha256", "member-probs",
                 "member-probs-sha256", "structures-map", "structures-map-sha256", "out-csv"):
        com.add_argument(f"--{name}", required=True)
    args = parser.parse_args(argv)
    result = run_score(args) if args.mode == "score" else run_compose(args)
    print(json.dumps({k: v for k, v in result.items() if k not in ("members", "input_sha256")}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
