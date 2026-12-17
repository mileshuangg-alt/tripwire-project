"""P-gp substrate scores for the 15-drug GUI panel from the pinned D072 scorer (display wiring only).

`score`    Scores a label-free table (columns exactly name, smiles) with the 75 saved arm C heads named by the hash-verified scorer
           manifest, through the same `score_core` as the label-free holdout scoring. The holdout file is never opened and no
           label is read. Run with OMP_NUM_THREADS=1 (the scorer crashes without it on this machine, notes/Tripwire_CYP_017.md 9.6).
`compose`  Combines the member scores into one score per drug (itraconazole: equal-weight mean of its four cis isomers per member,
           then the mean over the 75 members) and flags at or above the cutoff stored in the scorer manifest.
The head, the manifest and the cutoff are unchanged by this scoring.
"""
from __future__ import annotations

import argparse
import csv
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import panel_compose as pc  # noqa: E402
import pgp_panel as pp  # noqa: E402
import pgpsub_run as psr  # noqa: E402
import sub_run as sr  # noqa: E402
import tdi_data as td  # noqa: E402
import tdi_run as tr  # noqa: E402

PanelStop = psr.PgpSubStop


def run_score(args, ops=None, builder=None) -> dict:
    if args.authorize_inference is not True:
        raise PanelStop("Scoring on the frozen encoders is not authorized.")
    tr.prepare_executor_import(args.executor_source_dir, args.executor_source_sha256)
    tp = tr._tp()
    builder = tp.build_member_model if builder is None else builder
    ops = tp.load_ops() if ops is None else ops
    mdir = Path(args.scorer_manifest_dir)
    if td.sha256_file(mdir / "pgpsub_scorer_manifest.json") != args.scorer_manifest_sha256:
        raise PanelStop("The scorer manifest does not match the supplied sha256.")
    manifest = json.loads((mdir / "pgpsub_scorer_manifest.json").read_text())
    cfg = psr.load_config(args.config, args.config_sha256)
    if manifest["input_sha256"]["config"] != args.config_sha256:
        raise PanelStop("The config differs from the scorer manifest.")
    for key, path in (("script_sha256", psr.__file__), ("data_script_sha256", SCRIPT_DIR / "pgpsub_data.py"),
                      ("arms_script_sha256", SCRIPT_DIR / "tdi_arms.py")):
        if td.sha256_file(path) != manifest[key]:
            raise PanelStop(f"{key} differs from the scorer manifest.")
    panel_hash = sr.verify_hash("panel_input", args.panel_csv, args.panel_csv_sha256)
    panel = pp.read_panel(args.panel_csv)
    out_dir = tr.new_output_dir(args.out_dir)
    members = sr.select_members(args, cfg, tp)
    rows = [{"ik": f"panel:{r['name']}", "compound_id": f"panel:{r['name']}", "SMILES": r["smiles"], "group": f"panel:{r['name']}"}
            for r in panel]
    started = time.time()
    result = psr.score_core(manifest, mdir, members, rows, lambda m, o: sr.embed_member(ops, builder, m, args, o, tp), out_dir)
    long = list(csv.DictReader(open(out_dir / "pgpsub_holdout_member_scores.csv", newline="")))
    by_cell = {}
    for r in long:
        by_cell.setdefault(int(r["cell_index"]), {})[r["ik"]] = float(r["p"])
    cells = sorted(by_cell)
    stack = np.array([[by_cell[c][r["ik"]] for r in rows] for c in cells])
    with open(out_dir / "pgpsub_panel_member_probs.npy", "xb") as handle:
        np.save(handle, stack)
    scored = list(csv.DictReader(open(out_dir / "pgpsub_holdout_scores.csv", newline="")))
    cutoff = float(manifest["cutoff"])
    td.write_csv_exclusive(out_dir / "pgpsub_panel_scores.csv", ("name", "p_mean", "flag", "threshold"),
                           [{"name": r["name"], "p_mean": s["score"], "flag": s["flagged"], "threshold": f"{cutoff:.16g}"}
                            for r, s in zip(panel, scored)])
    record = {"decision": "D072", "mode": "pgpsub_panel", "n_members": result["n_members"], "n_panel": len(panel),
              "n_flagged": result["n_flagged"], "cutoff": cutoff, "scorer_manifest_sha256": args.scorer_manifest_sha256,
              "panel_input_sha256": panel_hash, "script_sha256": td.sha256_file(__file__),
              "pgpsub_run_sha256": td.sha256_file(psr.__file__), "hostname": socket.gethostname(),
              "holdout_file_loaded": False, "labels_read": False, "seconds": time.time() - started, "gates": result["gates"],
              "note": ("display wiring only; score_core writes its generic outputs under the pgpsub_holdout_* file names, here "
                       "holding the 15-drug panel, not the sealed holdout"),
              "outputs": ["pgpsub_panel_scores.csv", "pgpsub_panel_member_probs.npy", "pgpsub_holdout_member_scores.csv",
                          "pgpsub_holdout_scores.csv"]}
    td.write_json_exclusive(out_dir / "pgpsub_panel_summary.json", record)
    return record


def run_compose(args) -> dict:
    sr.verify_hash("scorer manifest", Path(args.scorer_manifest_dir) / "pgpsub_scorer_manifest.json", args.scorer_manifest_sha256)
    cutoff = float(json.loads((Path(args.scorer_manifest_dir) / "pgpsub_scorer_manifest.json").read_text())["cutoff"])
    for label, path, want in (("panel_scores", args.panel_scores, args.panel_scores_sha256),
                              ("structures_map", args.structures_map, args.structures_map_sha256),
                              ("member_probs", args.member_probs, args.member_probs_sha256)):
        sr.verify_hash(label, path, want)
    scores = td.read_csv_rows(args.panel_scores)
    rows = pc.compose([r["name"] for r in scores], np.load(args.member_probs), [float(r["p_mean"]) for r in scores],
                      td.read_csv_rows(args.structures_map), cutoff, "pgpsub_C")
    return {"n_drugs": len(rows), "flagged": [r["drug"] for r in rows if r["flag"]], "cutoff": cutoff,
            "out_sha256": pc.write_panel_csv(args.out_csv, rows)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    score = sub.add_parser("score")
    for name in ("config", "config-sha256", "run-root", "executor-source-dir", "executor-source-sha256", "cells",
                 "split-manifest-root", "out-dir", "dataset", "dataset-sha256", "original-split", "original-split-sha256",
                 "reference-dir", "scorer-manifest-dir", "scorer-manifest-sha256", "panel-csv", "panel-csv-sha256"):
        score.add_argument(f"--{name}", required=True)
    score.add_argument("--trial-index", required=True, type=int)
    score.add_argument("--reference-tolerance", required=True, type=float)
    score.add_argument("--batch-size", required=True, type=int)
    score.add_argument("--torch-threads", required=True, type=int)
    score.add_argument("--lgbm-threads", required=True, type=int)
    score.add_argument("--accelerator", required=True, choices=["cpu", "gpu"])
    score.add_argument("--authorize-inference", action="store_true")
    com = sub.add_parser("compose")
    for name in ("scorer-manifest-dir", "scorer-manifest-sha256", "panel-scores", "panel-scores-sha256", "member-probs",
                 "member-probs-sha256", "structures-map", "structures-map-sha256", "out-csv"):
        com.add_argument(f"--{name}", required=True)
    args = parser.parse_args(argv)
    result = run_score(args) if args.mode == "score" else run_compose(args)
    print(json.dumps({k: v for k, v in result.items() if k not in ("gates",)}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
