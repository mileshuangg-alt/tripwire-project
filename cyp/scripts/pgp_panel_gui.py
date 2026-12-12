"""P-gp scores for the 15-drug GUI panel from the frozen v1 winner (D056 flag line). No model is run here.

`input`    Writes the scoring input for pgp_panel.py (columns name, smiles; one row per panel structure, the CYP-model input
           SMILES, itraconazole as its four cis isomers named itraconazole#1..4) and a structures map (drug, row_name, weight).
`compose`  Combines the saved per-member panel probabilities into one score per panel drug (itraconazole: equal-weight mean of
           its four isomers per member, then the mean over the 75 members), flags at or above the frozen threshold read from
           the hash-verified winners config, and writes panel_pgp.csv. The sealed test is not touched and nothing is tuned.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
SCRIPT_DIR = Path(__file__).resolve().parent
for p in (str(REPO), str(SCRIPT_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import pgp_run as pr  # noqa: E402
import tdi_data as td  # noqa: E402

COLUMNS = ("drug", "n_structures", "p_mean", "p_member_sd", "p_min_member", "p_max_member", "flag", "threshold", "winner")


class GuiPanelStop(RuntimeError):
    """A condition that stops the run."""


def run_input(args) -> dict:
    from gui_backend import panel as panel_mod

    panel = panel_mod.load_panel()
    rows, mapping = [], []
    for name, d in panel.items():
        smiles, weights = d["cyp_smiles"], d["weights"]
        for k, (smi, w) in enumerate(zip(smiles, weights), start=1):
            row_name = name if len(smiles) == 1 else f"{name}#{k}"
            rows.append({"name": row_name, "smiles": smi})
            mapping.append({"drug": name, "row_name": row_name, "weight": f"{w:.12g}"})
    if len({r["smiles"] for r in rows}) != len(rows):
        raise GuiPanelStop("Two panel structures share a SMILES; the panel scorer needs unique rows.")
    td.write_csv_exclusive(Path(args.out_csv), ("name", "smiles"), rows)
    td.write_csv_exclusive(Path(args.out_map), ("drug", "row_name", "weight"), mapping)
    return {"n_rows": len(rows), "n_drugs": len(panel), "input_sha256": td.sha256_file(args.out_csv),
            "map_sha256": td.sha256_file(args.out_map)}


def run_compose(args) -> dict:
    cfg = pr.load_config(args.config, args.config_sha256)
    winners = pr.load_winners(args.winners_config, args.winners_config_sha256, cfg)
    threshold = float(winners["threshold"]["value"])
    scores = td.read_csv_rows(args.panel_scores)
    mapping = td.read_csv_rows(args.structures_map)
    td_hash = {"panel_scores": td.sha256_file(args.panel_scores), "structures_map": td.sha256_file(args.structures_map),
               "member_probs": td.sha256_file(args.member_probs)}
    for key, want in (("panel_scores", args.panel_scores_sha256), ("structures_map", args.structures_map_sha256),
                      ("member_probs", args.member_probs_sha256)):
        if td_hash[key] != want:
            raise GuiPanelStop(f"{key} hash mismatch: {td_hash[key]} != {want}")
    probs = np.load(args.member_probs)
    names = [r["name"] for r in scores]
    if probs.ndim != 2 or probs.shape != (75, len(names)):
        raise GuiPanelStop(f"member probabilities have shape {probs.shape}, expected (75, {len(names)}).")
    saved = np.array([float(r["p_mean"]) for r in scores])
    if not np.allclose(probs.mean(axis=0), saved, atol=2e-8):
        raise GuiPanelStop("The member probabilities do not reproduce the saved panel means in the saved row order.")
    col = {n: i for i, n in enumerate(names)}
    by_drug = {}
    for m in mapping:
        if m["row_name"] not in col:
            raise GuiPanelStop(f"{m['row_name']} is missing from the saved panel scores.")
        by_drug.setdefault(m["drug"], []).append((col[m["row_name"]], float(m["weight"])))
    if sum(len(v) for v in by_drug.values()) != len(names):
        raise GuiPanelStop("The structures map does not cover exactly the scored rows.")
    out = []
    for drug, items in by_drug.items():
        w = np.array([x[1] for x in items])
        if abs(w.sum() - 1.0) > 1e-9:
            raise GuiPanelStop(f"{drug}: structure weights do not sum to 1.")
        member = probs[:, [x[0] for x in items]] @ w
        p = float(member.mean())
        out.append({"drug": drug, "n_structures": len(items), "p_mean": f"{p:.8f}",
                    "p_member_sd": f"{float(member.std(ddof=1)):.8f}", "p_min_member": f"{float(member.min()):.8f}",
                    "p_max_member": f"{float(member.max()):.8f}", "flag": int(p >= threshold),
                    "threshold": f"{threshold:.16g}", "winner": winners["winner"]})
    td.write_csv_exclusive(Path(args.out_csv), COLUMNS, out)
    return {"n_drugs": len(out), "flagged": [r["drug"] for r in out if r["flag"]], "threshold": threshold,
            "winner": winners["winner"], "input_sha256": td_hash, "out_sha256": td.sha256_file(args.out_csv)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    inp = sub.add_parser("input")
    for n in ("out-csv", "out-map"):
        inp.add_argument(f"--{n}", required=True)
    com = sub.add_parser("compose")
    for n in ("config", "config-sha256", "winners-config", "winners-config-sha256", "panel-scores", "panel-scores-sha256",
              "member-probs", "member-probs-sha256", "structures-map", "structures-map-sha256", "out-csv"):
        com.add_argument(f"--{n}", required=True)
    args = parser.parse_args(argv)
    print(json.dumps(run_input(args) if args.mode == "input" else run_compose(args)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
