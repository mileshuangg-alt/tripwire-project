"""D036 censored-regression (Tobit) stage 1 production run: one updated-T121 qHTS encoder for one seed id.

Runs only after the config is frozen at a GO (status frozen_at_GO_*). Verifies every package file
against SHA256SUMS.txt, requires the packaged BCE config to be the one the censored config derives
from, loads the prepared v2 dataset by its pinned hash, and trains for the config's epoch count on
the GPU. Writes only to a NEW --out directory (qhts_encoder.pt, qhts_stage_record.json,
validation_split.csv). No protected labels are read. Never resumes; a failed run is resubmitted
into a new directory. Architecture and schedule are the trial_121 proposal's (inputs/trial_121_proposal.json).

Usage: python -I stage1_tobit_production.py --package DIR --seed SEED --out NEW_DIR
"""
from pathlib import Path
import argparse, hashlib, json, sys, time

parser = argparse.ArgumentParser()
parser.add_argument("--package", required=True, type=Path)
parser.add_argument("--seed", required=True, type=int)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
if args.out.exists():
    raise SystemExit(f"STOP: refusing to reuse {args.out}")
pkg = args.package

for line in (pkg / "SHA256SUMS.txt").read_text().splitlines():
    digest, name = line.split(None, 1)
    if hashlib.sha256((pkg / name.strip()).read_bytes()).hexdigest() != digest:
        raise SystemExit(f"STOP: package hash mismatch: {name}")
cfg_json = json.loads((pkg / "cyp/artifacts/d036_qhts/qhts_censored_config.json").read_text())
if not str(cfg_json["status"]).startswith("frozen_at_GO_"):
    raise SystemExit(f"STOP: config not frozen: {cfg_json['status']}")
base_path = pkg / cfg_json["derived_from"]["path"]
if hashlib.sha256(base_path.read_bytes()).hexdigest() != cfg_json["derived_from"]["sha256"]:
    raise SystemExit("STOP: packaged BCE config is not the one the censored config derives from")
if args.seed not in cfg_json["seeds"]:
    raise SystemExit(f"STOP: seed {args.seed} not in the frozen seed list")

sys.path[:0] = [str(pkg / "cyp/scripts")]
import torch
if not torch.cuda.is_available():
    raise SystemExit("STOP: no CUDA device.")
import qhts_pretrain as q
import qhts_tobit as t

t0 = time.perf_counter()
ids, smiles, y, cen = t.load_tobit_table(pkg / cfg_json["dataset"]["path"], expected_sha256=cfg_json["dataset"]["sha256"])
assign = q.validation_split(ids, smiles)
proposal = pkg / "inputs/trial_121_proposal.json"
cfg = q.arm_config("t121", args.seed, proposal_path=proposal)
prep = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=cfg, seed=args.seed, output_dir=args.out,
                             validation_assignments=assign)
print(f"arm=t121 seed={args.seed} prepared {prep['counts']} in {time.perf_counter()-t0:.1f}s", flush=True)
print("standardization", json.dumps(prep["standardization"]), flush=True)
t0 = time.perf_counter()
rec = t.fit_tobit_stage(prep, epochs=cfg_json["epochs"], dataset_sha256=cfg_json["dataset"]["sha256"],
                        arm="t121", authorize_training=True, accelerator="gpu")
hist = [h["macro_val_tobit_nll"] for h in rec["history"]]
print(f"fit {time.perf_counter()-t0:.1f}s epochs={len(hist)} selected_epoch={rec['selected_epoch']} "
      f"val_nll first={hist[0]:.4f} last={hist[-1]:.4f} best={min(hist):.4f} "
      f"finite={all(h == h and abs(h) != float('inf') for h in hist)}", flush=True)
print("sigma_standardized first", [round(s, 3) for s in rec["history"][0]["sigma_standardized"]],
      "last", [round(s, 3) for s in rec["history"][-1]["sigma_standardized"]], flush=True)
print("encoder_sha256", rec["encoder_sha256"], flush=True)
