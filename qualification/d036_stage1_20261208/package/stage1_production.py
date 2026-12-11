"""D036 stage 1 production run: one qHTS encoder for one arm and one seed id (GO 2026-12-08).

Verifies every package file against SHA256SUMS.txt, requires the frozen config status, loads the
prepared dataset by its pinned hash, and trains for the config's epoch count on the GPU. Writes
only to a NEW --out directory (qhts_encoder.pt, qhts_stage_record.json, validation_split.csv).
No protected labels are read. Never resumes; a failed run is resubmitted into a new directory.

Usage: python -I stage1_production.py --package DIR --arm {t121,c0} --seed SEED --out NEW_DIR
"""
from pathlib import Path
import argparse, hashlib, json, sys, time

parser = argparse.ArgumentParser()
parser.add_argument("--package", required=True, type=Path)
parser.add_argument("--arm", required=True, choices=("t121", "c0"))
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
cfg_json = json.loads((pkg / "cyp/artifacts/d036_qhts/qhts_pretrain_config.json").read_text())
if cfg_json["status"] != "frozen_at_GO_20261208":
    raise SystemExit(f"STOP: config not frozen: {cfg_json['status']}")
if args.seed not in cfg_json["seeds"]:
    raise SystemExit(f"STOP: seed {args.seed} not in the frozen seed list")

sys.path[:0] = [str(pkg / "cyp/scripts")]
import torch
if not torch.cuda.is_available():
    raise SystemExit("STOP: no CUDA device.")
import qhts_pretrain as q

t0 = time.perf_counter()
table = q.load_qhts_table(pkg / cfg_json["dataset"]["path"], expected_sha256=cfg_json["dataset"]["sha256"])
assign = q.validation_split(table[0], table[1])
proposal = pkg / ("inputs/trial_121_proposal.json" if args.arm == "t121" else "inputs/c0_trial_001_proposal.json")
cfg = q.arm_config(args.arm, args.seed, proposal_path=proposal)
prep = q.prepare_qhts_stage(table=table, config=cfg, seed=args.seed, output_dir=args.out,
                            validation_assignments=assign)
print(f"arm={args.arm} seed={args.seed} prepared {prep['counts']} in {time.perf_counter()-t0:.1f}s", flush=True)
t0 = time.perf_counter()
rec = q.fit_qhts_stage(prep, epochs=cfg_json["epochs"], dataset_sha256=cfg_json["dataset"]["sha256"],
                       arm=args.arm, authorize_training=True, accelerator="gpu")
hist = [h["macro_val_bce"] for h in rec["history"]]
print(f"fit {time.perf_counter()-t0:.1f}s epochs={len(hist)} selected_epoch={rec['selected_epoch']} "
      f"val_bce first={hist[0]:.4f} last={hist[-1]:.4f} best={min(hist):.4f} "
      f"finite={all(h == h and abs(h) != float('inf') for h in hist)}", flush=True)
print("encoder_sha256", rec["encoder_sha256"], flush=True)
