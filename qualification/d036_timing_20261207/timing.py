"""D036 stage-1 qHTS timing on the real prepared dataset (Slurm batch, one L40S).

Approved one-off scope (2026-12-07): 3 epochs of stage 1 for each architecture
(T121 and C0), measured; extrapolated to 50 epochs by arithmetic. Trains nothing
that is kept for use: encoders are written only to the NEW --out directory and are
not registered. No protected labels are read. Refuses to reuse --out.

Usage: python -I timing.py --package PACKAGE_DIR --out NEW_DIR
"""
from pathlib import Path
import argparse, hashlib, json, sys, time

TIMING_EPOCHS = 3
SEED = 20261101
parser = argparse.ArgumentParser()
parser.add_argument("--package", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
if args.out.exists():
    raise SystemExit(f"STOP: refusing to reuse {args.out}")
pkg = args.package

# 1. pinned-file verification: every package file must match SHA256SUMS before import.
bad = []
for line in (pkg / "SHA256SUMS.txt").read_text().splitlines():
    digest, name = line.split(None, 1)
    name = name.strip().lstrip("*")
    if hashlib.sha256((pkg / name).read_bytes()).hexdigest() != digest:
        bad.append(name)
if bad:
    raise SystemExit(f"STOP: hash mismatch: {bad}")
print("package files verified:", len((pkg / "SHA256SUMS.txt").read_text().splitlines()), flush=True)

sys.path[:0] = [str(pkg / "cyp/scripts")]
import torch
if not torch.cuda.is_available():
    raise SystemExit("STOP: no CUDA device.")
import chemprop, lightning
print("torch", torch.__version__, "chemprop", chemprop.__version__, "lightning", lightning.__version__,
      "device", torch.cuda.get_device_name(0), flush=True)

import qhts_pretrain as q
cfg_json = json.loads((pkg / "cyp/artifacts/d036_qhts/qhts_pretrain_config.json").read_text())
ds = pkg / cfg_json["dataset"]["path"]
table = q.load_qhts_table(ds, expected_sha256=cfg_json["dataset"]["sha256"])  # hash-verified real loading path
print("loaded", len(table[0]), "compounds", flush=True)
args.out.mkdir(parents=True)
t0 = time.perf_counter()
assign = q.validation_split(table[0], table[1])
split_s = time.perf_counter() - t0
parts = [a["partition"] for a in assign.values()]
counts = {p: parts.count(p) for p in set(parts)}
print("split", counts, f"{split_s:.1f}s", flush=True)
proposal = pkg / "inputs/trial_121_proposal.json"
report = {"split_seconds": split_s, "split_counts": counts, "timing_epochs": TIMING_EPOCHS,
          "torch": torch.__version__, "chemprop": chemprop.__version__, "lightning": lightning.__version__,
          "device": torch.cuda.get_device_name(0), "arms": {}}
for arm in ("t121", "c0"):
    cfg = q.arm_config(arm, SEED, proposal_path=proposal)
    t0 = time.perf_counter()
    prep = q.prepare_qhts_stage(table=table, config=cfg, seed=SEED, output_dir=args.out / arm / "stage",
                                validation_assignments=assign)
    prep_s = time.perf_counter() - t0
    t0 = time.perf_counter()
    rec = q.fit_qhts_stage(prep, epochs=TIMING_EPOCHS, dataset_sha256=cfg_json["dataset"]["sha256"], arm=arm,
                           authorize_training=True, accelerator="gpu")
    fit_s = time.perf_counter() - t0
    per_epoch = fit_s / TIMING_EPOCHS
    report["arms"][arm] = {"batch_size": cfg.batch_size, "prepare_seconds": prep_s, "fit_seconds": fit_s,
                           "seconds_per_epoch": per_epoch, "extrapolated_50_epochs_seconds": per_epoch * 50,
                           "val_bce": [h["macro_val_bce"] for h in rec["history"]]}
    print(arm, f"prep {prep_s:.1f}s fit {fit_s:.1f}s -> {per_epoch:.2f}s/epoch; 50 epochs ~ {per_epoch*50/60:.1f} min", flush=True)
(args.out / "timing.json").write_text(json.dumps(report, indent=2) + "\n")
print("wrote", args.out / "timing.json", flush=True)
