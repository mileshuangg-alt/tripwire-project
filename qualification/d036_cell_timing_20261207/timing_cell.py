"""D036 arm-4 C0 cell timing (Slurm batch, one L40S). Approved one-off scope: time ONE C0 + qHTS
pIC50 cell (cell 0: trial 1, repetition 1, fold 1, seed 20261101) with the frozen D007 executor.
Stage 1 (3-epoch C0 encoder, seed 20261101) is trained first ONLY to supply an encoder for the
timing; it is a timing artifact, not the production encoder, and is not registered. Reads no
protected labels (the cell routes the frozen fold from the development data). Refuses to reuse --out.

Usage: python -I timing_cell.py --package PACKAGE_DIR --inputs-root REPO_ROOT_ON_COREHPC --out NEW_DIR
"""
from pathlib import Path
import argparse, hashlib, json, sys, time

PINS = {  # frozen inputs; mismatch => STOP (values from the local repo copies and the frozen cell-0 result.json)
    "cyp/data/cyp-challenge-TRAIN_inhibition.csv": "b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278",
    "cyp/artifacts/cyp_baseline/molecule_split_assignments.csv": "4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902",
    "cyp/artifacts/cyp_007/split_manifests/rep_01_fold_01.json": "16aa90c786039b3f6f3ffeb071035742ca1641dbc9232c73eaa780a7f92e18df",
}
SEED, STAGE1_EPOCHS = 20261101, 3
parser = argparse.ArgumentParser()
parser.add_argument("--package", required=True, type=Path)
parser.add_argument("--inputs-root", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
if args.out.exists():
    raise SystemExit(f"STOP: refusing to reuse {args.out}")
pkg, root = args.package, args.inputs_root

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

bad = [n for d, n in (l.split(None, 1) for l in (pkg / "SHA256SUMS.txt").read_text().splitlines())
       if sha(pkg / n.strip()) != d]
if bad:
    raise SystemExit(f"STOP: package hash mismatch: {bad}")
badin = {rel: sha(root / rel) for rel, d in PINS.items() if sha(root / rel) != d}
if badin:
    raise SystemExit(f"STOP: frozen input hash mismatch: {badin}")
print("package and frozen inputs verified", flush=True)

sys.path[:0] = [str(pkg / "cyp/scripts"), str(pkg / "executor_source")]
import torch
if not torch.cuda.is_available():
    raise SystemExit("STOP: no CUDA device.")
import chemprop, lightning
print("torch", torch.__version__, "chemprop", chemprop.__version__, "lightning", lightning.__version__,
      "device", torch.cuda.get_device_name(0), flush=True)
import qhts_pretrain as q
import c0_qhts_cell as cell

cfg_json = json.loads((pkg / "cyp/artifacts/d036_qhts/qhts_pretrain_config.json").read_text())
table = q.load_qhts_table(pkg / cfg_json["dataset"]["path"], expected_sha256=cfg_json["dataset"]["sha256"])
args.out.mkdir(parents=True)
report = {"torch": torch.__version__, "chemprop": chemprop.__version__, "lightning": lightning.__version__,
          "device": torch.cuda.get_device_name(0), "stage1_epochs": STAGE1_EPOCHS}

t0 = time.perf_counter()
assign = q.validation_split(table[0], table[1])
report["stage1_split_seconds"] = time.perf_counter() - t0
proposal = pkg / "inputs/c0_trial_001_proposal.json"
cfg = q.arm_config("c0", SEED, proposal_path=proposal)
prep = q.prepare_qhts_stage(table=table, config=cfg, seed=SEED, output_dir=args.out / "stage1",
                            validation_assignments=assign)
t0 = time.perf_counter()
rec = q.fit_qhts_stage(prep, epochs=STAGE1_EPOCHS, dataset_sha256=cfg_json["dataset"]["sha256"], arm="c0",
                       authorize_training=True, accelerator="gpu")
report["stage1_fit_seconds"] = time.perf_counter() - t0
print("stage1 fit", round(report["stage1_fit_seconds"], 1), "s", flush=True)
enc_path = Path(rec["encoder_path"]) if "encoder_path" in rec else args.out / "stage1" / "qhts_encoder.pt"
enc = q.QhtsEncoder.load(enc_path, expected_sha256=sha(enc_path))

run_root = args.out / "cell_root"
cell_dir = run_root / "trials" / "trial_001" / "cells" / "cell_000"
cell_dir.mkdir(parents=True)
(run_root / "trials" / "trial_001" / "proposal.json").write_bytes(proposal.read_bytes())
(cell_dir / "cell_plan.json").write_text(json.dumps(
    {"trial_index": 1, "cell_index": 0, "repetition": 1, "fold": 1, "seed": SEED}) + "\n")
t0 = time.perf_counter()
result = cell.run_c0_qhts_cell(
    run_root=run_root, trial_index=1, cell_index=0,
    dataset_path=root / "cyp/data/cyp-challenge-TRAIN_inhibition.csv",
    original_split_path=root / "cyp/artifacts/cyp_baseline/molecule_split_assignments.csv",
    split_manifest_root=root / "cyp/artifacts/cyp_007/split_manifests",
    qhts_encoders_by_seed={SEED: enc}, authorize_training=True)
report["cell_seconds"] = time.perf_counter() - t0
prov = json.loads((cell_dir / "provenance.json").read_text())
report["cell_epochs_completed"] = prov["epochs_completed"]
report["cell_macro_st_rae_for_reference_only"] = result["macro_st_rae"]
report["frozen_c0_cell0_macro_st_rae"] = 0.6930383569293954
(args.out / "timing_cell.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2), flush=True)
