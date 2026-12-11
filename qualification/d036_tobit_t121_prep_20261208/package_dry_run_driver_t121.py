"""Dry run of the production sequence from the package alone, outside the repo, under python -I (CPU, 2 epochs)."""
import sys, json, time, hashlib
from pathlib import Path
pkg = Path(sys.argv[1]); out = Path(sys.argv[2]); epochs = int(sys.argv[3])
cfg_json = json.loads((pkg / "cyp/artifacts/d036_qhts/qhts_censored_config.json").read_text())
sys.path[:0] = [str(pkg / "cyp/scripts")]
import qhts_pretrain as q, qhts_tobit as t, torch
assert str(Path(q.__file__).resolve()).startswith(str(pkg.resolve())), q.__file__
assert str(Path(t.__file__).resolve()).startswith(str(pkg.resolve())), t.__file__
t0 = time.perf_counter()
ids, smiles, y, cen = t.load_tobit_table(pkg / cfg_json["dataset"]["path"], expected_sha256=cfg_json["dataset"]["sha256"])
assign = q.validation_split(ids, smiles)
cfg = q.arm_config("t121", 20261101, proposal_path=pkg / "inputs/trial_121_proposal.json")
prep = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=cfg, seed=20261101, output_dir=out, validation_assignments=assign)
print("prepared", prep["counts"], round(time.perf_counter()-t0, 1), "s", flush=True)
t0 = time.perf_counter()
rec = t.fit_tobit_stage(prep, epochs=epochs, dataset_sha256=cfg_json["dataset"]["sha256"], arm="t121", authorize_training=True, accelerator="cpu")
print("fit seconds", round(time.perf_counter()-t0, 1), "selected_epoch", rec["selected_epoch"], flush=True)
print("val_nll", [round(h["macro_val_tobit_nll"], 4) for h in rec["history"]], flush=True)
enc = q.QhtsEncoder.load(rec["encoder_path"], expected_sha256=rec["encoder_sha256"])
print("encoder loads; arm", enc.provenance["arm"], "loss_form", enc.provenance["loss_form"], "sha", enc.sha256, flush=True)
m = q.build_qhts_model(cfg); print("applies to consuming model:", q.apply_qhts_encoder(m, enc, cfg)["arm"], flush=True)
