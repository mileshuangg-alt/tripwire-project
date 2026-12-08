"""Bounded real-fit smoke for the D036 arm-2 screening stage with a qHTS stage-1 encoder.

Same design as the D022 CheMeleon smoke: the production prepare_screen_stage and fit_screen_stage
execute unchanged except that the module's epoch constant is set to 2 after preparation, so the real
Lightning Trainer, per-epoch checkpointing, selection and the selected-checkpoint -> pIC50 handoff
run on GPU with the real stage-1 encoder (updated-T121 architecture, seed id 20261101). It checks:
the encoder tensors are in the screening model exactly before fit and all stay trainable; they move
after the first epoch; the batch size is the sampled 16; the pIC50 destination takes the SELECTED
SCREENING encoder (not the qHTS file), has a fresh final projection and no Trainer, and its fit is
gated. It is not the 50-epoch run and qualifies nothing about trained performance.
Not executed: the 50-epoch screen, any pIC50 fit, the cell arrays.
Verification of pinned files only (no evidence list: this check IS evidence).
"""
from pathlib import Path
import hashlib
import json
import sys

PACKAGE = Path("/scratch/user/mhuang8/tripwire_staging/t121_d036_package_20261208")
PR = Path("/scratch/user/mhuang8/d012_runtime_qualification_20261110/tripwire-project")
DATASET = PR / "cyp/data/cyp-challenge-TRAIN_inhibition.csv"
DATASET_SHA256 = "b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278"
ORIGINAL_SPLIT = PR / "cyp/artifacts/cyp_baseline/molecule_split_assignments.csv"
ORIGINAL_SPLIT_SHA256 = "4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902"
SPLIT_MANIFEST = PR / "cyp/artifacts/cyp_007/split_manifests/rep_01_fold_01.json"
ENCODER = Path("/scratch/user/mhuang8/tripwire_staging/d036_stage1_20261208/out/t121_s20261101/qhts_encoder.pt")
ENCODER_SHA256 = "16bf310d031640f9486ed2714aa3407cdcc8e9477cee9f26b31a0ccd77a9fb65"
SMOKE_EPOCHS = 2
SEED = 20261101

out = PACKAGE / "results/d036_qhts_smoke"
if out.exists():
    raise SystemExit(f"STOP: refusing to overwrite {out}")
sys.path[:0] = [str(PACKAGE / "cyp/scripts"), str(PACKAGE / "executor_source")]

import pandas as pd
import torch

if not torch.cuda.is_available():
    raise SystemExit("STOP: batch job cannot access CUDA.")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


import t121_screen_chain_run as launcher
from qhts_pretrain import QhtsEncoder

pins = json.loads((PACKAGE / "d036_pins.json").read_text())
verified_files = launcher.verify_pinned_files(pins["pinned_files"])
encoder = QhtsEncoder.load(ENCODER, expected_sha256=ENCODER_SHA256)
assert encoder.provenance["arm"] == "t121" and encoder.provenance["seed"] == SEED
assert sha(DATASET) == DATASET_SHA256
assert sha(ORIGINAL_SPLIT) == ORIGINAL_SPLIT_SHA256

import cyp007_cell_fit as cell_fit
import qhts_pretrain as qhts_module
import t121_screen_stage as stage
import t121_weighted_training as weighted

for module, role in (
    (stage, "screen_stage"), (weighted, "weighted_training"),
    (cell_fit, "executor_cell_fit"), (qhts_module, "qhts_module"),
):
    assert Path(module.__file__).resolve() == Path(verified_files[role]["path"]).resolve(), role

out.mkdir(parents=True)
prepared = stage.prepare_screen_stage(
    **dict(pins["screen_inputs"]),
    proposal_path=pins["proposal_path"],
    output_dir=out / "preparation",
    training_seed=SEED,
    qhts_encoder=encoder,
)
model = prepared["model"]
assert prepared["sampled_config"]["batch_size"] == 16
for key, value in model.message_passing.state_dict().items():
    assert torch.equal(value, encoder.state_dict[key]), f"qHTS encoder not in the screening model: {key}"
assert all(p.requires_grad for p in model.message_passing.parameters())
preparation = json.loads((out / "preparation" / "preparation.json").read_text())
assert preparation["qhts_encoder"]["encoder_sha256"] == ENCODER_SHA256
assert stage.SCREEN_EPOCHS == 50
stage.SCREEN_EPOCHS = SMOKE_EPOCHS  # read at call time by fit_screen_stage
selected = stage.fit_screen_stage(prepared, authorize_training=True)

directory = out / "preparation" / "epoch_checkpoints"
selection = json.loads((directory / "selection.json").read_text())
records = selection["records"]
assert [r["epoch"] for r in records] == list(range(SMOKE_EPOCHS))
for record in records:
    assert Path(record["checkpoint"]).is_file()
    assert sha(record["checkpoint"]) == record["sha256"]
    assert record["score"] == record["score"] and abs(record["score"]) < float("inf")
best = min(records, key=lambda r: (r["score"], r["epoch"]))
assert selection["selected"] == best == selected

checkpoints = [torch.load(r["checkpoint"], map_location="cpu", weights_only=False) for r in records]
steps = [c["global_step"] for c in checkpoints]
assert steps[0] > 0 and steps[1] == 2 * steps[0], steps
assert [c["epoch"] for c in checkpoints] == [0, 1]
group_lrs = [[g["lr"] for g in c["optimizer_states"][0]["param_groups"]] for c in checkpoints]
encoder_keys = [k for k in checkpoints[0]["state_dict"] if k.startswith("message_passing.")]
assert encoder_keys
moved = [k for k in encoder_keys
         if not torch.equal(checkpoints[0]["state_dict"][k], encoder.state_dict[k[len("message_passing."):]])]
assert moved, "encoder did not move from the stage-1 tensors after one epoch"
assert any(not torch.equal(checkpoints[0]["state_dict"][k], checkpoints[1]["state_dict"][k]) for k in encoder_keys)
head_shapes = sorted({
    tuple(v.shape) for k, v in checkpoints[0]["state_dict"].items()
    if v.ndim == 2 and k.startswith("predictor.ffn.")
})
assert (4, 2000) in head_shapes, head_shapes

routed = cell_fit.route_d007_fold(
    dataframe=pd.read_csv(DATASET),
    original_split_dataframe=pd.read_csv(ORIGINAL_SPLIT),
    split_manifest=json.loads(SPLIT_MANIFEST.read_text()),
    training_seed=SEED,
)
prefit = stage.prepare_selected_screen_handoff(
    prepared_screen=prepared,
    selected_record=selected,
    training_dataframe=routed["training_dataframe"],
    validation_dataframe=routed["validation_dataframe"],
    config_name="D007-T121",
    training_seed=SEED,
)
destination = prefit["model"]
assert prefit["stage_initialization"] == "screen_shared_weights_fresh_pic50_state"
assert getattr(destination, "_trainer", None) is None
selected_state = torch.load(selected["checkpoint"], map_location="cpu", weights_only=False)["state_dict"]
for key, value in destination.state_dict().items():
    if key.startswith("message_passing."):
        assert torch.equal(value, selected_state[key]), f"selected screening encoder not transferred: {key}"
final = prefit["screen_to_pic50_transition"]["final_projection"]
assert not torch.equal(destination.state_dict()[final + ".weight"], selected_state[final + ".weight"]), "final projection was transferred"
assert prefit["screen_to_pic50_transition"]["optimizer_state_transferred"] is False
assert prefit["screen_to_pic50_transition"]["scheduler_state_transferred"] is False
assert prefit["train_loader"].batch_sampler.batch_size == 16
try:
    weighted.fit_prepared_t121_pic50_stage(prefit_state=prefit, checkpoint_dir=out / "unused")
except RuntimeError as exc:
    assert "not authorized" in str(exc)
else:
    raise AssertionError("pIC50 fit ran without authorization")
assert not (out / "unused").exists()

result = {
    "status": "PASS",
    "scope": "D036 qHTS arm-2 screening real Trainer.fit smoke (2 epochs) with the stage-1 encoder (updated-T121 seed 20261101), selected-checkpoint pIC50 handoff, authorization gate",
    "epochs_run": SMOKE_EPOCHS,
    "optimizer_group_lrs_per_epoch": group_lrs,
    "head_weight_shapes": [list(w) for w in head_shapes],
    "encoder_tensors_moved_after_epoch_0": len(moved),
    "global_steps_per_epoch": steps[0],
    "scores": [r["score"] for r in records],
    "selected_epoch": selected["epoch"],
    "selected_checkpoint_sha256": selected["sha256"],
    "handoff": "PASS",
    "pic50_destination_has_no_trainer": True,
    "pic50_authorization_gate": "PASS",
    "qhts_encoder_sha256": ENCODER_SHA256,
    "qhts_config_sha256": verified_files["qhts_config"]["sha256"],
    "qhts_module_sha256": verified_files["qhts_module"]["sha256"],
    "screen_stage_sha256": verified_files["screen_stage"]["sha256"],
    "weighted_training_sha256": verified_files["weighted_training"]["sha256"],
    "verified_files": verified_files,
    "split_manifest_sha256": sha(SPLIT_MANIFEST),
    "check_py_sha256": sha(__file__),
    "not_executed": [
        "50-epoch screening run",
        "any pIC50 fit",
        "150-cell arrays",
        "trained screening checkpoint performance",
    ],
}
(out / "result.json").write_text(json.dumps(result, indent=2, default=str) + "\n")
print(json.dumps(result, indent=2, default=str), flush=True)
print("SAVED:", out, flush=True)
