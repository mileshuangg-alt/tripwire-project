"""Verified paths, hashes and settings for the live GUI backend (GUI demo, session 1).

Every value here was checked in this project: hashes against the recorded run manifests, paths against
the local copies. Nothing here is a scientific setting; the model selections come from the existing
decisions (D028 CYP potency, D018 Amendment 6 PXR potency, D025 screen heads) and the frozen scripts.
"""
from pathlib import Path

REPO = Path("/Users/mileshuang/Desktop/tripwire-project")
MODELS = Path("/Users/mileshuang/tripwire_models")
PYTHON = "/opt/homebrew/Caskroom/miniforge/base/envs/tripwire_cyp002/bin/python"
WORKER = REPO / "gui_backend" / "worker.py"
LOG_DIR = REPO / "gui_backend" / "logs"

# ---- panel inputs (source records: PubChem; itraconazole mixture representation per the session-1 log)
PANEL_TABLE = REPO / "analysis/gui_panel_identity_20261126/panel_identity_inputs.csv"
ITRACONAZOLE_ISOMERS = REPO / "analysis/gui_panel_identity_20261126/itraconazole_cis_isomers.csv"

BATCH_SIZE = 64

# ---- CYP potency: 150-member updated-T121 equal-weight mean (D028), script t121_potency_predict.py
CYP_POTENCY = {
    "run_root": MODELS / "run_root",
    "trial_index": 121,
    "cells": list(range(150)),
    "dataset": REPO / "cyp/data/cyp-challenge-TRAIN_inhibition.csv",
    "dataset_sha256": "b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278",
    "original_split": REPO / "cyp/artifacts/cyp_baseline/molecule_split_assignments.csv",
    "original_split_sha256": "4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902",
    "split_manifest_root": REPO / "cyp/artifacts/cyp_007/split_manifests",
    "executor_source_dir": REPO / "t121_d029_build_20261126/t121_d029_package_20261126/executor_source",
    "executor_source_sha256": "625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b",
    "package_root": REPO,
    "reference_dir": REPO / "t121_valinf_full_20261118/full_cells_000_149",
    "reference_tolerance": 1e-5,
    "script": REPO / "cyp/scripts/t121_potency_predict.py",
    "script_sha256": "1e236efe54d5ec58e632b5f6dcf5b8904cdb7d5ce1f63ce0b67d387fd0830f37",
}

# ---- PXR potency: five-seed multitask mean, aux-off secondary (D018 Amendment 6)
PXR_POTENCY = {
    "artifact_dir": REPO / "pxr/artifacts/pxr002_aux_v2",
    "final_root": MODELS / "pxr002_final_20261118",
    "final_plan_sha256": "3862c5dc38f93952337bfea4edbb60be74614373b4fd6fc88dbd2d9e68455dcf",
    "recorded_manifest": REPO / "analysis/cyp_011_potency_20261126/pxr_potency_run_20261126/pxr_potency_manifest.json",
    "script": REPO / "pxr/scripts/pxr002_predict_frame.py",
    "script_sha256": "561274ce955761801c716c05e3a95ab7b14b8a4c0febb640e11aaa36f25b5d3b",
    "accelerator": "cpu",
}

# ---- screen predictions: CYP r1 epoch_016 and PXR 8.25 uM stage-1 seeds (D025), screen_predict.py
SCREEN = {
    "cyp_pins": REPO / "cyp/artifacts/screen_heads_smoke/cyp_r1_pins.json",
    "cyp_pins_sha256": "0e5160782f3289924d77acaa78d33798e3916a30583bb45d73cd4405d2e147f9",
    "pxr_pins": REPO / "pxr/artifacts/screen_heads_smoke/pxr_stage1_pins.json",
    "pxr_pins_sha256": "144695415cb940d52f47717d26d7eae07a4297850b7a0f838886398c58d7257d",
    "path_root": MODELS / "corehpc_mirror",
    "threads": 2,
    "script": REPO / "cyp/scripts/screen_predict.py",
    "script_sha256": "7c0adfa4bde9f1323157f87ca37850774ff0e7523268a69a53fe4d6182a647b7",
}

# ---- per-drug two-arm report (saved panel run + sourced exposure scenarios); data, not model settings
PANEL_REPORT = {
    "predictions": REPO / "analysis/gui_panel_predictions_20261128/run/panel_predictions.csv",
    "predictions_sha256": "80f56ee1e6195448803424173bddf03c651470082cf2f993d56a90bd6304b62a",
    "run_date": "2026-11-28",
    "scenarios": REPO / "gui_backend/data/panel_report_20261128/scenario_inputs.csv",
    "scenarios_sha256": "f8a846ecdb6dd9f2c4926c3dafcf8be749a4e847d049017931d08c76e0013aeb",
    "status": REPO / "gui_backend/data/panel_report_20261128/panel_status.csv",
    "status_sha256": "713a0b8cea5d47529acd59bea4b319f376e4868000bfa76406dad16bf049f77b",
    "reference_ratio": 0.02,       # ICH M12 reference ratio named in the report brief
    "pxr_rule_threshold": 1.0,     # fixed proposed rule: three-seed mean screen log2fc > 1 (strict)
}
