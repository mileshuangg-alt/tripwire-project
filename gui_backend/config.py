"""Verified paths, hashes and settings for the live GUI backend (GUI demo, session 1).

Every value here was checked in this project: hashes against the recorded run manifests, paths against
the local copies. Nothing here is a scientific setting; the model selections come from the existing
decisions (D028 CYP potency, D018 Amendment 6 PXR potency, D025 screen heads) and the frozen scripts.

Machine-dependent locations: the repository root follows this file, the model folder is
$TRIPWIRE_MODELS (default ~/tripwire_models), and workers run under the interpreter running the server.
"""
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MODELS = Path(os.environ.get("TRIPWIRE_MODELS") or Path.home() / "tripwire_models").expanduser().resolve()
PYTHON = sys.executable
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
    "executor_source_dir": REPO / "qualification/t121_executor_source_20261117",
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

# ---- per-drug predicted interaction profile (saved panel run only); fixed rules, not model settings
PANEL_REPORT = {
    "predictions": REPO / "analysis/gui_panel_predictions_20261128/run/panel_predictions.csv",
    "predictions_sha256": "80f56ee1e6195448803424173bddf03c651470082cf2f993d56a90bd6304b62a",
    "run_date": "2026-11-28",
    "scenario_uM": 8.25,                  # fixed scenario concentration for the inhibition ratio and the PXR screen
    "inhibition_ratio_cutoff": 1.25,      # FDA in vitro criterion: 1 + scenario/IC50 >= 1.25 (IC50 used as Ki)
    "induction_log2fc_cutoff": 1.0,       # 2-fold: three-seed mean screen log2fc >= 1 (supersedes D027 strict > 1)
}

# ---- panel head outputs (saved run only): 3A4/2D6 TDI probability (D038 v3 heads, persisted) and PXR-005 pEC50/Emax
PANEL_HEADS = {
    "predictions": REPO / "analysis/gui_panel_heads_20261210/panel_heads.csv",
    "predictions_sha256": "54b3e6791fb3d396e014392900f20aa861b3c873538b791ddd077ba68bc6c6d9",
    "manifest": REPO / "analysis/gui_panel_heads_20261210/panel_heads_manifest.json",
    "run_date": "2026-12-10",
}

# ---- P-gp inhibition scores for the panel (saved run only; D056): frozen v1 winner (arm C, threshold in the winners config) applied to the panel
PANEL_PGP = {
    "predictions": REPO / "analysis/gui_panel_pgp_20261211/panel_pgp.csv",
    "predictions_sha256": "ec8f29e6e84aaff2f7bf44b6c00480ce748924b4db8fa7ff2b93274b269951f3",
    "winners": REPO / "cyp/artifacts/d056_pgp/pgp_winners_v1.json",
    "winners_sha256": "5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78",
    "run_date": "2026-12-11",
}

# ---- hERG liability and P-gp substrate scores for the panel (saved runs only; display notes, no effect on any estimate or verdict).
# hERG: frozen rung 3 head and cutoff (D070, D071). P-gp substrate: pinned scorer manifest and cutoff (D072). Scores are made by
# cyp/scripts/ext_gui_panel_run.sh and composed per drug (itraconazole: mean of its four cis isomers).
PANEL_HERG = {
    "label": "hERG", "head": "rung3",
    "predictions": REPO / "analysis/gui_panel_ext_20261217/panel_herg.csv",
    "predictions_sha256": "6e2a9bd9b792eb2c291509f981328cc8d0f1488c88285be2f093db36c0bcf300",
    "frozen": REPO / "cyp/artifacts/d068_herg/herg_head_rung3_v1.json",
    "frozen_sha256": "c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a",
    "run_date": "2026-12-17",
}
PANEL_PGPSUB = {
    "label": "P-gp substrate", "head": "pgpsub_C",
    "predictions": REPO / "analysis/gui_panel_ext_20261217/panel_pgpsub.csv",
    "predictions_sha256": "6dae69379bb0714ec22d9a21dce1d7e61f6e29039504a62623518665cf1e8dcb",
    "frozen": REPO / "analysis/cyp_017_pgpsub_heads_20261217/pgpsub_scorer_manifest.json",
    "frozen_sha256": "9fb1272b00757b5b708b27491eeb579c46e5763e44c70754d18ba52fa34b1e08",
    "run_date": "2026-12-17",
}

# ---- verdict cutoffs for the results card (named constants; the values are frozen by the project owner, not chosen in code)
# 150-member mean 3A4 TDI probability at or above this value routes the drug to the TDI card (frozen 2026-12-10 at 0.40;
# evidence: analysis/cyp3a4_tdi_reference_check_20261210/). The tier boundaries for the exposure-multiple badge were frozen as working values in D050.
TDI_THRESHOLD = 0.40

# ---- CYP3A4 fraction metabolized (fm) of each panel drug, used only when the drug is the victim in a pair.
# SEEDED UNFROZEN: no value has been chosen. Each entry is for the project owner to freeze against literature
# (set "fm" to a number in [0, 1] and fill "source"); until then the victim exposure multiple reads "unavailable".
FM_CYP3A4 = {
    name: {"fm": None, "source": None, "status": "unfrozen: literature freeze needed"}
    for name in ("fluvoxamine", "fluoxetine", "paroxetine", "mirabegron", "clarithromycin", "itraconazole",
                 "erythromycin", "verapamil", "fluconazole", "rifampin", "carbamazepine", "phenytoin",
                 "ritonavir", "levetiracetam", "pregabalin")
}
# Stated by the project owner on 2026-12-10: rifampin is cleared by deacetylation (AADAC), not CYP3A4, so its CYP3A4 fm is
# approximately zero and no CYP3A4-mediated effect on its exposure is expected. No literature source is recorded yet.
FM_CYP3A4["rifampin"] = {"fm": 0.0, "cyp3a4_cleared": False, "cleared_by": "deacetylation",
                         "source": "stated by the project owner 2026-12-10 (AADAC deacetylation); literature source not yet recorded",
                         "status": "stated by the project owner; fm approximately zero taken as 0; literature freeze needed"}

# ---- route 2 (D044): frozen drug-specific unbound Cmax and parent molecular weights for the induction score.
# unbound_cmax.csv is a transcription of the frozen input file (source_sha256) and is itself hash-pinned; the molecular weights are
# parent-only (never salt), computed from the panel parent structures.
PANEL_PK = {
    "path": REPO / "analysis/gui_route2_pk_inputs_20261211/unbound_cmax.csv",
    "sha256": "7b254faa0fdc4c2ec1b0226a890b318fb4f821ab8079856c61f334294f0a335b",
    "source": REPO / "analysis/gui_route2_pk_inputs_20261211/tripwire-route-2-pk-and-fda-tables.md",
    "source_sha256": "f924084f0031ed7931000439a9da54953cae21dec71d05ea185d71189af25bc7",
}
# FDA-classified strong CYP3A index inducers (frozen input file, FDA reference table). The strong-induction edge is the lowest
# induction score among these drugs (rule frozen 2026-12-11); it is computed, never set as a number.
FDA_STRONG_CYP3A_INDEX_INDUCERS = ("rifampin", "carbamazepine", "phenytoin")

# ---- FDA CYP3A clinical inhibitor and inducer classes for the panel (frozen reference 2026-12-11, D046): label reference for the
# standing label-vs-card test, not an input to any score. Hash-pinned; "not_listed" is not a confirmed non-inhibitor or non-inducer.
FDA_CYP3A_CLASSES = {
    "path": REPO / "analysis/gui_fda_cyp3a_classes_20261211/fda_cyp3a_classes.csv",
    "sha256": "fe3b7fb8bdf6b131091c1c6384abcbd861cc5514fa50c57327a710d8670242b8",
    "source": REPO / "analysis/gui_fda_cyp3a_classes_20261211/fda-cyp3a-inhibitor-inducer-classes.md",
    "source_sha256": "cd8dcea7a635077fc18bfe55a9dbc8a0dd188bb142b7e2d67e451fb4e666d73f",
}
