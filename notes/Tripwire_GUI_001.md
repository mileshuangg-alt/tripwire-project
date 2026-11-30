# Tripwire-GUI-001 Session Log

**Date:** 2026-11-26 to 2026-11-28  
**Status:** In progress. Panel identity table reviewed (stereo and form review recorded in Section 7, with unresolved items); local inference smoke tests, a local backend and a results-panel design are recorded (Sections 8 to 12); the per-drug report (exposure scenario and PXR reporter rule, D031) is implemented and recorded in Section 13.

Thread: GUI demo series (15-drug panel). Naming pattern `notes/Tripwire_GUI_NNN.md` approved for this thread by the project owner. No earlier GUI session logs exist.

## 1. Session purpose

Establish the identity and model-input table for the 15-drug GUI demo panel, document how input structures reach the CYP and PXR models, and (2026-11-27) stand up local inference and a local backend that return the report contract for a selected drug pair. No training was run. Inference was run only from 2026-11-27 (Sections 9 to 11); the identity work of 2026-11-26 involved no inference.

## 2. Source of record

PubChem PUG REST is the approved source of record for the panel identity table.

## 3. Identity retrieval

Script: `analysis/gui_panel_identity_20261126/fetch_pubchem_panel.py`

| Run | Output directory | Result | Status |
|---|---|---|---|
| First | `analysis/gui_panel_identity_20261126/output` | 0 of 15 auto-selected | Superseded. The script read incorrect PubChem field names. |
| Corrected rerun | `analysis/gui_panel_identity_20261126/output_v2` | 14 of 15 auto-selected; rifampin flagged for review; no fetch errors; no duplicate connectivity prefixes | Current |

### Review decision

Rifampin is accepted as PubChem CID 135398735 (title "Rifampicin"; synonym match to rifampin). This is an explicit decision by the project owner, recorded with `review_decision` and `decision_date` 2026-11-26 in `analysis/gui_panel_identity_20261126/panel_identity_reviewed.csv`. It is not a numbered entry in `notes/Decisions.md` and is carried here only as a panel-record review decision. It covers the rifampin identity selection only and does not settle the rifampin stereo conflict (Section 7).

## 4. Input path trace

Established by code reading.

- CYP screen and CYP potency pass SMILES as given to chemprop `MoleculeDatapoint.from_smi` with the graph featurizer (`cyp/scripts/screen_predict.py`, `cyp/scripts/t121_potency_predict.py`).
- PXR screen and potency use `Chem.MolFromSmiles`, then `v1_rdkit_2d_normalized` descriptors (`pxr/scripts/pxr002_dataset.py`).
- Neither path applies neutralization, salt stripping, tautomer change or stereo change.

### CYP/PXR string differences

Seven records differ in SMILES string between the CYP and PXR inputs in `analysis/cyp_010_screen_input_set_20261125/screen_input_mapping.csv`. All seven are serialization-only: canonical SMILES and InChIKey are identical, and fragment count, charge, stereo count and formula match.

## 5. Panel input columns and featurization check

`analysis/gui_panel_identity_20261126/panel_identity_inputs.csv` holds `cyp_input_smiles` and `pxr_input_smiles`, both set to the PubChem isomeric SMILES as given.

Parse and featurization check (`analysis/gui_panel_identity_20261126/input_featurization_check.json`): all 15 records parse; the CYP graph featurizes for all; PXR descriptors have length 200. This check involved no model inference.

## 6. Itraconazole input representation

**Decision (2026-11-26, explicit; GUI demo only).** The itraconazole mixture is represented in the GUI identity table as an equal-weight average over the four cis-dioxolane stereoisomers, weight 0.25 each. This is a panel-record decision, not a numbered entry in `notes/Decisions.md`.

**Basis.**
- The DailyMed itraconazole label (setid 6df5ff94-47ba-4881-abb4-b321e35a6955) describes a 1:1:1:1 racemic mixture of four diastereomers.
- The selected PubChem record encodes partial stereo (one unassigned centre) and matches neither the mixture nor any single stereoisomer.
- A stereo-unspecified representation was rejected because it is not equivalent to the mixture.

**Artifact.** `analysis/gui_panel_identity_20261126/itraconazole_cis_isomers.csv` (four SMILES, CIP labels at the dioxolane carbons, InChIKeys, weights).

**Verification recorded.**
- The four stereoisomers have four distinct InChIKeys.
- CYP graph features differ across the four.
- PXR `v1_rdkit_2d_normalized` descriptors are identical across the four (the descriptors are stereo-blind).

**Limits.**
- No documented repository convention exists for mixtures or stereoisomer averaging. `notes/Decisions.md` line 871 and the PXR pilot basis at line 5738 document stereo retention and no stereo manipulation for identity checks only.
- The averaging is not implemented in any backend. `panel_identity_inputs.csv` (Section 5) still carries the PubChem isomeric SMILES for itraconazole.
- The label wording "four diastereomers" implies eight stereoisomers, so restricting to the cis isomers is a choice that depends on the cis-ring interpretation.

**Scope.** GUI identity representation only. No change to any scientific decision, model, split or threshold, and no authorization to implement the averaging.

## 7. Stereo and chemical-form review (2026-11-26 to 2026-11-27)

Reviewed table: `analysis/gui_panel_identity_20261126/panel_identity_stereo_review.csv` (15 rows). Sources are PubChem records plus public labels, monographs, NCATS and ChEMBL-class records, as cited per row in the file.

| Status | Drugs |
|---|---|
| Verified against a source | fluvoxamine (E oxime); fluoxetine and verapamil (racemate, represented as unspecified stereo); mirabegron (R); levetiracetam and pregabalin (S); fluconazole (achiral) |
| Partly verified | paroxetine (both centres defined; locant mapping to 3S,4R not verified); erythromycin; ritonavir (label not retrieved; consistent with NCATS/RCSB) |
| Source not retrieved / unknown | clarithromycin; carbamazepine and phenytoin (both achiral by structure) |
| Unresolved | rifampin: PubChem CID 135398735 accepted (Section 3), but the E/Z count differs between sources (selected record has 4 stereo double bonds; NCATS lists one E/Z centre) |
| Decided (Section 6) | itraconazole: four cis isomers, weight 0.25 each (`itraconazole_cis_isomers.csv`) |

**Conventions in training data** (read-only counts): CYP training file 4,905 rows, 551 with stereo marks, 0 with fragments; PXR training file 4,139 rows, 457 with stereo marks, 0 with fragments. The panel therefore uses parent structures and keeps source stereo as given; salt forms are source notes only and are not part of the model inputs.

## 8. Local models and run layout (2026-11-27)

Checkpoints were copied by the project owner from CoreHPC to `/Users/mileshuang/tripwire_models`: 150 CYP cells (3.5 GB), 10 PXR final checkpoints (191 MB), the CYP r1 epoch_016 screen checkpoint, three PXR stage-1 seed checkpoints and the screen inputs.

Local hash checks: 10/10 PXR and 150/150 CYP checkpoints match the recorded manifests; the four screen checkpoints match the pins; 150/150 reference prediction CSVs match their checksum file; 150/150 split manifests match; the potency script hash matches the manifest.

Run root: `/Users/mileshuang/tripwire_models/run_root` (symlinks). `proposal.json` was copied from the d029 package; it is identical to the d024 and d030 copies (hash prefix 71f4cad9), and the script's reference gates confirm it.

## 9. Local inference smoke tests (2026-11-27)

Two molecules (fluoxetine, levetiracetam); no training; outputs are deployment predictions, not held-out.

- CYP potency, 150-member run: `analysis/gui_inference_smoke_20261127/out_full_150`. All 150 gates within 1e-5 (largest 1.4e-6); 239 s member time. Batch size 64 was used. The batch size of the recorded potency run is not recorded (open); the screen runs used 64.
- PXR potency: `analysis/gui_inference_smoke_20261127/pxr_potency_smoke`. 10 gates; largest difference 1.3e-8 against a 1e-3 tolerance. The mapping columns `OCNT_ID`, `cyp_molecule_name` and `pxr_role` were filled with labelled placeholders because the build script requires them; only row id and SMILES are used.
- Screen predictions: `analysis/gui_inference_smoke_20261127/screen_smoke` (7.2 s).

## 10. Change to `cyp/scripts/screen_predict.py` (approved by the project owner, 2026-11-27)

- Added an optional `--path-root` that remaps the pinned `/scratch/user/mhuang8` prefix to a local mirror root. Default behaviour is unchanged; pin files and hashes are not altered; the remap is recorded in the run manifest.
- Script hash changed from 40c27c15 to 7c0adfa4. Backup: `cyp/scripts/screen_predict.py.pre_path_root_20261127.bak`. The 38 existing tests for the script pass.
- Local mirror: `/Users/mileshuang/tripwire_models/corehpc_mirror`, built from hash-matched local files (7 pinned CYP files from local archives, 16 PXR stage files from the repo).
- Five support files used by the staged scripts are not covered by the pin files (`st_rae.py`, `references/`, `cyp002_manifest.py`, `multitask_losses.py`, `multitask_targets.py`); each is identical in the repo and in the d024, d029 and d030 packages.
- Reproduction check: the local run of the full 208-molecule screen input (hash prefix ec850989, the same as the recorded run) reproduced the recorded CoreHPC screen predictions. 208/208 rows have identical status; largest absolute difference 1.4e-6; all four checkpoint hashes are equal. This is a reproduction check only, not validation of the combined report or flag.

## 11. Backend (2026-11-27)

New directory `gui_backend/` (`config.py`, `panel.py`, `worker.py`, `manager.py`, `report.py`, `server.py`, `tests/test_backend.py`). No frozen script was edited.

**Design.** Three worker processes: CYP potency (150 members, equal-weight mean), PXR potency (five-seed multitask mean with aux-off secondary), and screen heads. They are separate because the CYP potency and screen paths load different versions of same-named modules. Each worker reuses the existing model-building and prediction functions and re-runs the recorded reference gates at load. Failure of any gate or hash fails closed; there is no mock or cached fallback.

**Server.** Local, 127.0.0.1:8765. `GET /api/health`, `GET /api/panel`, `POST /api/predict`. One request at a time (409 when busy); 503 when not ready; 400 for unknown or identical drugs.

**Report contract per drug.** Four CYP pIC50 (inhibition); PXR pEC50 (activation) with the aux-off secondary; screen predictions kept separate (four CYP log2fc; PXR 8.25 uM, three seeds and mean); a discordance field that always reads "Discordance flag: not configured"; unavailable values carry a reason; no pair-level score.

**Tests.** 14 pass (fake outputs; no models loaded).

**Live verification.** Model load 263 s with all gates passed. For the smoke pair, 22 values equal the earlier script outputs (largest difference 0). Three repeat requests were identical (difference 0.0). Warm latency 0.74 to 0.79 s; first request 1.3 s; slowest request in a 15-drug sweep 2.1 s. All 15 drugs returned with no unavailable values. Simultaneous requests gave one 200 and one 409.

A label fix for the itraconazole identity block (stereo status now reads as the four-isomer mixture) is in the file and takes effect at the next server restart. The four-isomer averaging itself remains unimplemented (Section 6).

## 12. Results-panel design (stated by the project owner; GUI scope only)

These are stated design decisions for the GUI, not numbered entries in `notes/Decisions.md`.

- After prediction finishes, clicking the liver opens the report.
- The report is framed as model predictions for the two selected drugs, not as liver-specific findings.
- Each drug's discordance flag is shown prominently alongside its five potency predictions, not inside the expandable screen section. Its text is "Discordance flag: not configured" until trigger thresholds are approved.
- No "not triggered", "safe" or "no interaction" states are shown.
- Any MOCK values stay labelled as MOCK.

Artwork: the anatomy artwork in `gui_preview/preview_v2.html` uses an image supplied by the project owner. The working app's artwork (`gui/index.html`) is unchanged. The GUI is not wired to the backend.

## 13. Per-drug report: exposure scenario and PXR reporter rule (2026-11-28; D031)

Implemented in the GUI (`gui_backend/`, `gui/index.html`); not a model change. The rule and its scope are recorded in D031 (approved for the GUI per-drug report only); this section records what was built and checked.

**Report.** One compact result per panel drug with two separately named arms: CYP3A4 inhibition (predicted IC50 in uM = 10^(6 - pIC50), plus an exploratory unbound-Cmax/IC50 scenario against the 0.02 reference ratio, one labelled row per sourced regimen) and PXR reporter activation (predicted EC50 in uM = 10^(6 - pEC50), and the fixed rule of three-seed mean log2fc at 8.25 uM strictly above 1). No cancellation between arms, no combined or clinical category, no reassuring negative label, no inferred confidence intervals. The earlier zero-sign discordance badge and its config block were removed from the report path and UI, which supersedes the "not configured" discordance text of Sections 11 and 12 for the report.

**Data.** Values come from the saved panel run `analysis/gui_panel_predictions_20261128/run/panel_predictions.csv` (SHA-256 `80f56ee1...b62a`; produced 2026-11-28 by the existing live backend; 15 drugs, 0 failures), not a fresh run, and the GUI says so. Exposure inputs `scenario_inputs.csv` (`f8a846ec...`; 11 rows, 5 drugs) and `panel_status.csv` (`713a0b8c...`; 15 rows) were copied unmodified into `gui_backend/data/panel_report_20261128/`, are hash-pinned in `gui_backend/config.py` and are validated at load. The owner supplied the exposure values; their source documents were not re-read in this pass.

**Result.** 3 of 15 drugs meet the PXR rule: verapamil 1.297, rifampin 1.571, ritonavir 1.479 (same as the saved run). Exposure scenarios exist for 5 of 15 drugs (fluconazole 3 rows, fluvoxamine 3, itraconazole 3, paroxetine 1, ritonavir 1); ten show "Exposure scenario unavailable." (reasons in `panel_status.csv`). The exposure panel is not complete.

**Evidence limits (shown in the GUI's Basis and assumptions).** The rule on the 197 saved screening compounds gives TP 14, FP 4, FN 46, TN 133 (60 measured hits). These are not demo-panel validation statistics; the combined profile is not validated. The exclusion check used shared stage-1 monitor/training assignments; each seed's own CoreHPC run directory was not checked.

**Verification.** `gui_backend/tests`: 43 passed, including new `gui_backend/tests/test_panel_report.py`. Live render inspected for rifampin/fluconazole and ritonavir/carbamazepine; screenshots in `analysis/gui_panel_report_screens_20261128/`. The backend was restarted on port 8765 to serve the new endpoint (old process stopped; models reloaded and gates passed again). No inference, training, checkpoint, threshold or artwork change.

## 14. Open items

An explicit decision entry is required for any outcome that changes inputs or scope.

- Exposure scenarios for the remaining ten drugs (Section 13).
- Batch size of the recorded potency run is unrecorded.
- Rifampin E/Z count conflict between sources (Section 7).
- Paroxetine locant mapping to 3S,4R not verified.
- Labels not retrieved for clarithromycin, carbamazepine, phenytoin, erythromycin and ritonavir.
- Discordance flag: removed from the report path (Section 13); an explicit decision entry is required before any flag is configured.
- The screen-script hash prefix 7c0adfa4 needs to be recorded as the reviewed version.
- Implementation of the itraconazole four-isomer average in the GUI inputs and backends: not done and not authorized by the decision in Section 6.

## 15. Claim boundary

The identity table establishes which PubChem record and SMILES are used per drug. The itraconazole representation (Section 6) is a GUI demo convention and carries no scientific claim. Smoke tests used two molecules. Potency outputs are deployment predictions of models whose members mostly trained on the development molecules, so they are not held-out performance. The 197-molecule descriptive screen evaluation is unchanged and does not validate the combined report or the discordance flag. The 208-molecule reproduction check (Section 10) shows only that local inference reproduces the recorded CoreHPC screen predictions.

## 16. Stopping point and next step

Stopping point (2026-11-28): identity table reviewed with unresolved items in Section 14; local models hash-verified; backend verified live; the per-drug report (exposure scenario and PXR reporter rule, D031) implemented and served from the saved panel run, with the backend restarted to serve it.

Next step: resolve or accept the open items in Section 14.
