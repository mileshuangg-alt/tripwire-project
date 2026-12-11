# Tripwire-PXR-005 Session Log

**Date:** 2026-12-10
**Status:** OPEN.

**Workstream:** Tripwire — PXR induction arm; continuation after Tripwire-PXR-004 (closed 2026-11-19; `notes/Tripwire_PXR_004.md`). Branch: the PXR-005 work is committed as `a1e2d2b782f68ab443ac3c7971bf53d2efb4aafc` on the existing qHTS side branch, previously named `cyp-012-qhts-pretrain` and now renamed `tripwire-extension` (a general name for extension work beyond the course project). Earlier records that mention the old branch name are left as written and refer to this branch. The remote branch `github/cyp-012-qhts-pretrain` still carries the old name; nothing was pushed. (A separate worktree and branch created in error earlier in the session was removed; nothing from it remains.)

## 1. Session purpose and starting state

A separate PXR induction arm that predicts transcriptional activation from structure and fits pEC50 and Emax per structure. Scope is the PXR arm only; the CYP arm and any composite flag logic are not touched. Starting state is the PXR-004 close (D020; `notes/Tripwire_PXR_004.md`): released CheMeleon encoder, descriptor-free direct arm, D014 split, consumed holdout.

## 2. Scope decision (D037, 2026-12-10)

D037 (`notes/Decisions.md`; status: approved as a plan, code creation and local tests only) records the data, targets, model base, selection and final stages, benchmark rule and exclusions. Summary of what it fixes:
- **Data.** OpenADMET PXR challenge TRAIN, 4,139 rows with unique Molecule Names (`pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TRAIN.csv`). All rows are kept, including OADMET-0003727. A quoted 4,138 is probably TRAIN minus that row (inference, not established). The 513 TEST_BLINDED structures receive predictions only; their unblinded labels are not read by training or evaluation code.
- **Targets and model.** pEC50 (primary) and Emax (Emax_estimate, log2FC versus baseline) as two heads on the PXR-004 direct CheMeleon arm.
- **Stages.** Selection on D014 train (2,897) and validation (621) only; one final refit on all labeled TRAIN rows (for this arm only). The validation numbers are the only internal estimate; the refit has no held-out score.
- **Benchmark.** Interactive per-unit timing extrapolated against requested wall time before any production Slurm submit; never through Slurm. Interactive GPU allocation failed to produce timing; a later local CPU run produced a proxy timing (section 8); Amendment 1 (2026-12-10) substitutes one Slurm batch timing job for this timing only (section 8). Amendment 2 (2026-12-10) approves the production design and single-job layout (sections 4 and 8). Validation-stage results of production job 3562168 are in section 9.

## 3. Literature check (working rule 8, 2026-12-10)

Web search, descriptive findings. CheMeleon (arXiv 2506.15792) is a Mordred-descriptor-pretrained D-MPNN foundation model reported to outperform Random Forest and other foundation models on Polaris and MoleculeACE tasks when fine-tuned end to end; it does not reliably resolve activity cliffs. Multitask benefit is conditional (largest for sparse or small related endpoints, small with ample data per task). No source isolating joint potency-plus-efficacy learning with a D-MPNN was found, so no single-task comparison was found in the literature. Public PXR challenge write-ups use fingerprints with XGBoost or multitask Chemprop with external data; leaderboard figures are self-reported. A single-task control versus the two-head model is not part of D037 and would need a separate decision.

## 4. Code written (new files only; no CYP files touched; committed in `a1e2d2b`)

- `pxr/scripts/pxr005_config.json`: frozen constants (PXR-004 direct-arm settings, seeds 20261210-20261212, selection monitor macro-normalized MAE).
- `pxr/scripts/pxr005_data.py`, `pxr005_train.py` (modes select / final / predict), `pxr005_eval.py`, `pxr005_benchmark.py`, `pxr005_cyp_overlap.py`.
- Tests: `pxr/tests/test_pxr005.py`.

Implementer design choices, approved 2026-12-10 as D037 Amendment 2 (production design only):
1. Three seeds: 20261210, 20261211, 20261212.
2. Select-stage monitor = mean over the two heads of validation MAE divided by that head's training SD.
3. Final refit epochs = rounded median of (best_epoch + 1) over the three select seeds, run on the 100-epoch LR schedule and stopped at that epoch.
4. The 513-structure predictions are the mean over the three final models; molar EC50 (nM) = 10**(9 - pEC50), derived from the mean pEC50.

Production wrapper `pxr/scripts/pxr005_production.slurm` (sha256 `0d023e66c847a1a9cce5904230f17ba3db5b6321e0a7bbd84ac1edead2aa50e4`): one job runs select x3, evaluation, final x3, predict; 2:00:00 request; requires `AUTHORIZE_PXR005_PRODUCTION=yes`; verifies staged files against the hash list first.

## 5. Local tests and defect fix

`sh scripts/run_tests.sh pxr/tests/test_pxr005.py`: 16 passed in 9.55 s (local, locked uv env, 2026-12-10). Covers the firewall guard, row retention, split partitions, metric units and unscaling, final-epoch stopping and checkpoint reload, EC50 conversion, evaluation checks, extrapolation arithmetic and the loader regression below.

**Defect found and fixed (2026-12-10).** A local one-epoch CPU smoke run of the select, final, predict and eval entry points showed that Chemprop 2.3.1 `build_dataloader` drops a final batch of size 1 by default (513 % 64 = 1): predict returned 512 rows for 513 structures and raised a length mismatch; nothing was written. Fix in `pxr/scripts/pxr005_train.py`: evaluation loaders (`_make_loader` with shuffle False, and `predict_frame`) pass `drop_last=False`; training loaders are unchanged. Regression test `test_evaluation_loaders_keep_a_final_batch_of_one` added. Smoke rerun after the fix (local CPU, MAX_EPOCHS patched to 1; scratch, not a result and not evidence of model quality): select best_epoch 0, macro_nmae 0.6512; final 1 epoch on 4,139 rows; predict 513 rows; eval n_val 621, pEC50 MAE of the constant training-mean floor 0.9218 (matches the D020 figure for PXR-004).

## 6. Data audit

Source: `pxr/artifacts/pxr005_data/data_report.md`, `data_audit.json`.
- TRAIN sha256 `fdc2252bb5763ab5742e78cb1ba692bebe131a972cf83aa1bd45e43d8c5bc223`; 4,139 rows, 4,139 kept, 0 excluded (all pEC50 and Emax finite, SMILES parseable). OADMET-0003727 present and kept (pEC50 2.54, Emax_log2FC 1.78).
- Selection stage (D014): train 2,897, validation 621. The consumed holdout partition (621) is not used for selection. Final refit: 4,139 rows. 513 TEST_BLINDED: prediction only, labels not read.
- Targets: pEC50 mean 4.3211, SD 1.1215 (range 1.61 to 7.5486); Emax_log2FC mean 2.6001, SD 0.6387 (range 1.59 to 5.74).

## 7. CYP overlap (measured)

PXR TRAIN (4,139) against `cyp/data/cyp-challenge-TRAIN_inhibition.csv` (4,905 rows), by full InChIKey: 1,370 unique shared structures (1,371 PXR rows; one PXR InChIKey duplicate). By connectivity block: 1,370 (1,373 PXR rows). Consistent with the quoted ~1,370. No action taken, per scope. Output: `pxr/artifacts/pxr005_data/cyp_overlap.txt`; script `pxr/scripts/pxr005_cyp_overlap.py`.

## 8. Benchmark route (2026-12-10)

- **Interactive allocation failed.** The CoreHPC gpu-partition interactive allocation failed again: srun jobs 3560521 and 3560524 queued, with socket errors ("Insane message length"; "Srun communication socket apparently being written to by something other than Slurm"). Source: output pasted from the CoreHPC login host. Resolved as moot on 2026-12-10: the owner's squeue for the account returned empty, so neither job is pending or running.
- **Local CPU benchmark (measured 2026-12-10).** An earlier attempt did not finish and left no output. A later run on a 6-core Apple-silicon Mac (CPU accelerator, chemprop 2.3.1, torch 2.14.1, python 3.12.14) completed: `python -I pxr/scripts/pxr005_benchmark.py --accelerator cpu --epochs 3 --requested-wall-hours 2 --safety-factor 3`; output `pxr/artifacts/pxr005_bench/pxr005_timing_cpu_20261210.json` (sha256 `622f8a72e4a8fc9c3958c0382a520c37bd39e5bb461472814884f88f5e1a7a2e`).

  | Stage | Rows | Epoch seconds | Median |
  |---|---|---|---|
  | Select (train + validation) | 2,897 + 621 | 28.8 / 26.6 / 23.9 | 26.6 |
  | Final (no validation) | 4,139 | 31.9 / 31.8 / 31.1 | 31.8 |

  Extrapolation (100 epochs per stage, 120 s overhead, 3 seeds): one seed job 1.656 h (median epochs) to 1.719 h (max epochs); three-seed total 4.97 to 5.16 h. With safety factor 3, the 2 h placeholder does not fit on this CPU. This is not production hardware (L40S) and is a conservative proxy only; 100 epochs is a worst case because early stopping (patience 20) will usually end the select stage earlier. For context only, not a PXR-005 measurement: the PXR-004 L40S timing (job 3132558) gave 0.096 h p90 for a direct-arm 100-epoch run on 2,897 molecules, single head.
- **Chosen route (D037 Amendment 1).** One Slurm batch timing job, for this timing only: `pxr/scripts/pxr005_benchmark.slurm` (sha256 `101f25183d246220f02920c31d7f9e313d03615127c655e9c9a53cc76dea0e7a`), 1:00:00 request following the PXR-004 timing wrapper, L40S, verifying staged files against the reviewed hash list first. It times 3 real epochs of the select stage and 3 of the final stage, then extrapolates one seed job and the three-seed total against a wall time set at submission. A recorded deviation from D037's interactive-only rule (as PXR-004's timing job was from its rule); not a precedent for production jobs.
- **Timing package** (used for job 3560615): `pxr005_stage_20261210.tar.gz` sha256 `54908861d0c1693dc72e09e1376b56639c678d8e724988e0a1062088cf3839fc`; hash list `pxr005_stage_hashes_20261210.txt` sha256 `826f11c16ee87f7daf822bc8790c8d8d6f911ba69c16bf0aa792bdb0f963c109` (13 files). Superseded for production by the v2 package below.
- **Slurm L40S timing job 3560615 (measured).** Result as pasted by the project owner from `pxr005_timing_20261210.json`: select 3.39 s/epoch median over 3 epochs; final 4.13 s/epoch. Worst case at 100 epochs each: 0.242 h per seed, 0.727 h for three seeds, 1.454 h with safety factor 2; 120 s overhead assumed per job. Resolved: the job produced its timing JSON and is no longer queued, so it ran to completion.
- **Production package v2** (local; verified clean in a local scratch extract): `pxr005_stage_20261210_v2.tar.gz` sha256 `a14782ac869fba0a1302e30c28bb659ceb0245419047c568953f5027034727e5`; hash list `pxr005_stage_hashes_20261210_v2.txt` sha256 `4ff8d0805bcba8e10dca311655ac5422062f035994fe604fdfd57dae16d7e9bb`. Same 13 files; the only differing file is `pxr/scripts/pxr005_train.py` (sha256 `806b5492...` to `9293c8374b9245aa8d55edbc67f6830c48ce452adfcd571a67284a6f19bba05f`), the `drop_last` change in section 5. The timing used the old package; the change does not affect timing.
- **Production wall time.** 2:00:00 for the single production job (D037 Amendment 2); basis is the measured 1.454 h (safety factor 2) above.
- **Layout change for any future run (D037 Amendment 3, 2026-12-10).** The single-job wrapper had no review gate between validation and prediction, so `pxr/scripts/pxr005_production.slurm` (sha256 `c034aea66024ad36358e7f2331a9ff5e88b695324736278263869039ce6a15c1`; replaces `0d023e66...aa50e4`) is now split into `PXR005_PHASE=train` (select x3, evaluation, final x3, SHA256SUMS; requires `AUTHORIZE_PXR005_PRODUCTION=yes`; reads no TEST_BLINDED structure) and `PXR005_PHASE=predict` (requires `AUTHORIZE_PXR005_PREDICT=yes`; verifies train-phase outputs against SHA256SUMS; writes predictions and `predict_SHA256SUMS`; to be submitted only after validation review, short wall time). Local guard check only: five cases exit 2 with no files created; syntax check passed. Neither phase has been run. Package v2 is unchanged (the wrapper is not in it). Job 3562168 ran under the earlier single-job wrapper and is not changed by this amendment.

## 9. Production job 3562168: validation stage (2026-12-10; descriptive, internal)

Source: `evaluation.md` pasted from CoreHPC `/scratch/user/mhuang8/pxr005_run_20261210/eval/evaluation.md`, produced by production job 3562168 with staged package v2. Not a file in this checkout. Select-stage models trained on the 2,897 D014 train molecules and scored on the 621 D014 validation molecules, seeds 20261210-12. This is not the final refit, which has no held-out score. No threshold or statistical test applies.

| Target | Model | MAE | RMSE | Spearman |
|---|---|---|---|---|
| pEC50 | seed 20261210 | 0.5245 | 0.7272 | 0.7269 |
| pEC50 | seed 20261211 | 0.5339 | 0.7348 | 0.7320 |
| pEC50 | seed 20261212 | 0.5305 | 0.7254 | 0.7364 |
| pEC50 | seed-mean ensemble | 0.5173 | 0.7153 | 0.7422 |
| pEC50 | constant training-mean floor | 0.9218 | 1.1357 | undefined |
| Emax_log2FC | seed 20261210 | 0.4239 | 0.5718 | 0.4956 |
| Emax_log2FC | seed 20261211 | 0.4351 | 0.5818 | 0.4599 |
| Emax_log2FC | seed 20261212 | 0.4317 | 0.5777 | 0.4646 |
| Emax_log2FC | seed-mean ensemble | 0.4220 | 0.5663 | 0.4898 |
| Emax_log2FC | constant training-mean floor | 0.5246 | 0.6550 | undefined |

- Derived descriptively: ensemble MAE is 43.9% below the floor for pEC50 and 19.6% below it for Emax. For context only, not a matched comparison (different seeds, single head): PXR-004 direct arm validation MAE mean 0.5258.
- Select best epochs (zero-based, from `select_seed*/metrics.json` as pasted, seeds 20261210, 20261211, 20261212): 2, 20, 58. The refit epoch rule gives round(median(3, 21, 59)) = 21; the pasted final manifest of `final_seed20261210` shows 21 epochs, consistent.
- Open observation, not investigated: best epoch varies widely across seeds (2 to 58), so the validation curve is flat or noisy; the refit length of 21 is the rule's output, not a tuned value.
- Holdout and TEST_BLINDED labels not used.

### Job completion, final refits and predictions

Source: sacct/log paste from CoreHPC; run folder copied to the local checkout at `pxr/artifacts/pxr005_run_20261210/` (untracked), verified against its SHA256SUMS with all entries OK, plus local inspection of the files.

- Job 3562168 ran the old single-job wrapper to completion (COMPLETED, exit 0, 13 min 56 s). Steps select x3, eval, final x3 and predict all ran.
- Select runs: best epochs 2, 20, 58 (epochs run 23, 41, 79); best macro_nmae 0.5721, 0.5852, 0.5810.
- Final refits: three seeds, each n_train 4,139, 21 epochs (rounded median of best_epoch+1 = 3, 21, 59). Manifests record test_or_holdout_labels_used False.
- Predictions: `pxr/artifacts/pxr005_run_20261210/predictions_test513.csv`, sha256 `76612f4f58ff1f149e569addf863967d8fbb5112ae06c583a306950c1d3e831e`. 513 rows; identifiers equal TEST_BLINDED in the same order; all values finite; EC50 (nM) equals 10**(9 - pEC50) to within rounding. pEC50 range 2.814-6.400 (mean 5.115); Emax_log2FC range 1.797-3.925 (mean 2.506); across-model SD means 0.085 and 0.067. The predictions are not scored; scoring against firewalled labels requires a separate decision.
- Training-data report: `pxr/artifacts/pxr005_data/pxr005_training_report.md` (4,139 rows used, 0 excluded, OADMET-0003727 kept, validation table, hashes, limits).

## 10. Claim boundary

Model-quality evidence is limited to the validation-stage figures in section 9 (descriptive, internal, select-stage models only). Timing (job 3560615, D037 Amendment 1) and a local one-epoch smoke run (scratch) are not model-quality results. No holdout use; TEST_BLINDED labels unread. D037 Amendment 2 authorizes only the single production job. Final refits and the 513-structure predictions exist (section 9) but are unscored; no model-quality claim is made for them.

## 11. Stopping point and next step

Code, local tests (16 passed), data audit, CYP overlap, L40S timing and the v2 package are done locally. Commit `a1e2d2b` (32 files, branch `tripwire-extension`) holds the code, tests, D037 with Amendments 1-3 (only the D037 block of `notes/Decisions.md`; another session's uncommitted D038 entry was deliberately left out), this session log as it stood at commit time, the training-data report, the CPU timing JSON, and the run folder without checkpoints (`*.ckpt` are gitignored; the folder's SHA256SUMS lists them). Not committed: the staging package tarballs and hash lists (gitignored) and the checkpoints. The L40S timing JSON of job 3560615 exists only on CoreHPC (contents were pasted), not in the repository. The GUI loads checkpoints from the model folder (`$TRIPWIRE_MODELS`, default `~/tripwire_models`) listed in `configs/model_artifacts.json`, not from git; using the PXR-005 final models in the GUI would mean adding a manifest group and GUI wiring, not committing checkpoints. This answers a question and is not a decision; no GUI change is authorized. Production job 3562168 completed (old single-job wrapper) with final refits, predictions and verified SHA256SUMS copied locally (section 9). The wrapper is now split into train and predict phases (section 8, D037 Amendment 3); neither phase of the new wrapper has been run. UNKNOWN: job 3560615 exit status; cancellation of jobs 3560521 and 3560524. Not done: scoring of the predictions (separate decision required).
