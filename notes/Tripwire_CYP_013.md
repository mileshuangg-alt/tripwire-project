# Tripwire-CYP-013 Session Log

**Date:** 2026-12-10 (opened)  
**Branch:** `cyp-012-qhts-pretrain` (HEAD `d9352ef` at opening); implementation goes on this branch. A branch `cyp-013-tdi-head` was created briefly at the same commit with no commits of its own and was not used.  
**Archive:** none.  
**Supporting record:** none yet.  
**Status:** Open. Plan approved 2026-12-10 and recorded as D038 (section 4). No code or config edits yet; no run or submission authorized.

## 1. Purpose and starting state

Work: add a time-dependent inhibition (TDI) prediction head to the CYP arm only, as an additional branch alongside the existing frozen direct-inhibition output. At opening the highest decision was D036 and the highest prior session log is `notes/Tripwire_CYP_012.md`. The plan was approved later in the session and is recorded as D038.

## 2. Initial proposed scope (superseded by the approved D038; kept as the starting proposal)

- CYP arm only. The PXR arm and the composite flag logic are out of scope.
- TDI labels come only from compounds with paired TDI and pIC50 data. One-arm rows that default to TDI-negative are excluded from supervision and metrics.
- Labels are treated as single 30-minute preincubation endpoints on fluorescent Supersomes, not as kinetics.
- The 513 held-out PXR challenge structures are purged from CYP-side material. Pinned splits are kept.
- Per-unit time is benchmarked before any production training submission, with extrapolation against requested wall time.
- Deliverables: training and evaluation code, and a short report of split sizes, positive counts and dropped rows with reasons.

## 3. Local data check (read-only)

- `cyp/data/cyp-challenge-TRAIN_inhibition.csv`: 4,905 rows, no TDI columns.
- `cyp/data/openadmet_unblinded_release_2026-11-06/cyp-challenge-TEST-UNBLINDED_TDI.csv`: 750 rows; CYP3A4_is_TDI True 232, CYP2D6_is_TDI True 44.
- The 513 PXR structures correspond to the rows of `pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TEST_BLINDED.csv` (confirmed).
- Source discrepancy (previously unresolved; resolved 2026-12-10 by retrieving the organizer file read-only). The counts in the proposed scope do not come from the local files above; they come from the organizer training TDI file. Earlier statement that the repo's local TDI file is the only TDI source is superseded: the repo holds only the TEST-UNBLINDED TDI file.
  - Source: Hugging Face dataset `openadmet/cyp-challenge-train-test`, revision `5ab9dd9daee4dd98840ad585455a2b5aa386f5d0` (lastModified 2026-11-05); URL supplied for the retrieval. Files `cyp-challenge-TRAIN_TDI.csv` (1,218,524 bytes, sha256 `b458f599a792412292664386e8f18adc5d4a4129d6bd212ae80a60fb9b96bb60`) and `README.md` (7,283 bytes, sha256 `30eae862610f409fbf4a85ecab4e8581a081f6423a861c3341604895da85ecdc`) were downloaded to the session scratchpad only, `/private/tmp/claude-501/s/248594013983/scratchpad/hf_cyp_20261210/`. They were later preserved at `cyp/data/openadmet_tdi_train_release_2026-12-10/` (the D038 path for the training file).
  - `cyp-challenge-TRAIN_TDI.csv` has 6,145 rows. Paired rows (is_TDI labeled with both TDI-condition and direct-inhibition pIC50 present): CYP3A4 2,334 with 764 positive (32.7%); CYP2D6 1,493 with 324 positive (21.7%). These match the scope counts. One-arm labeled rows: CYP3A4 1,250 with 0 positive (scope said 1,249; off by one, previously unresolved, resolved by the prep report in section 7); CYP2D6 4 with 0 positive.
  - Test TDI file (`cyp-challenge-TEST-UNBLINDED_TDI.csv`): paired CYP3A4 747 with 232 positive; paired CYP2D6 741 with 44 positive. CYP2D6 positive prevalence is 5.9% in test versus 21.7% in train. Train-TDI and test-TDI molecule names are disjoint.
  - All 2,334 and 1,493 paired train rows have Molecule_Name in the pinned pool (`cyp-challenge-TRAIN_inhibition.csv`, 4,905 names; splits at `cyp/artifacts/cyp_baseline/molecule_split_assignments.csv` and D007 manifests).
  - PXR purge effect (exact SMILES match to the 513-row `pxr-challenge_TEST_BLINDED.csv`): 513 train-TDI rows match (512 in the 4,905 pool). Paired CYP3A4: 512 matched (156 positive), leaving 1,822 with 608 positive. Paired CYP2D6: 0 matched, 1,493 with 324 positive. The test TDI file has 0 matches. This audit used exact SMILES only; the later full-InChIKey match (section 7) found no additional removals.
  - Evidence location: read-only audit in this session (assistant, 2026-12-10); scratch files only, not in the repo.

## 4. Decision D038 (approved 2026-12-10)

D038 (Decisions.md, status: approved as a plan) fixes: CYP arm only, as the separate approval the "Submission track and TDI scope" section required (that text unedited); a TDI classification head on the frozen updated-T121 encoder with the direct-inhibition output untouched and hash-checked (shared-encoder joint head rejected); paired labels only, with one-arm rows excluded from supervision and metrics; PXR-held-out purge from TDI head training only (exact SMILES: 512 paired CYP3A4 rows removed, 1,822 left with 608 positive; full-InChIKey match to be run in implementation and reported); pinned splits kept; AUPRC primary and AUROC secondary per isoform, with the 44-positive CYP2D6 test file flagged as noisy; test scoring on the released TDI file approved as a separate post-training step; work on `cyp-012-qhts-pretrain`. Not authorized: any change to D007, D015, D021, D022, D036 or the frozen output, any run beyond the entry, any submission.

## 5. Implementation state (uncommitted)

New files, all uncommitted: `cyp/scripts/tdi_data.py`, `cyp/scripts/tdi_head.py`, `cyp/scripts/tdi_run.py`, `cyp/tests/test_tdi_pipeline.py`, `cyp/artifacts/d038_tdi/tdi_head_config_v1.json` (SHA-256 `118cb0a633619eebbaf2c2e46343bf18daa39275054a51d72251cd52d2c99f7e`), and the preserved data folder `cyp/data/openadmet_tdi_train_release_2026-12-10/` (TRAIN_TDI SHA-256 `b458f599a792412292664386e8f18adc5d4a4129d6bd212ae80a60fb9b96bb60`). The head setting is approved as a part of D038 (2026-12-10): L2-regularised logistic regression on standardized frozen-encoder embeddings, l2 = 1.0, max_iter 100, tol 1e-8, unpenalized intercept, no class weights, untuned. The config file's own `status` text still reads proposed and is left unchanged so its hash stays fixed; the approval is recorded in D038. The approval authorizes no run. A further D038 part (2026-12-10) amends item 7 for D038 only: the per-unit timing benchmark is run locally and interactively on CPU on the machine holding the 150 updated-T121 checkpoints, not through Slurm batch; the extrapolation rule is unchanged (per-member seconds times 150 against requested wall time before any production training submission). D036 and its benchmarking part are untouched and its pending global-rule question is not resolved. Any production CoreHPC or Slurm run needs its own decision; none is authorized. The code is written and byte-compiled. The unit tests of the TDI modules were reported passing on 2026-12-10 after one fixture fix (see section 9). Local CPU timing, prep and development-matrix runs are reported in sections 6 to 8; no GPU run has been done, the test file is not scored and nothing has been submitted.

## 6. Local interactive timing (2026-12-10)

One timing-only unit (cell 0) was run locally on CPU (host Miless-MacBook-Pro-10.local, batch size 256, reference tolerance 1e-5, test scoring off) with `cyp/scripts/tdi_run.py fit --timing-only-cell 0`. Source: `analysis/cyp_013_tdi_timing_20261210/tdi_timing_cell_000.json`, reported 2026-12-10.

- Cell 0 total 4.858 s: build 1.220 s, reference gate 0.460 s, embedding 2.938 s, heads 0.212 s.
- Extrapolation (per-member seconds times 150) is 728.8 s, which is 10.1% of the requested wall time of 7,200 s (fits requested wall: true). The 7,200 s budget was set as a recommendation-based choice by the project owner. The extrapolation is a straight multiple, not a guarantee.
- Reference gate: 560 comparisons, max abs diff 9.19e-7 against tolerance 1e-5, within tolerance.
- Encoder state SHA-256 `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, unchanged before and after (enforced by the script). Embedding dimension 600; 3,038 unique compounds embedded for this member.
- Input hashes matched: config `118cb0a6...`, tdi_train `b458f599...`, pxr_test `e8a8eed3...`, dataset `b8f79add...`, original split `4cea7193...`.

This is a timing measurement only, not a scientific result.

## 7. Prep report (2026-12-10)

Source: `analysis/cyp_013_tdi_prep_20261210/tdi_prep_report.md`, from `cyp/scripts/tdi_run.py prep`.

- Full-InChIKey purge: 0 additional matches beyond exact SMILES (0 InChIKey failures among the 513 PXR structures).
- CYP2D6: 1,493 paired (324 positive); purge 0; dropped rows: no_label 4,648, one_arm_missing_direct_pic50 4 (none positive).
- CYP3A4: 2,334 paired (764 positive); purge 512 exact (156 positive), leaving 1,822 (608 positive); dropped rows: no_label 2,561, one_arm_missing_direct_pic50 1,249, one_arm_missing_tdi_pic50 1 (none positive).
- Resolution (previously unresolved item): the 1,249 in the scope is the missing-direct-pIC50 group; the 1,250th one-arm row is the single missing-TDI-pIC50 row.
- Pinned folds (50), after purge: CYP2D6 training 1,123-1,157 (236-253 positive), validation 112-146 (18-35 positive); CYP3A4 training 1,400-1,444 (458-485 positive), validation 171-220 (50-82 positive).
- Paired labels in no pinned fold (protected, never used): CYP2D6 224, CYP3A4 349.

## 8. Development-matrix fit (2026-12-10)

150 members, CPU, no test scoring. Output: `analysis/cyp_013_tdi_dev_20261210/` (`tdi_fit_manifest.json`, `tdi_member_metrics.csv`, `tdi_val_predictions.csv`).

| Isoform | AUPRC mean (SD) | AUROC mean (SD) | Mean val. prevalence | AUPRC minus prevalence | Members with AUPRC at or below prevalence |
|---|---|---|---|---|---|
| CYP2D6 | 0.3033 (0.0667) | 0.5841 (0.0622) | 0.213 | 0.090 | 4 of 150 |
| CYP3A4 | 0.5123 (0.0645) | 0.6931 (0.0403) | 0.328 | 0.184 | 0 of 150 |

The SD is descriptive across the 150 members; folds overlap, so it is not an independent-sample interval. All 150 heads converged and no metric was undefined. Reference gate max abs diff over all 150 members 1.43e-6 (tolerance 1e-5); `inhibition_output_untouched` true. Total member time 652.7 s, against 728.8 s extrapolated from the one-member timing. The test file was not scored.

## 9. L2 tuning decision (D038 part, 2026-12-10)

A further D038 part amends the untuned l2 = 1.0 head for the L2 strength only. The L2 strength is tuned on the 150-member development matrix (validation folds) before test scoring, with the TDI test file never loaded during tuning; the head stays L2 logistic regression on the frozen updated-T121 embeddings and only l2 varies. Frozen grid l2 in {0.1, 1, 10, 100, 1000, 10000}. Frozen rule: per isoform, the l2 with the highest mean per-member validation AUPRC over the 150 members; an exact tie goes to the larger l2; a winner at a grid edge is reported and the grid is not extended without a new decision. Reference check: l2 = 1.0 must reproduce `analysis/cyp_013_tdi_dev_20261210/tdi_member_metrics.csv` or the run stops. The winner's development AUPRC is selection-biased (best of six); the test-file score is the unbiased figure. After the winners are frozen in a new config (`cyp/artifacts/d038_tdi/tdi_l2_tuning_config_v1.json`, SHA-256 `e5ba25766a0e6e4b981d697705cd23885c4bef79e63ba9d08c12b712635f24cd`, frozen 2026-12-10; it records base head config `118cb0a6...`, the grid and the rule; the v1 head config is not edited), test scoring runs once on the released TDI test file as a 150-member ensemble, per isoform; CYP2D6 numbers are descriptive (44 positives). The v1 l2 = 1.0 setting stays on record as the pre-tuning head. Not authorized: grid extension, changes to head class, features, folds or other settings, repeated test scoring, any CoreHPC or Slurm run.

Implementation state (uncommitted): `cyp/scripts/tdi_run.py` gained a `tune` subcommand (development matrix only; it refuses a test table and stops unless l2 = 1.0 reproduces `analysis/cyp_013_tdi_dev_20261210/tdi_member_metrics.csv` within 1e-9). Head configs support a per-isoform l2. A guard allows test scoring only with a frozen post-tuning config (per-isoform l2 plus a tuning provenance block). New unit tests were added. The unit tests of the TDI modules were reported passing on 2026-12-10 after one fixture fix: a prep-test config lacking `head.l2` was corrected, and `resolve_l2` now raises a clearer `TdiStop` when l2 is missing. The full tune over the development matrix was run on 2026-12-10 and is reported in section 10; no test scoring has been done.

Local interactive timing of the tune step (2026-12-10; measurement only). Source: `analysis/cyp_013_tdi_tune_timing_20261210/tdi_tune_timing_cell_000.json`, from `cyp/scripts/tdi_run.py tune --timing-only-cell 0` (CPU, host Miless-MacBook-Pro-10.local, batch size 256, reference tolerance 1e-5, grid {0.1, 1, 10, 100, 1000, 10000}, test file not loaded).
- Cell 0 total 5.160 s: build 1.605 s, gate 0.430 s, embedding 2.421 s, heads for all six l2 values and both isoforms 0.676 s.
- Extrapolation (per-member seconds times 150) is 774.0 s, 10.7% of the 7,200 s requested wall time; fits: true; a straight multiple, not a guarantee.
- Reference gate: 560 comparisons, max abs diff 9.19e-7 (within 1e-5).
- Encoder state SHA-256 `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, identical to the earlier one-member timing.
- Input hashes matched: config `118cb0a6...`, tuning config `e5ba2576...`, tdi_train `b458f599...`, pxr_test `e8a8eed3...`, dataset `b8f79add...`, original split `4cea7193...`, dev metrics `912c4b61...`.

## 10. L2 tuning result (2026-12-10)

Source: `analysis/cyp_013_tdi_tune_20261210/tdi_tune_summary.json` (SHA-256 `d51639a645435546ea98c421f662fe8da5a0e10cea343d6bc7ac0e93cf10a6ea`) and `tdi_tune_member_metrics.csv` (SHA-256 `d298cd96105c7f007d45f35e71a67e719e38293c858c4cee0a93b64c38fc6fbc`), from `cyp/scripts/tdi_run.py tune` over all 150 members (CPU, local; the test file was not loaded).

- Reference check: l2 = 1.0 reproduced the earlier development metrics for all 300 member-isoform rows, max abs diff 0.0 (tolerance 1e-9). Reference gate max abs diff over members 1.43e-6 (within 1e-5); inhibition output untouched; all heads converged. Total 654.7 s against the 774.0 s extrapolation.
- Mean validation AUPRC (SD across members, descriptive) by l2:

| l2 | 0.1 | 1 | 10 | 100 | 1000 | 10000 |
|---|---|---|---|---|---|---|
| CYP2D6 | 0.2893 (0.0661) | 0.3033 (0.0667) | 0.3269 (0.0665) | 0.3420 (0.0656) | 0.3237 (0.0637) | 0.3023 (0.0611) |
| CYP3A4 | 0.4827 (0.0645) | 0.5123 (0.0645) | 0.5446 (0.0652) | 0.5613 (0.0649) | 0.5532 (0.0685) | 0.5248 (0.0726) |

- By the frozen rule the selected l2 is 100 for both isoforms, neither at a grid edge. Mean AUROC at the selected l2: CYP2D6 0.6313, CYP3A4 0.7444 (at l2 = 1.0: 0.5841 and 0.6931).
- These development AUPRCs are selection-biased (best of six); the test-file score is the unbiased figure.
- Post-tuning head config frozen: `cyp/artifacts/d038_tdi/tdi_head_config_v2.json` (SHA-256 `1c02a2263f980a3afd98a47723d0f64540d33e77b49a4f3140dfd30a0bedebe0`), identical to v1 except `head.l2` = {CYP2D6: 100.0, CYP3A4: 100.0} and a tuning provenance block. v1 (SHA-256 `118cb0a6...`) is unchanged.

## 11. Head race decision (D038 part, 2026-12-10)

A further D038 part adds a three-arm head race on the development matrix only, before any test scoring; the test file stays sealed. It supersedes the earlier plan to score the test file with the frozen v2 head config; v1 and v2 stay unchanged as records. Reason: the tuned logistic head's development validation results (mean AUPRC 0.561 for CYP3A4 and 0.342 for CYP2D6 at l2 = 100) were not judged satisfactory.

- Basis: same 150 members, pinned folds, label rule and PXR purge (training only) for all arms; per-isoform selection by mean per-member validation AUPRC.
- Candidates: the incumbent (l2 = 100 logistic, read from `analysis/cyp_013_tdi_tune_20261210/tdi_tune_member_metrics.csv`, SHA-256 `d298cd96...`, not rerun); arm 1, logistic l2 = 100 with balanced class weights; arm 2, LightGBM on the 600-dimensional frozen-encoder embeddings; arm 3, LightGBM on Morgan/ECFP4 radius 2, 2048 bits (`cyp/scripts/ecfp4.py`).
- One frozen, untuned LightGBM config for arms 2 and 3 with no early stopping (300 trees, learning rate 0.03, 15 leaves, max depth 4, min child samples 20, subsample 0.8 with freq 1, colsample 0.3, reg_lambda 5.0, no class weights, random_state equal to the member's training seed, deterministic); file `cyp/artifacts/d038_tdi/tdi_race_config_v1.json`, SHA-256 `f0a81cdf755de2f8a16701985d638efd8ac9a3720e4f183d559e62b59c8fc1b3`, frozen 2026-12-10.
- Winner rule: per isoform, highest mean validation AUPRC among the four candidates; an exact tie goes to the earlier of incumbent, arm 1, arm 2, arm 3; the isoforms may have different winners.
- All race numbers are selection-biased (best of four per isoform, on top of the earlier best-of-six l2 choice); the test-file score is the only unbiased figure and CYP2D6 test numbers are descriptive (44 positives). The per-isoform winner then gets the once-only test scoring with a new frozen post-race config. Timing is benchmarked locally and interactively before the full race.
- Not authorized: changes to LightGBM settings or arms after freezing, early stopping, test scoring before the post-race config is frozen, repeated test scoring, any CoreHPC or Slurm run.

Implementation state (uncommitted): `tdi_head.py` gained weighted-sample support (balanced class weights; the unweighted fit is unchanged). New `tdi_arms.py` holds the head specs (logistic, LightGBM on embeddings, LightGBM on ECFP4; no early stopping; seed equal to the member seed). `tdi_run.py` gained per-isoform `head_specs` and a `race` subcommand (development matrix only; refuses a test table; reads the incumbent from the earlier tuning metrics file by hash, not rerun; writes per-member metrics, a summary, paired differences versus the incumbent and the per-isoform winner). The test-scoring guard is stricter: test scoring accepts only a frozen post-race config with per-isoform `head_specs` and a race provenance block, so the v1 and v2 configs cannot score the test file. New unit tests were added. The race code's unit tests pass (37 of 37, reported 2026-12-10).

Environment finding (2026-12-10). On this Mac (Miless-MacBook-Pro-10.local), a LightGBM fit with n_jobs=4 after torch is imported hangs, while a single-thread fit after torch completes (standalone probe, no model). The first race timing attempt with 4 threads stalled after model load and was stopped by hand. The race is therefore run with `--lgbm-threads 1`. The thread count is a recorded run setting, not part of the frozen race config (hash `f0a81cdf...` unchanged), and the full race must use the same value.

Race timing (2026-12-10; measurement only). Source: `analysis/cyp_013_tdi_race_timing_20261210/tdi_race_timing_cell_000.json`; cell 0, local CPU, batch size 256, reference tolerance 1e-5, lgbm threads 1, lightgbm 4.7.0, test file not loaded.
- Per member 6.677 s: build 1.168, gate 0.387, embed 2.355, heads 2.743 (heads include a cold fingerprint cache).
- Extrapolated 150 members: 1001.5 s, 13.9% of the 7,200 s requested wall time; a straight multiple, not a guarantee.
- Reference gate max abs diff 9.19e-7; encoder state SHA-256 `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, identical to the earlier timing runs.

Race result (2026-12-10). Source: `analysis/cyp_013_tdi_race_20261210/tdi_race_summary.json` (SHA-256 `03b576eebc0f82011797bef2ef1f8fbe067df4d3987caecd01cb0ec070d55ead`) and `tdi_race_member_metrics.csv` (SHA-256 `9d4dc6889a9a52ff82604b0ccd4a0a2cdf845ee1f11edd9f4ef2e9292b9d8d13`); full race over all 150 members on the development matrix, local CPU, lgbm threads 1, total member time 841.3 s, test file not loaded, race config hash `f0a81cdf...`. All numbers are selection-biased.

| Isoform | Candidate | Mean val. AUPRC (SD) | Mean AUROC | AUPRC diff vs incumbent (mean; members better of 150) |
|---|---|---|---|---|
| CYP3A4 | incumbent, logistic l2=100 | 0.5613 (0.0649) | 0.7444 | n/a |
| CYP3A4 | arm 1, balanced logistic | 0.5599 (0.0655) | 0.7447 | -0.0014; 52 |
| CYP3A4 | arm 2, LightGBM on embeddings | 0.5821 (0.0619) | 0.7518 | +0.0208; 101 |
| CYP3A4 | arm 3, LightGBM on ECFP4 | 0.4901 (0.0622) | 0.6595 | -0.0712; 19 |
| CYP2D6 | incumbent, logistic l2=100 | 0.3420 (0.0656) | 0.6313 | n/a |
| CYP2D6 | arm 1 | 0.3407 (0.0665) | 0.6261 | -0.0013; 62 |
| CYP2D6 | arm 2 | 0.3387 (0.0731) | 0.6289 | -0.0033; 69 |
| CYP2D6 | arm 3 | 0.3141 (0.0653) | 0.6042 | -0.0278; 46 |

Winner rule outcome: CYP3A4 arm 2 (LightGBM on frozen embeddings); CYP2D6 the incumbent (logistic l2=100, unweighted). The CYP2D6 candidates other than arm 3 lie within 0.003 AUPRC of each other, descriptive only.

## 12. Standing constraint: TDI test labels sealed (D039, 2026-12-10)

Recorded as D039 (Decisions.md), effective 2026-12-10 and applying throughout all Tripwire.

- Fact: OpenADMET unblinded the CYP challenge test set on 2026-11-04, including the TDI test labels (Hugging Face commit "Unblind activity data", `53cf6cc6b2c593359d2802a4710046663d7a43e7`, stamped 2026-11-05T01:55:55Z). The release is already in the repository at `cyp/data/openadmet_unblinded_release_2026-11-06/`; its inhibition and PXR labels were used in earlier one-shot scoring, as stated.
- Constraint: the TDI test labels are kept sealed by self-discipline. No TDI label file (the released TDI test file, or any file containing TDI ground-truth labels for the 750 test compounds) is read, opened or parsed by the assistant, and no code run reads one, until the single TDI test-scoring run is explicitly called for. No re-pin and no re-download of the dataset repository is ordered.
- Purpose: the record shows the TDI test scoring is a single run of heads frozen from development-matrix data alone, run after the labels became public.
- Prior exposure, as fact: before this constraint, the TDI test file's label counts (CYP3A4 747 paired with 232 positive, CYP2D6 741 paired with 44 positive) were read in the data audit (section 3), and the CYP2D6 positive count appears in the approved plan wording. No head setting, tuning choice, race arm or selection used the test file; every fit, tune and race run is recorded with the test file not loaded.

## 13. Post-race head config and stopping point

The frozen post-race head config is `cyp/artifacts/d038_tdi/tdi_head_config_v3.json` (SHA-256 `0c78ac90e3e614cddfa8df8abbf942e8cbfd99ca497fca6960c4f834920b71b3`). The TDI test-scoring run has not been called for or run, and the test file has not been loaded.

Timing on v3 (2026-12-10; measurement only). Source folder: `analysis/cyp_013_tdi_final_timing_20261210/` (file name `tdi_timing_cell_000.json` not confirmed), from `cyp/scripts/tdi_run.py fit --timing-only-cell 0` on v3, without the score-test flags; the TDI test file was not loaded. Local CPU, host Miless-MacBook-Pro-10.local, batch size 256, reference tolerance 1e-5, lgbm threads 1.
- Per member 5.005 s: build 1.128, gate 0.419, embed 2.332, heads 1.087.
- Extrapolated 150 members 750.7 s, 10.4% of the 7,200 s requested wall time; a straight multiple, not a guarantee. The scoring run adds embedding and prediction of the test compounds per member, so its real time is above this figure (not yet measured).
- Reference gate max abs diff 9.19e-7; encoder state SHA-256 `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, identical to earlier timing runs.

## 14. TDI test scoring result (2026-12-10, scored once)

Source: `analysis/cyp_013_tdi_test_20261210/tdi_fit_manifest.json` (SHA-256 `959ffbc380c96921fe06188b214ccf383f1cd1287ea588990f130b5b75de5a3a`) and `tdi_member_metrics.csv` (SHA-256 `e7282dd60529e3e648f8af6d33220b2e805d0e6097815c69ce2cfdee3238d4f2`); the numbers are from the printed run summary. Run: `tdi_run.py fit` on the frozen post-race config v3 (SHA-256 `0c78ac90e3e614cddfa8df8abbf942e8cbfd99ca497fca6960c4f834920b71b3`), released TDI test file hash `b88b67961a1ae839be9eec25d4edc608a1ccb748dc61a4af75bd36810b994a3c`, local CPU, lgbm threads 1, 150 members, scored once with no rerun. Heads: CYP2D6 logistic l2 = 100 unweighted; CYP3A4 LightGBM on frozen embeddings.

| Isoform | n | Positives | Prevalence | Ensemble AUPRC | Ensemble AUROC | Member mean AUPRC (SD) | Member mean AUROC (SD) |
|---|---|---|---|---|---|---|---|
| CYP3A4 | 747 | 232 | 0.3106 | 0.6673 | 0.8306 | 0.6352 (0.0200) | 0.8100 (0.0116) |
| CYP2D6 | 741 | 44 | 0.0594 | 0.0856 | 0.5695 | 0.0874 (0.0138) | 0.5663 (0.0232) |

The ensemble is the mean probability over the 150 members. Development matrix, selection-biased, from the same run summary: CYP3A4 mean AUPRC 0.5821, AUROC 0.7518; CYP2D6 mean AUPRC 0.3420, AUROC 0.6313.

Dropped test input rows (all non-positive): CYP2D6 7 one-arm missing TDI pIC50 plus 2 no label; CYP3A4 1 one-arm missing TDI pIC50 plus 2 one-arm missing direct pIC50 (741 + 9 and 747 + 3 equal 750).

Interpretation. CYP3A4 test performance is above its development figure with similar prevalence (0.311 against 0.328 in validation). CYP2D6 ensemble AUPRC is 1.44 times the test prevalence and AUROC is 0.57, close to chance, with only 44 positives and a prevalence shift from 21.7% in training to 5.9% in test, so the CYP2D6 numbers are descriptive and noisy.

Reporting artifact. The run summary's `members_not_converged: 150` for CYP3A4 is not a convergence failure: LightGBM heads have no convergence flag (`head_converged` is None) and the summary counts None as not converged. All CYP2D6 logistic heads converged. No change was made to the code or the result.

## 15. Persisted heads, GUI inputs and TDI route-out threshold (2026-12-10)

GUI backend and results-screen work consuming the D038 heads.

- Refit and persist, authorized once and completed: 150 members of the v3 heads persisted at `cyp/artifacts/d038_tdi/heads_v3_20261210/` (`persist_manifest.json` lists file hashes), by `cyp/scripts/tdi_persist.py`. Refit validation probabilities are identical to the sealed run on all 48,810 rows (max abs diff 0.0). `tdi_arms.py` was not hash-recorded in the sealed manifest.
- Panel heads table `analysis/gui_panel_heads_20261210/panel_heads.csv` (SHA-256 `54b3e6791fb3d396e014392900f20aa861b3c873538b791ddd077ba68bc6c6d9`), pinned as `PANEL_HEADS` in `gui_backend/config.py`: CYP3A4 and CYP2D6 TDI probability from the persisted heads; PXR-005 pEC50 and Emax from the three final checkpoints.
- Route-out threshold: D040 freezes `TDI_THRESHOLD` at 0.40 (inclusive) on the 150-member ensemble mean CYP3A4 TDI probability, replacing the earlier working value 0.8. GUI only; the exposure-multiple badge tiers stay unfrozen and proposed.
- Reference-set check behind it (`analysis/cyp3a4_tdi_reference_check_20261210/`; 38 core literature rows clear of the TDI and inhibition training files, 22 TDI and 16 clean): at 0.40, 14 of 22 TDI and 0 of 16 clean fire; at 0.80 nothing fires (maximum 0.698, verapamil); at 0.30, 3 of 16 clean fire. AUROC 0.878 (all 38), 0.926 on the 22 qHTS-clear rows (8 of 11 TDI, 0 of 11 clean at 0.40). Caveats: the highest clean score is 0.398 (iptacopan), 0.002 below the cutoff; the threshold was chosen on this set, so it is not an independent validation; missed TDIs include clarithromycin, erythromycin, troleandomycin, isoniazid and dihydralazine; reference labels are from mixed HLM and recombinant systems while the head was trained on one 30-minute preincubation endpoint. Full detail in D040.

## 16. GUI pair logic: Emax as fold change (D041, 2026-12-10)

Decision D041 (approved, GUI backend static equation only): PXR-005 Emax is a log2 fold change, so the induction leg uses 2**Emax, not the raw value. Induction leg = 1 + (2**Emax - 1) * [I] / (EC50 + [I]), EC50 uM = 10**(6 - pEC50), [I] = 1 uM declared. Emax is a reporter-assay value used as a stand-in for hepatocyte induction; no PXR-005 model or output changes.

Numbers (`analysis/gui_panel_heads_20261210/panel_heads.csv`, SHA-256 `54b3e6791fb3d396e014392900f20aa861b3c873538b791ddd077ba68bc6c6d9`): panel Emax (log2) 1.72 (ritonavir) to 2.75 (carbamazepine); 2**Emax 3.3 to 6.7. Induction leg at 1 uM: rifampin 2.39 (EC50 0.71 uM), ritonavir 1.61, verapamil 1.18, paroxetine 1.12, at most 1.07 for the other 11 drugs. Upper-bound AUCR at fm = 1, induction alone: rifampin 0.42, ritonavir 0.62.

Observation (not a decision): with the proposed, unfrozen tier boundaries, rifampin as an induction-only perpetrator falls in the 0.2-0.5 tier, below its expected clinical magnitude. Tier boundaries and the fm table remain unfrozen and unchanged.

## 17. GUI induction verdict route (D042, 2026-12-10)

Decision D042 (approved, GUI backend and results screen only): induction is reported first as a relative induction score versus rifampin at [I] = 1 uM (route 3), using the response (2**Emax - 1) * [I] / (EC50 + [I]) with the D041 Emax conversion. No AUC ratio is computed from induction; the victim exposure multiple uses the inhibition leg only. The calibrated static model with a scaling factor d (route 1) is deferred; the code keeps a switch, disabled until a factor is frozen. Induction and exposure-multiple tier boundaries and the CYP3A4 fm table (seeded, no values chosen) stay unfrozen. Basis: panel Emax spans only 1.72-2.75 (log2), so ranking comes from potency and occupancy, and with a reporter-scale Emax of about 3.4-fold rifampin cannot reach an AUCR below about 0.3. Not authorized: any clinical-validation claim; tuning cutoffs so a named drug reaches a tier. This governs the use of the D041 induction leg for induction (no AUCR from it); D041 now carries a status annotation (2026-12-10): item 2 (induction leg in the AUCR equation) is superseded by D042; the 2**Emax scale and EC50 conversion remain in force; no other D041 text is altered.
D043 (approved, GUI backend and results screen only): rifampin as a victim is treated as not cleared by CYP3A4 (cleared by deacetylation, AADAC; fm 0.0, `cyp3a4_cleared` False in `gui_backend/config.py`). Any perpetrator acting on rifampin through CYP3A4 (reversible inhibition, TDI, induction) shows a no-meaningful-effect flag with no exposure number; the rifampin-to-itraconazole induction direction is unchanged. The drop-down static-equation multiple is labelled a model bound under assumed fm = 1. Open: a literature source for the rifampin entry (currently recorded as stated by the project owner) and the other fourteen fm values, which stay unfrozen. Implementation targets: `gui_backend/config.py`, `gui_backend/verdict.py`, `gui/index.html` (implementation status not recorded here).

D044 (approved and frozen 2026-12-11): route 2, drug-specific unbound Cmax, replaces the declared [I] = 1 uM for the induction score, with rifampin anchored at 100 percent; frozen input `tripwire-route-2-pk-and-fda-tables.md` (SHA-256 `f924084f0031ed7931000439a9da54953cae21dec71d05ea185d71189af25bc7`, first held outside the repository; copied into the repository on 2026-12-11 at `analysis/gui_route2_pk_inputs_20261211/tripwire-route-2-pk-and-fda-tables.md`, repository copy SHA-256 verified identical to the pinned hash). D042 now carries a status annotation (2026-12-11): item 2 ([I] = 1 uM reference) is superseded by D044; the rest of D042 remains in force. Freeze choices: fluoxetine fu 0.055, levetiracetam fu 0.966, geometric-mean unbound Cmax for ritonavir, clarithromycin and fluconazole, ritonavir dual signal. New tier cutoffs are not set (to be sourced after the ranking is reviewed); the earlier 50/20/5 percent boundaries were unsourced and are superseded once new cutoffs are frozen. No display change before the ranking is reviewed.

D045 (approved and frozen 2026-12-11, GUI only): the induction tier is a rule, not a number. The strong-induction edge is the lowest D044 relative induction score among rifampin, carbamazepine and phenytoin (currently phenytoin, 11.8 percent), computed from the scores and never set from panel gaps. At or above the edge: strong-tier induction flag; below it: no induction flag, and moderate and weak tiers stay unset until route 1 calibration. Scores stay visible in the detail tab. This replaces the unfrozen 50/20/5 percent proposal. Consequence: ritonavir (0.94 percent) shows inhibition only; carbamazepine and phenytoin receive strong-tier flags. Exposure multiple, fixed 1 uM inhibition concentration and exposure-multiple tiers are unchanged.

D046 (approved and frozen 2026-12-11, GUI only): FDA CYP3A inhibitor and inducer classes for the 15 panel drugs are frozen as a hash-pinned label reference (`analysis/gui_fda_cyp3a_classes_20261211/fda-cyp3a-inhibitor-inducer-classes.md`, SHA-256 `cd8dcea7a635077fc18bfe55a9dbc8a0dd188bb142b7e2d67e451fb4e666d73f`; `fda_cyp3a_classes.csv`, SHA-256 `fe3b7fb8bdf6b131091c1c6384abcbd861cc5514fa50c57327a710d8670242b8`; pinned as `FDA_CYP3A_CLASSES` in `gui_backend/config.py`). Sources: FDA examples page Table 1 (current as of 05/29/2026) and index tables 2-2 and 2-3 (current as of 06/05/2023). Strong inhibitors clarithromycin, itraconazole, ritonavir; moderate erythromycin, verapamil, fluconazole; weak fluvoxamine; strong inducers rifampin, carbamazepine, phenytoin; not listed for CYP3A: fluoxetine, paroxetine, mirabegron (2D6 only), levetiracetam, pregabalin (not listed is not a confirmed non-inhibitor or non-inducer). Unresolved conflict: fluvoxamine is weak in the newer examples table, moderate in the index-table footnote (a), and examples footnote 8 reports a more than 2-fold AUC increase; recorded as weak with the conflict flagged. Cells were read through an automated page reader and not independently re-checked. Label reference only, not an input to any score.

D047 (approved 2026-12-11, GUI only): the label-versus-card comparison is a standing test (`gui_backend/tests/test_fda_label_comparison.py`) pinning all outcomes in both directions. Inhibition: four misses (clarithromycin, erythromycin, fluconazole, fluvoxamine: no CYP3A inhibition on the card); two under-tiers (itraconazole 2.18x and ritonavir 2.03x, FDA strong, cards MODERATE); one over-tier (verapamil, FDA moderate, HIGH RISK via TDI route-out); two flagged drugs FDA does not list for CYP3A (paroxetine, mirabegron, HIGH RISK via TDI; listed for 2D6); six matches. Inducers: rifampin, carbamazepine and phenytoin flagged strong, the other twelve unflagged; circular for the three defining drugs, and the independent part is that none of the twelve reaches the edge. Not validation of any score. gui_backend suite 83 passed, pxr suite 151 passed.

D048 (confirmation 2026-12-11, GUI only): the D045 strong-induction edge is wired as frozen (edge = phenytoin 0.1181, about 11.8 percent; rifampin 100 percent; no moderate or weak tiers; no flag below the edge; all scores in the detail tab). Checked against the built verdicts: flagged strong are rifampin, carbamazepine and phenytoin only; next highest is levetiracetam at 8.67 percent. No new cutoff; D045 remains governing.

D049 (approved 2026-12-11, GUI only): the inhibition limitation (fixed 1 uM concentration, fm = 1, uncalibrated exposure-multiple tiers, label-anchored freeze cycle planned) is stated in `README.md` (GUI section), the `gui_backend/verdict.py` module docstring and the verdicts meta field `inhibition_limitation` (`verdict.INHIBITION_LIMITATION`), with test `test_inhibition_limitation_is_stated_where_scope_is_stated`. The freeze cycle is not designed or approved; no change to exposure-multiple tiers, the fm table or the 1 uM concentration is authorized.

D050 (approved and frozen as working values 2026-12-11, GUI only): the exposure-multiple tier boundaries of the non-TDI card are frozen as coded in `gui_backend/verdict.py`: HIGH at 5.0 or more or 0.2 or less; MODERATE at 2.0 or more or 0.5 or less; LOW between the MODERATE boundaries and the no-effect band; NO MEANINGFUL DDI from 0.8 to 1.25 inclusive. The 1.25, 2 and 5 edges and reciprocals follow the FDA fold-change convention for CYP inhibitors (weak 1.25 to under 2, moderate 2 to under 5, strong 5 or more); not calibrated against clinical data. No card output changes. Constants renamed from proposed to frozen in `verdict.py`, the verdicts meta key (`tiers_proposed_not_frozen` to `tiers_frozen`), `config.py`, the `gui/index.html` detail-tab note and `README.md`; gui_backend suite 83 passed. Known consequence (D047): itraconazole (2.18x) and ritonavir (2.03x) read MODERATE against FDA strong and four FDA-listed inhibitors read no meaningful DDI; cause not isolated. Not authorized: changing tiers to fix label disagreements outside the planned label-anchored freeze cycle (not designed or approved), changing the fm table or the 1 uM concentration, any clinical-validation claim, any PXR-005 change. D040 item 3 carries a status annotation (2026-12-11) pointing to D050.

D051 (approved 2026-12-11, GUI backend and results screen only): the composite verdict line is restored in the center header of every pair view, reversing the earlier same-day removal of the larger center verdict box (the pair title line stays). Victim-direction information appears once, as this line; per-drug flags stay perpetrator-direction only. The line follows the two perpetrator directions: same direction on both gives one combined mutual verdict, opposing or mixed directions give a two-clause verdict naming each drug, one active direction gives a one-way verdict, none gives NO INTERACTION PREDICTED; a direction of none (including rifampin as a victim) is not a direction. The one-way and PXR mutual wordings follow the stated pattern and are not otherwise specified. Implemented as `verdict.composite_line`, a `composite` field on `pair_verdict` (the `text` field is unchanged and not displayed), and `pairComposite`/`renderComposite` in `gui/index.html`; gui_backend suite 91 passed; rendered in the browser in mock mode (itraconazole with carbamazepine). Not authorized: flag sentence, tier or cutoff changes; PXR-005 changes; clinical-validation claims. D051 also carries a dated note on the README wording about the CYP blind-set labels (reworded 2026-12-11; labels released 2026-11-04, no challenge score reported) and an unresolved conflict between D039 and the D007 closure text and `notes/Tripwire_CYP_003.md` line 492 over whether the 750-compound prediction artifact was scored; the conflict is not resolved.

## 18. Stopping point

TDI test scoring is done (once; no rerun). The short report is delivered at `analysis/cyp_013_tdi_report_20261210/tdi_final_report.md` (split sizes, positives, dropped rows with reasons, development and test results; written 2026-12-10 from the prep, race and scoring outputs). Heads are persisted and the GUI route-out threshold is frozen (D040). No production submission is authorized.
