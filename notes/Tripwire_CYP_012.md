# Tripwire-CYP-012 Session Log

**Date:** 2026-12-07 (opened)  
**Branch:** `cyp-012-qhts-pretrain` (off `main`)  
**Archive:** `notes/archive/Tripwire_CYP_012_archive_20261207.md` (pre-condensation version; its section numbers 1 to 8 are not referenced by `notes/Decisions.md`).  
**Supporting record:** `notes/Tripwire_CYP_012_supporting.md` (hashes, failed attempts, versions, verification scope).  
**Status:** Open. GO given 2026-12-08 (D036 part "GO and production plan"). Arm 2 screening replicates 1 to 3 complete (450 cells COMPLETED) and described in section 8. Arm 4 (C0 + qHTS, Slurm array 3479743, 150 cells COMPLETED) reviewed and described in section 8A. Censored (Tobit) arm: phase A (local, no GPU) complete 2026-12-08 and described in section 8B; GO given 2026-12-08 for phase B, C0 stage only (D036 part "GO for phase B of the deferred censored-regression arm, C0 stage"; config frozen); the three C0 Tobit stage-1 encoders are complete and checked (section 8B); the 150 Tobit C0 cells are complete and described descriptively in section 8B (no replication started or authorized). The updated-T121 Tobit stage is decided to be run; its implementation and packaging plan is approved and no run is authorized yet (D036 parts "Decision to run the updated-T121 stage of the deferred censored-regression arm" and "Implementation plan for the updated-T121 stage of the deferred censored-regression arm"). The three T121 Tobit stage-1 encoders are complete and checked (section 8B); the T121 Tobit screening replicates and all 450 cells are complete and described descriptively in section 8B (2026-12-09; no interval, no test or challenge scoring).

## 1. Purpose and starting state

Exploratory test of whether pretraining the Chemprop D-MPNN encoder on the public NCGC qHTS CYP panel (PubChem AIDs 410, 883, 884, 891) changes development-matrix macro ST-RAE (D036). At opening the highest decision was D035 and the highest prior session log was `notes/Tripwire_CYP_011.md`. No record edited here changes D007, D015, D021 or D022.

## 2. Design (D036, approved as an exploratory plan, 2026-12-07)

Four arms on the frozen D007 development matrix (50 folds, cell seeds 20261101 to 20261103, 150 cells), each paired against an unchanged frozen baseline:

| Arm | Description | Cells |
|---|---|---|
| 1 | updated-T121 as-is (frozen r_s1, r_s2, r_s3, D021) | 150 each, no rerun |
| 2 | updated-T121 + qHTS pretrain (order qHTS, screening, pIC50; independent encoder per seed) | 450, paired with arm 1 |
| 3 | C0 as-is (frozen `c0_full_matrix_v1`) | 150, no rerun |
| 4 | C0 + qHTS pretrain (independent encoder per cell seed) | 150, paired with arm 3 |

Reporting is paired deltas with cluster-bootstrap 95% CIs (cluster = frozen `cluster_id`); no numeric pass/fail bar. The 736 internal test and 750 challenge sets are not scored.

## 3. Baseline inventory

- Baselines exist as frozen records and were pulled from CoreHPC 2026-12-07 (`cyp/artifacts/d036_qhts/baseline_pull_20261207/`; hashes in the supporting record). Mean macro ST-RAE over 150 cells: r_s2 0.668499 (selected epoch 31), r_s3 0.669626 (epoch 29), C0 0.718103 (matches recorded O150 0.7181033743880986; recomputed 0.7181033743880987). r_s1 (selected epoch 16) O150 0.6769540372619428, already local (`t121_valinf_full_20261118/`).
- C0: 150 unique cells, 50 per seed, 150 `best.ckpt` present on CoreHPC; the premise that no C0 checkpoints exist on seeds 20261101 to 20261103 was false.
- Rejected: re-scoring the CYP-002 C0 checkpoints (seeds 20261001 to 20261005), because they trained on the 3,433-compound train split and about 82% of each fold's held-out molecules were in their training set (leakage).
- Not verified: per-cell values against earlier records beyond the means (supporting record).

## 4. qHTS data preparation (local, no training)

Assay CSVs came from the PubChem bulk archive `0000001_0001000.zip`. Method (`cyp/scripts/build_qhts_pretrain_set.py`): SMILES verbatim from PubChem; identity by InChIKey connectivity block (first 14 characters) against the 5,655 reference compounds; near-neighbors (Morgan r2 2048-bit Tanimoto >= 0.70) flagged, not removed; per assay Active = 1, Inactive = 0, Inconclusive ignored when a definitive record exists, Active+Inactive conflict = no label (part of the approved recipe).

| Stage | Count |
|---|---|
| Raw records (410 / 883 / 884 / 891) | 9,198 / 10,320 / 14,155 / 10,320 = 43,993 |
| Dropped for empty SMILES | 112 |
| Unique compounds before dedup | 13,378 |
| Removed by overlap with references | 379 (train+val 295, internal test 84, challenge 0) |
| Kept after dedup | 12,999 |
| Without a definitive label in any assay (dropped) | 753 |
| Final | 12,246 compounds, 33,239 labels |

Final labels (inactive / active): CYP1A2 3,519 / 4,012; CYP2C9 6,725 / 1,194; CYP2D6 6,167 / 1,475; CYP3A4 6,807 / 3,340. Near-neighbor flags among final compounds: any 121; train+val 102; internal test 20; challenge 3. The expected about 38k labels was not met (33,239). Overlaps are listed in `dedup_overlaps_v1.csv`; outputs are in `cyp/data/qhts_pretrain/prepared_v1/`.

## 5. Implementation (opt-in; nothing trained)

New files: `cyp/scripts/qhts_pretrain.py`, `cyp/scripts/c0_qhts_cell.py`, `cyp/tests/test_qhts_pretrain.py`, `cyp/artifacts/d036_qhts/qhts_pretrain_config.json` (status `proposed_not_frozen_until_GO`). Opt-in edits (default None, same pattern as D022): `t121_weighted_training.py`, `t121_screen_stage.py`, `t121_screen_chain_run.py`. Local tests pass; one pre-existing collection error in `test_t121_training_weights.py` is unrelated. Stage 1 is a four-task masked-BCE classifier with encoder-only transfer, and 6 independent encoders (3 per architecture; arm 4 is 150 cells, not 450). Test and hash detail is in the supporting record.

## 6. GPU timing, stage 1 (one-off Slurm batch, job 3475825)

One NVIDIA L40S, COMPLETED 0:0, 3 epochs per architecture; evidence is CoreHPC output and `timing.json` (supporting record).

| Architecture | Per epoch | Extrapolated 50 epochs |
|---|---|---|
| Updated-T121 (batch 16) | 8.31 s | 415.6 s |
| C0 (batch 64) | 5.19 s | 259.4 s |

Extrapolation is arithmetic, includes first-epoch warm-up, and covers stage 1 only. One C0 cell with the qHTS encoder (cell 0, seed 20261101, one L40S) took 74.2 s over 45 epochs (early stopped); the 3-epoch stage-1 timing encoder took 16.2 s plus 14.3 s split. Extrapolated 150 arm-4 cells: about 11,100 s (3.1 h), about half of arm 2 per 150 cells (22,137 s); per-task cap stays 30 min as in earlier 150-task arrays (not a new decision; production wall-time request set with the GO). The cell's macro ST-RAE (0.7176; frozen C0 cell 0 is 0.6930) is reference only, from a 3-epoch encoder, not a result and not evidence about pretraining.

## 7. Decisions and open items

- Stage-1 recipe approved 2026-12-07 (D036 part "Stage-1 qHTS recipe"), including masked BCE retained over censored regression; config SHA-256 `d2e966ccaa1bd26be67adbab7d9167aa4db2145c709dcdbc25e1eaf038af14cf`, dataset SHA-256 `50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce`.
- Slurm batch benchmarking adopted after interactive GPU allocation failed on CoreHPC (D036 part "Benchmarking through Slurm batch and one-off D036 stage-1 timing").
- Wall-time caps decided: 20 min per updated-T121 encoder job, 15 min per C0 encoder job; stage-1 encoder jobs only; not the GO.
- Censored pAC50 regression arm: deferred, outside D036, not authorized to build or run; a separate explicit decision entry is required for everything not listed next. Decided 2026-12-08 (D036 part "Censoring cutoff form for the deferred censored-regression arm"): the censoring cutoff is per compound, from the highest concentration with a reported value in each record's raw "Activity at ..." columns (floor pAC50 = 6 - log10(C_max in uM)), for every stage-1 qHTS compound (training and validation); no role at inference or in the downstream dev matrix or held-out sets. Decided 2026-12-08 (D036 part "Loss form for the deferred censored-regression arm"): the loss form is Tobit-style censored regression on pAC50, a Gaussian likelihood for actives with a measured pAC50 and a left-censored likelihood (probability that the latent value falls below the per-compound cutoff c) for inactives, which introduces an explicit noise scale sigma; the arm stays unauthorized to build or run. Basis for the cutoff: nominal top 57 uM (floor 4.243) but inactive records tested to about 57 uM are only 43 to 61% by AID; others top out at 25.6, 11.4 or 2.3 uM; the minimum active pAC50 is 4.4 in all four isoforms (computed in-session from the local raw files and prepared_v1, no saved script). Decided 2026-12-08 (D036 part "Design choices for the deferred censored-regression arm"): sigma learned, one per isoform (4 parameters); all actives treated equally (no curve-class weighting, no dropping near 4.4); inconclusive records excluded as in the BCE arms; epoch selection by lowest macro validation Tobit NLL on the same Butina 0.30 split (seed 20261001), 50 epochs, recipe otherwise unchanged; both bases in stages, C0 first (3 stage-1 encoders, 150 cells), updated-T121 stage (3 screening replicates, 450 cells) after the C0 report with its own go; each arm paired cell by cell with its matching BCE arm (arm 4 for C0, arm 2 for T121; primary) and with the frozen baseline (reference); single stage-1 run per seed for the C0 first pass, replication only if clearly different from arm 4, decided then; new prepared dataset v2 (same raw files, rows and split as v1, per-compound floor columns per isoform; v1 and its pinned hash untouched; lowest floor merged over several inactive records; floor from the highest filled "Activity at X uM" cell; records with no concentration values masked in the censored term, not imputed, count to be taken before building). Decided 2026-12-08 (D036 part "Phase A for the deferred censored-regression arm"): phase A (local, no GPU) approved: builder extension emitting prepared dataset v2 (v1 and its hash untouched, v1 columns byte-identical in v2), Tobit loss with learned per-isoform sigma and a stage-1 module (regression head, macro validation Tobit NLL epoch selection, same encoder file format), a new separate draft config (frozen v1 config untouched), unit tests, local CPU micro-fit, and a package dry run outside the repo under `python -I`; targets and floors standardized per isoform with train-partition actives' mean and SD, sigma initialized at 1, loss reduction the same pooled masked mean as the BCE arm. Read-only verification of "empty cell = not tested" against the PubChem assay descriptions approved and done 2026-12-08 (section 8B): the assay descriptions do not document the reading, and data structure supports it; Number-of-Points is empty in AID 410. No separate timing job for this arm: wall time extrapolated locally from the BCE C0 arm's recorded stage-1 run, with the 15-minute stage-1 cap and 30-minute cell cap kept (deviation from the one-off Slurm timing routine, this arm only). Phase B GO decided 2026-12-08 (D036 part "GO for phase B of the deferred censored-regression arm, C0 stage"): three C0 stage-1 encoders (seeds 20261101 to 20261103, Slurm array, 15-minute cap per task), then, after the encoder phase is reported and checked, the 150 C0 cells (30-minute cap per task; failed cells adjudicated, not retried blindly); config frozen as `frozen_at_GO_20261208`, SHA-256 `682effdf8952ec403ff6b54aa06b27a0aff0aa6cd64ba5e3b883c02cb0ee5b1f`. Updated-T121 stage decided 2026-12-08 (D036 part "Decision to run the updated-T121 stage of the deferred censored-regression arm"): to be run per the design choices (3 stage-1 encoders, 3 screening replicates, 450 cells; paired with arm 2 as primary and r_s1 to r_s3 as reference; same phase discipline as C0); implementation and packaging plan approved 2026-12-08 (D036 part "Implementation plan for the updated-T121 stage of the deferred censored-regression arm"): T121 Tobit stage-1 script, sbatch (20-minute cap, `d036_tobit_t121_stage1_20261208`), package builder, `--variant` switch in `t121_d036_layout.py` (default `bce`), tests, local CPU micro-fit, package dry run; deployed T121 package reused for screening and cells only after its `SHA256SUMS.txt` check passes on CoreHPC (else rebuild); no timing job (caps 20 / 30 / 30 minutes); no GPU run or submission is authorized until pre-submission checks are reported and a separate go is given. Still not authorized: any replication of a run; C0 replication; any test or challenge scoring; the arm stays outside D036's four arms. About 8 to 12% of records list excluded points (1113, 843, 788, 495 in AIDs 410, 883, 884, 891); they matter only where the cell is empty.
- GO and production plan approved 2026-12-08 (D036 part "GO and production plan"): config frozen (status `frozen_at_GO_20261208`, SHA-256 `e876718e4180e066d92832e44efc29688f36e5d013159b10d12713c94d0b1e40`); six phases (build, 6 encoders, 3 screening runs, 450 arm-2 cells, 150 arm-4 cells, local paired analysis), each launched only after the prior phase is reported and checked; failed cells are adjudicated, not retried blindly. Test/challenge scoring, recipe or arm changes and the censored arm remain unauthorized.
- Open: unit of the cluster-bootstrap CI (to be taken from the existing project definition; an explicit decision entry is required before analysis) and the global Slurm-benchmarking working-rule wording (an explicit decision entry is required). No instruction file edited.

## 8. Arm 2 results (updated-T121 + qHTS, 3 screening replicates; 2026-12-08)

Runs: Slurm jobs 3490702 and 3490709 (replicate 1), 3490710 (replicate 2), 3490711 (replicate 3); run roots `t121_d036_q_s{1,2,3}_cells_run` on CoreHPC. All 450 cells COMPLETED, 0 INCOMPLETE. Each cell saved `fit/best.ckpt`; 150 checkpoints are present per replicate, and the checkpoint hash in `result.json` matched the file on disk for the cell checked. Per-cell values were read from the `result.json` files; the computation was done in-session and is not yet saved as an analysis script or file.

Metric: macro ST-RAE (lower is better) on the 150-cell D007 development matrix, each replicate paired cell by cell (fold, repetition, seed) with its frozen updated-T121 baseline. Baseline means were reproduced from source files: r_s1 0.67695 (`analysis/cyp_009_error_diagnostic_20261124/full_150/cell_metrics.csv`, mean of 4 isoform `st_rae_recomputed`), r_s2 0.66850 and r_s3 0.66963 (`cyp/artifacts/d036_qhts/baseline_pull_20261207/` `result.json` files).

| Replicate | Arm mean | Mean paired delta | Cells improved | Folds improved | Screening epoch |
|---|---|---|---|---|---|
| 1 | 0.67003 | -0.00692 | 106/150 | 9/10 | 31 |
| 2 | 0.67452 | +0.00602 | 56/150 | 1/10 | 16 |
| 3 | 0.67131 | +0.00168 | 63/150 | 4/10 | 41 |

- Mean of the three replicate deltas (delta_bar): +0.00026; SD of the three replicate deltas: 0.0066. Replicate 1 favors pretraining and replicates 2 and 3 do not; the sign is not stable across replicates.
- Cell-level deltas averaged over replicates: 74/150 cells improved, 5/10 folds improved. Cross-replicate correlation of cell deltas is 0.22 to 0.31.
- Fold 10 is worse in all three replicates (+0.0096, +0.0169, +0.0100); fold 2 is better in all three (-0.0092, -0.0052, -0.0057).
- Descriptive only. No confidence interval was computed; the cluster-bootstrap unit is undecided (an explicit decision entry is required before any interval). Exploratory, no numeric pass/fail bar. Internal test (736) and challenge (750) sets are not scored.

## 8A. Arm 4 results (C0 + qHTS, single run; 2026-12-08)

Run: Slurm array 3479743, run root `c0_d036_q_cells_run` on CoreHPC, `trial_001`. All 150 cells COMPLETED, 0 INCOMPLETE; 150 `fit/best.ckpt` files present. Per-cell values were read from the `result.json` files; the computation was done in-session and is not yet saved as an analysis script or file.

Metric: macro ST-RAE (lower is better) on the 150-cell D007 development matrix, paired cell by cell (fold, repetition, seed) with frozen C0 `c0_full_matrix_v1`. Baseline mean 0.718103, reproduced from the `result.json` files under `cyp/artifacts/d036_qhts/baseline_pull_20261207/tripwire-d006/d006_bundle/cyp/artifacts/cyp_007/c0_full_matrix_v1/trials/trial_001/`.

| Quantity | Value |
|---|---|
| Arm mean | 0.70627 |
| Mean paired delta | -0.01183 (median -0.01151) |
| SD of cell deltas | 0.0188 |
| Range of cell deltas | -0.0617 to +0.0524 |
| Cells improved | 113/150 |
| Folds improved | 10/10 (fold mean deltas -0.0009 to -0.0287) |
| Repetitions | all 5 negative (-0.0088 to -0.0134) |
| Seeds | all 3 negative (-0.0081 to -0.0159) |

- Arm 4 has a single run (one stage-1 encoder per seed, no screening replicates), so no replicate-to-replicate spread is available, unlike arm 2 (replicate delta SD 0.0066).
- The arm-4 mean (0.7063) remains above the updated-T121 baselines (0.668 to 0.677) and the arm-2 means (0.670 to 0.675). Arms are not compared to each other in D036.
- Descriptive only. No confidence interval was computed; the cluster-bootstrap unit is undecided (an explicit decision entry is required before any interval). Exploratory, no numeric pass/fail bar. Internal test (736) and challenge (750) sets are not scored.

## 8B. Censored (Tobit) arm, phase A results (local, no GPU, no Slurm; 2026-12-08)

Scope: phase A of D036 part "Phase A for the deferred censored-regression arm" (approved; recorded in `notes/Decisions.md`, not re-entered here). Everything below was computed or run in-session on the Mac; hashes and check detail are in the supporting record.

**Files (uncommitted).** `cyp/scripts/build_qhts_pretrain_set.py` extended (`--emit-floors`: v2 adds `{iso}_floor_pAC50` columns; v1 behavior unchanged); new `cyp/scripts/qhts_tobit.py` (Tobit loss, learned per-isoform log sigma in a two-channel regression head, standardization from train-partition actives, epoch selection by macro validation Tobit NLL, same encoder file format); new `cyp/tests/test_qhts_tobit.py` (10 tests) and 4 new tests in `test_build_qhts_pretrain_set.py`; draft config `cyp/artifacts/d036_qhts/qhts_censored_config.json` (status `draft_pending_GO`; the frozen BCE config is untouched, SHA-256 `e876718e...` unchanged); launch material in `qualification/d036_tobit_c0_stage1_20261208/`; built dataset `cyp/data/qhts_pretrain/prepared_v2/`.

**Dataset v2.** 12,246 rows, same as v1; every v1 column byte-identical and in the same order (checked on the real build); v1 hash unchanged. Floors exist for every Inactive label (no record needed masking): CYP1A2 3,519, CYP2C9 6,725, CYP3A4 6,807, CYP2D6 6,167. Floors take four discrete levels (pAC50 about 4.243/4.244, 4.592, 4.942, 5.641; the 5.641 level only for CYP1A2 and CYP2C9); the share at the 57 uM floor is 54% (CYP1A2), 43% (CYP2C9), 63% (CYP3A4), 53% (CYP2D6).

**Empty-cell reading (read-only check).** PubChem assay descriptions (AIDs 410, 883, 884, 891, via the REST description JSON; the HTML pages returned a bot-check page) do not state what an empty "Activity at X uM" cell means, do not state per-compound or per-plate concentration series, and give no numeric potency cutoff for Active. The data instead show a few fixed fill patterns; in AID 410 the highest concentration is fixed per compound library (Pharmacopeia, Sigma-Aldrich, Tocris, Timtec, UPCMLD, UWisc all 57 uM; Prestwick 25.6 uM; NCI 11.4 or 2.3 uM). The reading "empty = not tested" is therefore supported by data structure and is not documented by the assay descriptions. `Excluded_Points` is a per-concentration flag (1 = excluded) in AIDs 883, 884, 891.

**Tests.** `scripts/run_tests.sh`: test_qhts_pretrain 11, test_build_qhts_pretrain_set 9, test_c0_qhts_plan_cells 4, test_t121_d036_layout 5, test_qhts_tobit 10 passed (39). Coverage: closed-form Tobit likelihood, one-sided censored branch, masking and pooled reduction, learned sigma reachable by and moved by the optimizer, table loader (floor-less inactive masked, active without pAC50 refused), train-only standardization, encoder initialization identical to the BCE arm for the same seed, and the produced encoder loading strictly into the consuming model.

**Local CPU micro-fit** (real v2 data, C0 architecture, seed 20261101, same split as the BCE arm: 11,021 train / 1,225 validation compounds; 3 epochs). BCE 22.9 s vs Tobit 25.7 s, ratio 1.12. Tobit macro validation NLL 1.141, 0.956, 0.889; sigma (standardized units) rose from about 1.04 to about 1.12 to 1.15; no non-finite values. Extrapolation: the recorded BCE C0 real stage-1 run (4:44 for 50 epochs) times 1.12 is about 5.3 min against the 15-minute cap. This assumes the CPU ratio carries over to the L40S; it is an extrapolation, not a measurement.

| Isoform | Standardization (mean / SD, train actives) | Train observed / censored | Validation observed / censored |
|---|---|---|---|
| CYP1A2 | 5.447 / 0.687 | 3602 / 3168 | 410 / 351 |
| CYP2C9 | 5.433 / 0.628 | 1084 / 6039 | 110 / 686 |
| CYP2D6 | 5.560 / 0.773 | 1336 / 5527 | 139 / 640 |
| CYP3A4 | 5.321 / 0.497 | 3052 / 6081 | 288 / 726 |

**Package dry run** (outside the repo, `python -I`, Mac). A package built by `build_package.py` (22 files) stops correctly on the draft config ("config not frozen"), on a seed not in the list, on a tampered file (hash mismatch), and, with the config marked frozen in a dry-run copy only, on "no CUDA device" after the hash, config and seed checks pass. The production sequence run from the package alone on CPU for 2 epochs reproduced the micro-fit validation NLL (1.1413, 0.9555) and produced an encoder file that loads and applies to the consuming model.

**Not verified.** The production script's GPU path on CoreHPC; the cells package for the Tobit encoders (to be built after stage 1, since encoder hashes are needed). No GPU run, no submission and no frozen config exist. Stage-1 encoders, the 150 cells, the updated-T121 stage and C0 replication remain unauthorized pending a separate explicit GO.

**Context for any later held-out plan** (dataset v2 report): 84 qHTS compounds matching the 736 internal test set by connectivity block were removed (295 matching train/validation); 20 retained qHTS compounds have a near neighbor (Tanimoto >= 0.70) in the internal test set and 3 in the challenge set (flagged, not removed).

**Open item (not a decision).** The C0 cell runner labels cell results `c0_qhts_pretrain` for both BCE and Tobit encoders; Tobit cells would be distinguished only by run root and encoder hash unless the runner is changed, which is outside approved phase A scope.

**Phase B, C0 stage-1 encoders (2026-12-08).** Slurm array 3498333 (tasks 0 to 2, seed ids 20261101 to 20261103), run root `d036_tobit_stage1_20261208` on CoreHPC. Package and sbatch hashes were verified on CoreHPC before submission (PACKAGE_OK). All three tasks COMPLETED 0:0 at 4:44, 4:43 and 4:41 (measured; the pre-run extrapolation was about 5.3 min and the 15-minute cap was not approached); fit 257.8 to 261.0 s plus about 15.6 s data preparation per task. All finite; 11,021 train / 1,225 validation compounds; standardization identical across seeds and equal to the local micro-fit's.

| Seed | Selected epoch | Validation Tobit NLL first / last / best | Sigma (standardized; CYP1A2, CYP2C9, CYP2D6, CYP3A4), first to last |
|---|---|---|---|
| 20261101 | 30 | 1.1412 / 0.6860 / 0.6730 | [1.036, 1.036, 1.035, 1.046] to [0.886, 1.68, 1.521, 1.021] |
| 20261102 | 22 | 1.1796 / 0.7010 / 0.6784 | [1.037, 1.037, 1.036, 1.047] to [0.879, 1.667, 1.493, 1.005] |
| 20261103 | 29 | 1.1482 / 0.6861 / 0.6702 | [1.034, 1.034, 1.034, 1.047] to [0.889, 1.645, 1.503, 1.017] |

Each output directory holds `qhts_encoder.pt`, `qhts_stage_record.json` and `validation_split.csv`; encoder hashes are in the supporting record. This is the encoder-phase check the GO requires before the cells. No downstream performance result exists.

**Phase B, C0 cells (2026-12-08).** Cell package tarball SHA-256 `1243700593d3...` (25 files; array 0 to 149, 30-minute cap), run root `c0_d036_tobit_cells_run` on CoreHPC. Cell 0 ran first as a single-task gate (job 3500303, COMPLETED 0:0, 1:22 elapsed, one `COMPLETED.json`, zero `INCOMPLETE.json`, warnings in `.err` only, macro ST-RAE 0.6979, encoder hash 74cb9720... read from `provenance.json`); cells 1 to 149 followed as job 3500997. The final check read all 150 `result.json` and `provenance.json` files: encoder identity correct, exactly three groups, cell seed = encoder seed, 50 cells each (20261101 to 74cb9720..., 20261102 to 6876abfe..., 20261103 to 3edfe744...). Slurm state (reported output): job 3500303 COMPLETED 0:0 x1 and job 3500997 COMPLETED 0:0 x149, i.e. 150 of 150 tasks COMPLETED 0:0, no failures. File counts under the run root (reported output): COMPLETED.json 150, INCOMPLETE.json 0, STARTED.json 150, `fit/best.ckpt` 150; all 150 `result.json` and `provenance.json` files read successfully.

Metric: macro ST-RAE (lower is better) on the 150-cell D007 development matrix, paired cell by cell (fold, repetition, seed). Computed in-session from the 150 per-cell values; the analysis is not saved as a script. Per-cell tables are in `analysis/d036_dev_matrix_cell_tables_20261208/` (`arm2_s1.csv`, `arm2_s2.csv`, `arm2_s3.csv`, `arm4.csv`, `tobit_c0.csv`; columns cell, fold, repetition, seed, macro_st_rae).

| Quantity | Tobit minus frozen C0 | BCE arm 4 minus frozen C0 | Tobit minus BCE arm 4 (primary) |
|---|---|---|---|
| Arm means | Tobit 0.70293; BCE 0.70627; frozen C0 0.71810 | | |
| Mean delta | -0.01518 | -0.01183 | -0.00334 |
| Median / SD | -0.01760 / 0.0166 | | -0.00255 / 0.0127 |
| Cells improved (or lower) | 121/150 | 113/150 | 94/150 |
| Folds improved (or lower) | 10/10 | 10/10 | 7/10 |
| Range | -0.0484 to +0.0277 | | -0.0424 to +0.0286 |

- Tobit minus frozen C0: by repetition -0.0119 to -0.0190; by seed -0.0144, -0.0156, -0.0155.
- Tobit minus BCE arm 4: by seed 20261101 -0.0063, 20261102 -0.0041, 20261103 +0.0003; by fold -0.0099 to +0.0037.
- Correlation of the two arms' cell deltas versus frozen C0: 0.749.
- Interpretation boundary: each arm is a single run with one stage-1 encoder per seed and no replicate spread. For the updated-T121 BCE arm the SD of replicate deltas was 0.0066, larger than the Tobit-minus-BCE mean here, so the difference between loss forms is not distinguishable from run-to-run variation on this evidence. Descriptive only; no confidence interval (cluster-bootstrap unit undecided, an explicit decision entry is required); exploratory, no numeric pass/fail bar; internal test (736) and challenge (750) sets not scored.
- Under the recorded design choice, C0 replication is considered only if the result differs clearly from the BCE arm; none was started and none is authorized.

**Updated-T121 Tobit stage, local preparation (2026-12-08; no GPU, no Slurm, nothing transferred).** Under the approved plan (D036 part "Implementation plan for the updated-T121 stage of the deferred censored-regression arm"):
- Edits and new files (uncommitted): `cyp/scripts/t121_d036_layout.py` gains `--variant` (default `bce`, behavior unchanged; `tobit` gives run roots `t121_d036_tobit_s{N}_{screen,cells}_run` and reads encoders from `d036_tobit_t121_stage1_20261208/out/t121_s{seed}/`); `test_t121_d036_layout.py` 8 tests; `test_qhts_tobit.py` 12 tests, including a T121-architecture tiny fit, strict load into the T121 consumer, refusal by the C0 consumer, and encoder initialization identical to the T121 BCE arm; new `qualification/d036_tobit_t121_stage1_20261208/` with `stage1_tobit_t121_production.py` (copy of the C0 Tobit script with arm t121 and the trial_121 proposal; the C0 script is untouched), `stage1_tobit_t121.sbatch` (array of 3, 20-minute cap, output dir `d036_tobit_t121_stage1_20261208`) and `build_package.py`.
- Package: `qualification/d036_tobit_t121_stage1_package_20261208.tar.gz` (23 files plus `SHA256SUMS.txt`; sums verified locally).
- Tests (`scripts/run_tests.sh`): 11 + 9 + 4 + 8 + 12 = 44 passed.
- Local CPU micro-fit, T121 config, real v2 data, seed 20261101, same split as the BCE arm, 3 epochs: BCE 77.8 s, Tobit 78.0 s (ratio 1.001); Tobit macro validation NLL 1.2599, 0.9920, 0.8767; sigma (standardized) 1.02 to 1.03 rising to 1.10 to 1.15; no non-finite values. Extrapolation (not measured on GPU): the recorded BCE T121 real stage-1 run (7:05) times 1.00 is about 7 minutes per task against the 20-minute cap; it assumes the CPU ratio carries over to the L40S (for C0 the measured GPU time, 4:44, equalled the extrapolation basis closely).
- Package checks (outside the repo, `python -I`, Mac): stops correctly on a bad seed, on a tampered proposal (hash mismatch) and on "no CUDA device" after the hash, config-status, derived-from and seed checks pass; the production sequence run from the package alone on CPU for 2 epochs reproduced the micro-fit validation NLL exactly (1.2599, 0.9920) and produced an encoder that loads and applies to the T121 consumer. The deployed CoreHPC package's pin for `qhts_pretrain.py` matches the repo (00572708... in both).
- Not verified: the GPU path of the T121 Tobit stage-1 on CoreHPC; `sha256sum -c` of the deployed T121 package on CoreHPC (to be run before the screening phase; result not yet reported); screening manifests and cell environments (they need the three encoder hashes, so they follow the encoder phase). No run is authorized until pre-submission checks are reported and a separate go is given.

**Updated-T121 Tobit stage-1 encoders (2026-12-08).** Slurm array 3509216 (tasks 0 to 2, seed ids 20261101 to 20261103), run root `d036_tobit_t121_stage1_20261208` on CoreHPC; package and sbatch hashes as in the supporting record (the submission was reported; the pre-submission hash lines were not seen). All three tasks COMPLETED 0:0 at 7:07, 7:11 and 7:10 (measured; extrapolated about 7 minutes; the 20-minute cap was not approached); fit 403.7, 406.6, 404.6 s plus about 15.7 s data preparation. All finite; 11,021 train / 1,225 validation compounds; standardization identical to the C0 stage and the local micro-fit.

| Seed | Selected epoch | Validation Tobit NLL first / last / best | Sigma (standardized; CYP1A2, CYP2C9, CYP2D6, CYP3A4), first to last |
|---|---|---|---|
| 20261101 | 17 | 1.2554 / 0.8180 / 0.6615 | [1.018, 1.02, 1.02, 1.028] to [0.723, 1.315, 1.176, 0.837] |
| 20261102 | 14 | 1.1202 / 0.8114 / 0.6594 | [1.019, 1.021, 1.02, 1.028] to [0.727, 1.33, 1.152, 0.844] |
| 20261103 | 16 | 1.1368 / 0.8350 / 0.6616 | [1.018, 1.019, 1.02, 1.029] to [0.726, 1.315, 1.155, 0.831] |

The last-epoch validation NLL (about 0.81 to 0.84) is clearly above the best (about 0.66), so selection by lowest validation NLL chose early epochs (14 to 17); this is the decided selection rule operating, not a failure. Each output directory holds `qhts_encoder.pt`, `qhts_stage_record.json` and `validation_split.csv`; encoder hashes are in the supporting record. The encoder phase is reported and checked as the phase discipline requires. No downstream performance result exists. Screening manifests and cell environments for the tobit variant are prepared locally (generated with `t121_d036_layout.py manifests --variant tobit` from the deployed package's pins and the existing smoke evidence); each manifest passes the launcher's own `validate_manifest` and differs from the corresponding arm-2 manifest only in `output_dir` (`t121_d036_tobit_s{N}_screen_run`) and the `qhts_encoder` path and hash. Not yet transferred or submitted. Not verified: the result of `sha256sum -c` of the deployed T121 package on CoreHPC (not reported); the screening runs; the cells.

**Updated-T121 Tobit stage: screening and cells (runs 2026-12-08/09; recorded 2026-12-09).** Stage-1 encoders are described above (array 3509216).
- Screening replicates: jobs 3512333, 3512334, 3512335 COMPLETED 0:0 in 4:10, 4:09, 4:06; selected epochs 11, 12, 13 (scores 0.21149, 0.21072, 0.21067). Selected-screen records and checkpoints are in the supporting record.
- Cells: cell environments were built locally with `t121_d036_layout.py cells --variant tobit`. The pre-submission step-2 hash output (tarball, `.sh`, DEPLOYED_PACKAGE_OK) and the planner output were not seen. Gate: cell 0 of replicate 1, job 3512381, COMPLETED 0:0 in 2:01 (30-minute cap); `provenance.json` showed the Tobit run root, a screen checkpoint hash equal to the replicate-1 selection record, macro ST-RAE 0.6536157 and 38 epochs; the encoder file hash was not separately checked. Full arrays: 3512390 (replicate 1, cells 1 to 149), 3512391 (replicate 2, cells 0 to 149), 3512392 (replicate 3, cells 0 to 149). Counts per replicate COMPLETED / INCOMPLETE / STARTED / `best.ckpt` = 150 / 0 / 150 / 150; no non-COMPLETED sacct rows.
- Per-cell tables were extracted from `provenance.json["result"]` on CoreHPC and transferred (tarball hash verified equal after transfer); CSVs in `analysis/d036_dev_matrix_cell_tables_20261208/tobit_t121_tables/`.

Metric: macro ST-RAE (lower is better), 150-cell D007 development matrix, paired cell by cell, computed locally from the tables (in-session, no saved script).

| Replicate | Tobit T121 mean | Arm 2 mean | Tobit minus arm 2 | Cells Tobit lower | Frozen baseline | Tobit minus baseline |
|---|---|---|---|---|---|---|
| 1 | 0.6742 | 0.6700 | +0.00412 | 58/150 | r_s1 0.67695 | -0.0028 |
| 2 | 0.6775 | 0.6745 | +0.00298 | 61/150 | r_s2 0.66850 | +0.0090 |
| 3 | 0.6750 | 0.6713 | +0.00373 | 61/150 | r_s3 0.66963 | +0.0054 |
| Pooled / mean | 0.67556 | 0.67195 | +0.00361 | 180/450 | | +0.0039 |

- Per-cell SD of the Tobit-minus-arm-2 delta is about 0.013 to 0.015. Averaged over the 50 fold-repetition units, Tobit is lower in 13 of 50.
- Reading: the Tobit T121 arm is not better than the BCE T121 arm (primary comparison); it is slightly worse on average (about a quarter of the per-cell SD) and no better than the frozen baselines (reference). Descriptive only. No interval or significance statement: the cluster-bootstrap unit is undecided (an explicit decision entry is required) and the 450 cells are not independent. No test or challenge scoring was done.
- The cell-label issue and the held-out evaluation plan remain open as recorded elsewhere in this section.

## 9. Claim boundary

Arm 2 results in section 8 are descriptive paired differences on the development matrix only: the mean effect is near zero relative to between-replicate spread, no interval has been computed, and no claim of improvement is supported or authorized (D036). Arm 4 results in section 8A are likewise descriptive paired differences on the development matrix only, from a single run without replicate spread and without an interval; no claim of improvement is supported or authorized (D036). Section 8B is implementation evidence plus descriptive paired differences on the development matrix only, from a single run (C0) or three replicates (updated-T121) without an interval; no claim that the censored loss differs from the BCE arm, or improves on it, is supported or authorized. No test or challenge scoring has been done. The prepared dataset and code are inputs only.
