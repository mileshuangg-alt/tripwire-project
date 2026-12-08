# Tripwire-CYP-012 Session Log

**Date:** 2026-12-07 (opened)  
**Branch:** `cyp-012-qhts-pretrain` (off `main`)  
**Status (current):** Open. D036 (qHTS pretraining versus matching frozen baselines; approved as an exploratory plan) is recorded. qHTS data preparation is complete and the stage-1 code is implemented and tested locally (opt-in), and a local CPU benchmark and a one-off GPU stage-1 timing on one L40S are done (section 6). No production run has been launched and nothing trains until an explicit GO decision entry. The stage-1 recipe, including the label definition, was approved 2026-12-07 as a part of D036 (recipe only; config status remains `proposed_not_frozen_until_GO`).

## 1. Session purpose and starting state

Session 012 takes up the exploratory test of whether pretraining the Chemprop D-MPNN encoder on the public NCGC qHTS CYP panel (PubChem AIDs 410, 883, 884, 891) changes development-matrix macro ST-RAE (D036).

Identifiers derived from the repository at opening: highest decision D035 (`notes/Decisions.md`); highest prior session log `notes/Tripwire_CYP_011.md` (open). No record edited under this session changes D007, D015, D021 or D022.

## 2. Design decision (D036, 2026-12-07)

D036 in `notes/Decisions.md` (Approved as a plan, exploratory; no run launched) fixes four arms on the frozen D007 development matrix (50 folds, cell seeds 20261101 to 20261103, 150 cells), each paired against an unchanged frozen baseline:

| Arm | Description | Cells |
|---|---|---|
| 1 | updated-T121 as-is (frozen r_s1, r_s2, r_s3 from D021) | 150 each, no rerun |
| 2 | updated-T121 + qHTS pretrain (order qHTS, screening, pIC50; independent encoder per seed) | 450, paired with arm 1 |
| 3 | C0 as-is (frozen `c0_full_matrix_v1`) | 150, no rerun |
| 4 | C0 + qHTS pretrain (independent encoder per cell seed) | 150, paired with arm 3 |

Reporting is paired deltas with cluster-bootstrap 95% CIs (cluster = frozen `cluster_id`); no numeric pass/fail bar. The 736 internal test and the 750 challenge set are not scored.

## 3. Baseline inventory findings

- Arms 1 and 3 baselines exist as frozen records. Arm 1: r_s1 (screening seed 20261101, selected epoch 16, O150 0.6769540372619428, local `t121_valinf_full_20261118/`), r_s2 (20261102, epoch 31), r_s3 (20261103, epoch 29), per D021 (`notes/Tripwire_CYP_008.md`).
- C0 per-cell record verified on CoreHPC (read-only): 150 unique (repetition, fold, cell seed) cells, 50 per seed, 150 `best.ckpt` present; O150 recomputed 0.7181033743880987 against recorded 0.7181033743880986 (reproduced to the last digit). Per-seed means and the comparison-file hash are in `notes/Tripwire_CYP_012_supporting.md`.
- Baseline pull completed 2026-12-07 (CoreHPC tarball, 1054 entries, SHA-256 identical on CoreHPC and the Mac; extracted to `cyp/artifacts/d036_qhts/baseline_pull_20261207/`; hashes in the supporting record). r_s2 and r_s3: 150 `result.json`, 150 `COMPLETED.json`, 150 `cell_plan.json` each, 150 distinct (repetition, fold, seed) keys, 50 per cell seed, config D007-T121, one `proposal.json` (trials/trial_121); selected epochs 31 and 29; mean macro ST-RAE over 150 cells 0.668499 (r_s2) and 0.669626 (r_s3). C0: 150 `result.json`, 150 distinct keys, 50 per seed, config C0, mean 0.718103 (matches recorded O150). C0 `trial_001/proposal.json` has config C0 with batch size 64, dropout 0.0, FFN hidden 300 and 1 layer, message hidden 300, depth 3, max_lr 0.001, warmup 2, final_lr_ratio 0.1, init_lr_ratio 0.1, role "D007 frozen C0 comparator"; the arm-4 runner requires config_name C0. r_s1 was not in this pull; its per-cell values are already local (`analysis/cyp_009_error_diagnostic_20261124/full_150/cell_metrics.csv`, `t121_valinf_full_20261118/`). Verified: file counts, key uniqueness, config names, means, selected epochs. Not verified: per-cell values against earlier records beyond the means, and individual `result.json` hashes against prior records.
- The premise that no C0 checkpoints exist on seeds 20261101 to 20261103 was checked and found false.
- Rejected: re-scoring the CYP-002 C0 checkpoints (seeds 20261001 to 20261005) on the development matrix, because they trained on the 3,433-compound train split and about 82% of each fold's held-out molecules were in their training set (leakage).

## 4. qHTS data preparation (2026-12-07, local, no training)

**Sources.** Assay CSVs for AID 410 (CYP1A2), 883 (CYP2C9), 884 (CYP3A4) and 891 (CYP2D6) were taken from the PubChem bulk archive `0000001_0001000.zip` (members fetched by HTTP range, zip CRC checked). The REST assay endpoint refused AIDs 883, 884 and 891 above 10,000 SIDs. An API copy of AID 410 exists under `cyp/data/qhts_pretrain/raw/aid_410/` and was not used. Hashes are in the supporting record.

**Method** (`cyp/scripts/build_qhts_pretrain_set.py`; 4 tests passed locally via `scripts/run_tests.sh`).
- SMILES taken verbatim from PubChem and parsed with RDKit 2026.03.6 (frozen featurization takes released SMILES without further standardization).
- Identity is the InChIKey connectivity block (first 14 characters) of the full structure or of its largest fragment, matched against the 5,655 reference compounds (4,169 train+val, 736 internal test, 750 challenge blinded).
- Near-neighbors (Morgan r2 2048-bit Tanimoto >= 0.70, the frozen cluster method) are flagged, not removed.
- Labels per assay: Active = 1, Inactive = 0, Inconclusive ignored when a definitive record exists, Active+Inactive conflict = no label. This label definition is part of the recipe approved 2026-12-07 (D036); raw outcomes are retained.

**Counts.**

| Stage | Count |
|---|---|
| Raw records (410 / 883 / 884 / 891) | 9,198 / 10,320 / 14,155 / 10,320 = 43,993 |
| Dropped for empty SMILES (none failed to parse) | 112 (24 / 24 / 40 / 24) |
| Unique compounds before dedup | 13,378 |
| Removed by overlap with references | 379 (train+val 295, internal test 84, challenge 0) |
| Kept after dedup | 12,999 |
| Kept but without a definitive label in any assay | 753 (dropped) |
| Final | 12,246 compounds, 33,239 labels |

Final labels (inactive / active): CYP1A2 3,519 / 4,012; CYP2C9 6,725 / 1,194; CYP2D6 6,167 / 1,475; CYP3A4 6,807 / 3,340.

Label status among kept compounds (active / inactive / conflict / inconclusive-only / not tested): 410 4012 / 3519 / 59 / 553 / 4856; 883 1194 / 6725 / 50 / 1205 / 3825; 884 3340 / 6807 / 25 / 2525 / 302; 891 1475 / 6167 / 60 / 1472 / 3825.

Near-neighbor flags among final compounds: any 121; train+val 102; internal test 20; challenge 3.

The expectation of about 38k labels was not met: 33,239 labels (raw Active+Inactive records total 37,205 before merging duplicate structures, removing overlaps and conflicts). Every overlap is listed in `dedup_overlaps_v1.csv`; outputs are in `cyp/data/qhts_pretrain/prepared_v1/`.

## 5. Stage-1 implementation and tests (opt-in; nothing trained, nothing launched)

**New files:** `cyp/scripts/qhts_pretrain.py`, `cyp/scripts/c0_qhts_cell.py`, `cyp/tests/test_qhts_pretrain.py`, `cyp/artifacts/d036_qhts/qhts_pretrain_config.json` (status `proposed_not_frozen_until_GO`).

**Opt-in edits to existing files** (default None leaves behavior unchanged; same pattern as D022): `cyp/scripts/t121_weighted_training.py` (new `qhts_encoder` argument of `build_t121_screen_prefit_state`), `cyp/scripts/t121_screen_stage.py` (pass-through), `cyp/scripts/t121_screen_chain_run.py` (manifest key `qhts_encoder` with pinned roles `qhts_encoder` and `qhts_module`).

**Design (recipe approved 2026-12-07, D036; not the GO).** Stage 1 is a four-task masked-BCE classifier on the arm's own architecture; encoder-only transfer; fresh heads, optimizer and scheduler at each later stage; all weights trainable; epoch selection by lowest macro validation BCE; validation by the screening-stage cluster split method with seed 20261001. The arm 2 hook is on the screening run (qHTS, screening, pIC50 cells).

**Encoder count (corrected).** Encoders are independent per arm per seed id: 3 for arm 2 (T121 architecture) and 3 for arm 4 (C0 architecture), 6 stage-1 runs in total. Arm 4 is 150 C0 cells (encoder s feeds the 50 cells with cell seed s), not 450.

**Tests (local, `scripts/run_tests.sh`).** `test_qhts_pretrain.py` 11 passed. Existing suites re-run after the edits: `test_t121_screen_chain_run` 14, `test_t121_screen_stage` 5, `test_t121_chemeleon` 10, `test_t121_descriptor_arm` 14, `test_t121_production_cell` 12 passed. `test_t121_training_weights.py` errors at collection (required production weighting functions missing); the same error occurs with the three edits stashed, so it predates them and is unrelated. Local runs use accelerator cpu (MPS lacks deterministic scatter_reduce). No GPU or CoreHPC validation of the new path exists.

## 6. Local benchmark (2026-12-07, CPU, this Mac)

Measured on the real prepared set (verified by pinned SHA-256; hash in the supporting record), output discarded, not a scientific result. Script and output are in the session scratchpad (paths in the supporting record).

| Item | Measured |
|---|---|
| Compounds | 12,246 |
| One-time Butina validation split | 33.7 s (1,225 validation / 11,021 train) |
| Updated-T121 architecture (batch 16, 2.0 M parameters) | 2 epochs 59.7 s = 29.8 s/epoch; extrapolated 50 epochs 24.9 min per encoder |
| C0 architecture (batch 64, 319 K parameters) | 2 epochs 18.4 s = 9.2 s/epoch; 7.7 min per 50 epochs |

Not run on GPU: Apple MPS lacks a deterministic scatter_reduce, so local timing is CPU only.

### GPU timing (one-off Slurm batch, 2026-12-07; job logs stamped 2026-12-08 UTC)

Run under the approved one-off timing (D036 part "Benchmarking through Slurm batch and one-off D036 stage-1 timing"); no new decision. Evidence is the CoreHPC job output and `timing.json` (paths and hashes in the supporting record).

**First attempt (job 3471480, package `d036_timing_20261207`): failed, no timing.** The split step raised `ModuleNotFoundError: references` (st_rae imports `references.cyp_upstream.custom_scoring_functions`). The package builder followed imports only inside `cyp/scripts`, and the pre-submission local check never called `validation_split`, so that import was not exercised. No training occurred and no protected labels were read. Fix: `references/__init__.py`, `references/cyp_upstream/__init__.py` and `references/cyp_upstream/custom_scoring_functions.py` added to the package (21 files, `d036_timing_20261207_v2`). Verified locally from outside the repository with only the package on the path: the split step runs, and a 1-epoch CPU run of the full timing sequence passed (T121 33.1 s, C0 9.5 s per epoch on Mac CPU; smoke test, not a result).

**Second attempt (job 3475825): COMPLETED 0:0**, elapsed 00:01:05, node ggpu1-07, partition gpu, one NVIDIA L40S. Package hash check and the dataset-hash-checked load passed. Versions: torch 2.14.1+cu126, chemprop 2.3.1, lightning 2.6.6.

| Item | Measured (GPU) |
|---|---|
| Validation split (1,225 validation / 11,021 train) | 14.26 s |
| Updated-T121 architecture (batch 16, 2.0 M parameters), 3 epochs | prepare 1.07 s, fit 24.93 s, 8.31 s/epoch; extrapolated 50 epochs 415.6 s (6.9 min); val BCE 0.5149, 0.4538, 0.4310 |
| C0 architecture (batch 64, 319 K parameters), 3 epochs | prepare 0.99 s, fit 15.56 s, 5.19 s/epoch; extrapolated 50 epochs 259.4 s (4.3 min); val BCE 0.5167, 0.4394, 0.4239 |
| Job elapsed vs sum of measured parts | 65 s vs about 57 s (about 8 s startup and import overhead) |

Caveats: single run on one node; the per-epoch figure includes first-epoch CUDA warm-up, so the extrapolation is likely slightly conservative; the 50-epoch figures are arithmetic extrapolation, not measured over 50 epochs; the earlier assumed T121 GPU figure of about 7.8 s/epoch (scaled from the recorded screening stage) was close to the measured 8.31 s; this timing covers stage 1 only; a C0 cell time with the qHTS encoder was not measured. The validation BCE values are timing-run diagnostics, not scientific results.

Existing stages are unchanged: 450 arm-2 cells at the recorded cell-0 time of 147.6 s (about 22,137 s serial per 150 cells; previously 150-task arrays with `--time=00:30:00`); arm-4 is 150 C0 cells with per-cell time not yet measured here. Stage-1 encoder wall-time caps were decided afterward (section 7).

Data-prep check: the final guard assertions passed (no kept compound shares a connectivity block with any reference compound).

## 7. Open items and stopping point

- Stage-1 recipe: decided (approved 2026-12-07, D036 part "Stage-1 qHTS recipe"). It covers the Active/Inactive masked-BCE label definition (section 4), 50 epochs, epoch selection by lowest macro validation BCE, the cluster validation split (Butina 0.30, seed 20261001; 1,225 validation / 11,021 train), encoder-only unfrozen transfer, and 6 independent encoders. Config file SHA-256 `d2e966ccaa1bd26be67adbab7d9167aa4db2145c709dcdbc25e1eaf038af14cf`; dataset SHA-256 `50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce`.
- Stage-1 loss form: masked Active/Inactive BCE retained unchanged after a literature and tradeoff comparison against censored pAC50 regression and a joint loss (no direct literature found; adjacent evidence cited in D036 part "Stage-1 loss form and deferred censored-regression comparison arm", decided 2026-12-07).
- Deferred comparison arm (future implementation; no Future Implementations file exists in this repository, so it is recorded here and in D036): stage-1 censored regression on pAC50. Outside D036's four arms; not authorized to be built or run. Undecided: per-assay censoring cutoff (verify from raw PubChem records), loss form, potency-noise handling, pairing. A separate explicit decision entry is required before any implementation or run.
- GO decision: still pending; an explicit decision entry is required. Config status remains `proposed_not_frozen_until_GO`.
- Baseline pull: completed 2026-12-07 (section 3).
- Requested wall time: the measurement now exists (section 6, GPU timing: 8.31 s/epoch T121 and 5.19 s/epoch C0 for stage 1, job 3475825), obtained under the approved one-off Slurm batch timing (D036 part "Benchmarking through Slurm batch and one-off D036 stage-1 timing", decided 2026-12-07; 3 epochs per architecture, one L40S, 1-hour cap that was a cap and not an estimate). Requested wall time: decided 2026-12-07 as caps for the stage-1 encoder jobs, 20 minutes per updated-T121-architecture encoder job and 15 minutes per C0-architecture encoder job. Basis: job 3475825 extrapolated whole-job times of about 7.5 min (T121; 8.31 s/epoch over 50 epochs plus the 14 s split and about 8 s startup) and about 4.7 min (C0; 5.19 s/epoch), so the caps are about 2.7 times and 3.2 times the extrapolations. Scope: wall time for stage-1 encoder jobs only; it is not the GO and authorizes no run. Reason for the batch route: interactive GPU allocation on CoreHPC failed on 2026-12-07 (job 3470102 "Insane message length" / srun socket error; job 3470105 allocated on ggpu1-12, "Nodes ggpu1-12 are still not ready / Something is wrong with the boot of the nodes"; source: output from the CoreHPC login node). Stray-job check (squeue): jobs 3470102 and 3470105 are no longer in the queue (reported 2026-12-07); item closed. The timing does not authorize production encoders, the 600 cells or the GO. Whether the global working-rule wording on benchmarking through Slurm is amended is a separate pending item (an explicit decision entry is required); no instruction file was edited.
- Next step (decided 2026-12-07): time one C0 cell with the qHTS encoder, since the arm-4 cell time is not yet measured. The timing run needs the same kind of one-off Slurm timing approval as the stage-1 timing and a package, both still to be prepared; nothing is approved or submitted for it yet.
- No run launched; D036 standing gates apply.

## 8. Claim boundary

Nothing in this session is a result about pretraining. No qHTS-pretrained model exists, and no claim of improvement is supported or authorized (D036). The prepared dataset and code are inputs only.
