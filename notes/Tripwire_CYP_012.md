# Tripwire-CYP-012 Session Log

**Date:** 2026-12-07 (opened)  
**Branch:** `cyp-012-qhts-pretrain` (off `main`)  
**Archive:** `notes/archive/Tripwire_CYP_012_archive_20261207.md` (pre-condensation version; its section numbers 1 to 8 are not referenced by `notes/Decisions.md`).  
**Supporting record:** `notes/Tripwire_CYP_012_supporting.md` (hashes, failed attempts, versions, verification scope).  
**Status:** Open. GO given 2026-12-08 (D036 part "GO and production plan"); phase 1 (production package build) in progress; no production job launched yet.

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
- Censored pAC50 regression arm: deferred, outside D036, not authorized to build or run; a separate explicit decision entry is required.
- GO and production plan approved 2026-12-08 (D036 part "GO and production plan"): config frozen (status `frozen_at_GO_20261208`, SHA-256 `e876718e4180e066d92832e44efc29688f36e5d013159b10d12713c94d0b1e40`); six phases (build, 6 encoders, 3 screening runs, 450 arm-2 cells, 150 arm-4 cells, local paired analysis), each launched only after the prior phase is reported and checked; failed cells are adjudicated, not retried blindly. Test/challenge scoring, recipe or arm changes and the censored arm remain unauthorized.
- Open: unit of the cluster-bootstrap CI (to be taken from the existing project definition; an explicit decision entry is required before analysis) and the global Slurm-benchmarking working-rule wording (an explicit decision entry is required). No instruction file edited.

## 8. Claim boundary

Nothing in this session is a result about pretraining. No qHTS-pretrained model exists, and no claim of improvement is supported or authorized (D036). The prepared dataset and code are inputs only. No production run has been launched as of 2026-12-08 (phase 1 build in progress).
