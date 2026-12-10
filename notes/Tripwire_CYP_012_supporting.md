# Tripwire-CYP-012 Supporting Record

Supports `notes/Tripwire_CYP_012.md`. Identifiers and hashes only.

## D036 evidence base (2026-12-07)

| Item | Value |
|---|---|
| D007 `FREEZE_RECORD.json` SHA-256 | 9c6b292b8ca58ae83057cda157a338c0954b18b6f9253f040b0ca7344d6a2a85 |
| Split manifests | `cyp/artifacts/cyp_007/split_manifests` |
| `C0_COMPARISON.json` SHA-256 (aggregates only) | 48bd619ebd42b30b0c8862f915b7696e2156e822f48e220789b1563eb46817a8 |

## C0 per-cell record (source: read-only CoreHPC check reported 2026-12-07)

Path: `/scratch/user/mhuang8/tripwire-d006/d006_bundle/cyp/artifacts/cyp_007/c0_full_matrix_v1/trials/trial_001/cells/cell_*/result.json`

- 150 unique (repetition, fold, cell seed) cells, 50 per seed; 150 `best.ckpt` present.
- Per-seed means: 20261101 0.716788301517629; 20261102 0.7193871343675028; 20261103 0.7181346872791637.
- O150 recomputed 0.7181033743880987; recorded 0.7181033743880986.

## Arm 1 frozen records

- r_s1: screening seed 20261101, selected epoch 16, O150 0.6769540372619428, local `t121_valinf_full_20261118/`.
- r_s2: screening seed 20261102, selected epoch 31. r_s3: screening seed 20261103, selected epoch 29. Per-cell files pulled 2026-12-07 (see below).

## Baseline pull (2026-12-07)

- Tarball `/scratch/user/mhuang8/tripwire_staging/d036_baseline_pull_20261207.tar.gz`: 1054 entries, 109,022 bytes, SHA-256 ac1f316383fef335d3f39862ea4479c2c28924778ba9065b7c5cc0127e70d97c, identical on CoreHPC and on the Mac after scp. No absolute or `..` member paths.
- Local extraction: `cyp/artifacts/d036_qhts/baseline_pull_20261207/`.
- Sources: `tripwire_staging/t121_d021_r_s2_cells_run` and `..._r_s3_cells_run` (result.json, COMPLETED.json, proposal.json, cell_plan.json); `tripwire-d006/d006_bundle/cyp/artifacts/cyp_007/c0_full_matrix_v1` (result.json, proposal.json, C0_EVALUATION_PLAN.json).
- Means over 150 cells: r_s2 0.668499; r_s3 0.669626; C0 0.718103.
- Individual `result.json` hashes not recorded or compared with prior records.
- Source: D021, `notes/Tripwire_CYP_008.md`.

## qHTS data preparation hashes (2026-12-07, local)

Bulk archive: `https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/0000001_0001000.zip`. Reference split file `cyp/artifacts/cyp_baseline/molecule_split_assignments.csv` SHA-256: 4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902.

| File | SHA-256 |
|---|---|
| `cyp/data/qhts_pretrain/raw_ftp/aid_410/410.csv.gz` | 984bcfa20dbbd5e547eb499d469b879d21971fda4b03d5fdbd862dbfe6965a2f |
| `.../aid_883/883.csv.gz` | fb48c07c1a70b47495d24c98acadf0623880ff1f935a3cb2079634513743035b |
| `.../aid_884/884.csv.gz` | 82c56b7a47932ef7613d056a4daeb7aa90bf0ebb6b5384d6244d92b05a20aba1 |
| `.../aid_891/891.csv.gz` | fc40eca77b97ea37963d28fa52591af25de13cb83f6a5362fda7f9128b5f5366 |
| `cyp/data/qhts_pretrain/raw/aid_410/aid_410.csv` (API copy, not used) | ed95bdef73c7dee1698f060499f677906ec798aec671cd8a7a3e33ea4ce668dd |
| `cyp/scripts/build_qhts_pretrain_set.py` | 972e502ec5e4e324b089f13b95e6a484b70b008b163e98ea8308acffadd37b7c |
| `cyp/tests/test_build_qhts_pretrain_set.py` | f3468d68ab7d4b22a72d6f82a0a4bd2789065b608e54ad07b6f599ff5c1f01ff |
| `prepared_v1/qhts_pretrain_v1.csv` | 50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce |
| `prepared_v1/dedup_overlaps_v1.csv` | 2714c60ac13c3f9ecf88fba9c15f6ee4582a3221f857638d45f249851fb90aec |
| `prepared_v1/dropped_records_v1.csv` | 20593c0a48d68232b58cf7780e70800b2b2a921e9bf333246a7baaa85e5a7d94 |
| `prepared_v1/dedup_report_v1.json` | 25ddd30e6bcc0c6c07afd19ef5d6d14f5238c1fe7c8755384fa140637d5a0894 |

`prepared_v1/SHA256SUMS.txt` is alongside the outputs.

## Stage-1 implementation hashes (2026-12-07, local; evidence is this checkout only)

| File | SHA-256 |
|---|---|
| `cyp/scripts/qhts_pretrain.py` | 00572708a110e1d9d48f643ddb50dbc68779f0544dc9bb05856225e8c6babb1c |
| `cyp/scripts/c0_qhts_cell.py` | ae1739bb8b33b65be23f29a01785bd229684e76cf7f012f799fdbb4281512a07 |
| `cyp/tests/test_qhts_pretrain.py` | 01623522d25593ccc61b7f8cb011fd669c789d1fa3de3879ce6613dcca2d3f04 |
| `cyp/artifacts/d036_qhts/qhts_pretrain_config.json` | d2e966ccaa1bd26be67adbab7d9167aa4db2145c709dcdbc25e1eaf038af14cf |

Config freeze at GO (2026-12-08): `cyp/artifacts/d036_qhts/qhts_pretrain_config.json` status `proposed_not_frozen_until_GO` to `frozen_at_GO_20261208`, nothing else changed; new SHA-256 e876718e4180e066d92832e44efc29688f36e5d013159b10d12713c94d0b1e40 (the table row above is the earlier proposed-file hash, d2e966ccaa1bd26be67adbab7d9167aa4db2145c709dcdbc25e1eaf038af14cf). Hash as reported; not re-verified by the bookkeeper.

Edited existing files:

| File | SHA-256 |
|---|---|
| `cyp/scripts/t121_weighted_training.py` | a456b1c3480126ac71c8f95bfe71e7cb7d7af1c7d41c8c29e6e3e793b0d51c0c |
| `cyp/scripts/t121_screen_stage.py` | 97d0941f044148549903f74b6cf0b31eaae65feef3a13f575e76f37f57ce403f |
| `cyp/scripts/t121_screen_chain_run.py` | 8a1553c217754a73f73d97d8060f028c2358b53e1627d37dae00d46a87b308ac |

Test results (local, `scripts/run_tests.sh`, accelerator cpu; MPS lacks deterministic scatter_reduce): `test_qhts_pretrain.py` 11 passed; existing suites re-run after the edits: `test_t121_screen_chain_run` 14, `test_t121_screen_stage` 5, `test_t121_chemeleon` 10, `test_t121_descriptor_arm` 14, `test_t121_production_cell` 12 passed; `test_build_qhts_pretrain_set.py` 4 passed. `test_t121_training_weights.py` errors at collection (required production weighting functions missing); the same error occurs with the three edits stashed, so it predates them and is unrelated.

Not verified: no GPU or CoreHPC validation of the new stage-1 or arm-2 and arm-4 hook path exists beyond the stage-1 timing job; per-cell baseline values were not compared with earlier records beyond the means; individual baseline `result.json` hashes were not compared with prior records.

Baseline pull details: r_s2 and r_s3 each have 150 `result.json`, 150 `COMPLETED.json`, 150 `cell_plan.json`, 150 distinct (repetition, fold, seed) keys, 50 per cell seed, config D007-T121, one `proposal.json` (trials/trial_121). C0 has 150 `result.json`, 150 distinct keys, 50 per seed, config C0. C0 `trial_001/proposal.json`: batch size 64, dropout 0.0, FFN hidden 300 and 1 layer, message hidden 300, depth 3, max_lr 0.001, warmup 2, final_lr_ratio 0.1, init_lr_ratio 0.1, role "D007 frozen C0 comparator"; the arm-4 runner requires config_name C0. r_s1 per-cell values are local (`analysis/cyp_009_error_diagnostic_20261124/full_150/cell_metrics.csv`, `t121_valinf_full_20261118/`).

Data-prep details: REST assay endpoint refused AIDs 883, 884 and 891 above 10,000 SIDs; bulk archive members fetched by HTTP range, zip CRC checked. RDKit 2026.03.6. Label status among kept compounds (active / inactive / conflict / inconclusive-only / not tested): 410 4012 / 3519 / 59 / 553 / 4856; 883 1194 / 6725 / 50 / 1205 / 3825; 884 3340 / 6807 / 25 / 2525 / 302; 891 1475 / 6167 / 60 / 1472 / 3825. Raw Active+Inactive records total 37,205 before merging duplicate structures, removing overlaps and conflicts. Raw records dropped for empty SMILES by assay (410 / 883 / 884 / 891): 24 / 24 / 40 / 24.

Local CPU benchmark (Mac, real prepared set, output discarded, not a scientific result): Butina validation split 33.7 s; updated-T121 architecture (batch 16, 2.0 M parameters) 2 epochs 59.7 s = 29.8 s/epoch, 24.9 min per 50 epochs; C0 architecture (batch 64, 319 K parameters) 2 epochs 18.4 s = 9.2 s/epoch, 7.7 min per 50 epochs.

Existing-stage timing context: 450 arm-2 cells at the recorded cell-0 time of 147.6 s (about 22,137 s serial per 150 cells; previously 150-task arrays with `--time=00:30:00`).

Implementation hook details: `t121_weighted_training.py` gains a `qhts_encoder` argument of `build_t121_screen_prefit_state`; `t121_screen_stage.py` passes it through; `t121_screen_chain_run.py` adds manifest key `qhts_encoder` with pinned roles `qhts_encoder` and `qhts_module`. Encoder count: 3 for arm 2 (T121 architecture) and 3 for arm 4 (C0 architecture), 6 stage-1 runs; an earlier count of 450 arm-4 cells was corrected to 150.

## Wall-time cap arithmetic and interactive-allocation failure (2026-12-07)

- Caps decided: 20 minutes per updated-T121-architecture encoder job, 15 minutes per C0-architecture encoder job (stage-1 encoder jobs only). Basis: job 3475825 extrapolated whole-job times of about 7.5 min (T121: 8.31 s/epoch over 50 epochs plus the 14 s split and about 8 s startup) and about 4.7 min (C0: 5.19 s/epoch), so the caps are about 2.7 and 3.2 times the extrapolations. The one-off timing job used a 1-hour cap that was a cap and not an estimate.
- Interactive GPU allocation failed on CoreHPC: job 3470102 "Insane message length" / srun socket error; job 3470105 allocated on ggpu1-12, "Nodes ggpu1-12 are still not ready / Something is wrong with the boot of the nodes". Source: output from the CoreHPC login node. Reason for the Slurm batch route.
- Stray-job check (squeue, reported 2026-12-07): jobs 3470102 and 3470105 are no longer in the queue; closed.
- First timing attempt, job 3471480: the package builder followed imports only inside `cyp/scripts`, and the pre-submission local check never called `validation_split`, so the `references.cyp_upstream.custom_scoring_functions` import (used by st_rae) was not exercised. Fix as above (v2 package).
- Job 3475825 detail: validation split 14.26 s; T121 prepare 1.07 s, fit 24.93 s; C0 prepare 0.99 s, fit 15.56 s.
- Timing caveats: per-epoch figures include first-epoch CUDA warm-up; 50-epoch figures are arithmetic extrapolations; earlier assumed T121 figure about 7.8 s/epoch versus measured 8.31 s. Job elapsed 65 s versus about 57 s of measured parts. Validation BCE (T121 0.5149, 0.4538, 0.4310; C0 0.5167, 0.4394, 0.4239) are diagnostics only.

## Executor check (reported 2026-12-07)

Both CoreHPC copies of `cyp007_cell_fit.py` in the d006 bundle have SHA-256 625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b, identical to the packaged executor.

## Local C0-cell timing job

Job 3476798 (one C0 cell with the qHTS encoder, cell 0: trial 1, repetition 1, fold 1, seed 20261101; one L40S): result received 2026-12-07 from CoreHPC job output and `timing_cell.json`.

- Output `/scratch/user/mhuang8/tripwire_staging/d036_cell_timing_20261207/out/timing_cell.json` SHA-256 e839cb150129291640f27b6a478dc15e0211a0c24df3940b47cfdb838598f7e2.
- Cell 74.2 s, 45 epochs (early stopped before the 50 maximum); stage-1 C0 timing encoder (3 epochs) 16.2 s plus 14.3 s split.
- Extrapolation: 150 arm-4 cells about 11,100 s (3.1 h); arm 2 reference 22,137 s per 150 cells at 147.6 s per cell. Per-task cap 30 min as in earlier 150-task arrays; not a new decision.
- Macro ST-RAE 0.7176 (frozen C0 cell 0: 0.6930); reference only, 3-epoch timing encoder.
- Executor hash match (625a64fa...) was reported earlier (see Executor check). Job elapsed time and package versions: not provided in this entry (UNKNOWN here). Package hash not recorded.

## Data-prep guard check

The final guard assertions of the preparation script passed: no kept compound shares an InChIKey connectivity block with any reference compound. Evidence: the preparation run on `prepared_v1/qhts_pretrain_v1.csv` (SHA-256 above).

## Local benchmark (2026-12-07, this Mac, CPU)

- Input: real prepared set `prepared_v1/qhts_pretrain_v1.csv`, verified against the pinned SHA-256 50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce. Output discarded; not a scientific result.
- Script: `/private/tmp/claude-501/s/711198186286/scratchpad/bench_stage1.py`; output: `/private/tmp/claude-501/s/711198186286/scratchpad/bench_stage1.out`. Scratchpad files are outside the repository and may be cleared.
- Local CPU measurements are listed above; GPU figures are in report section 6.

## GPU stage-1 timing (2026-12-07; job logs stamped 2026-12-08 UTC; evidence is CoreHPC output pasted into the session)

- Job 3471480 (package `d036_timing_20261207`): failed in the split step, `ModuleNotFoundError: references`; no training, no protected labels read. Fixed package: `d036_timing_20261207_v2`, 21 files (adds `references/__init__.py`, `references/cyp_upstream/__init__.py`, `references/cyp_upstream/custom_scoring_functions.py`). Local checks of the fixed package (split step; 1-epoch CPU run of the full sequence, T121 33.1 s, C0 9.5 s per epoch) were on the Mac, outside the repository, package only on the path; smoke test only.
- Job 3475825: COMPLETED 0:0, elapsed 00:01:05, node ggpu1-07, partition gpu, one NVIDIA L40S. Versions: torch 2.14.1+cu126, chemprop 2.3.1, lightning 2.6.6.
- Local package copy: `qualification/d036_timing_package_20261207_v2.tar.gz` (untracked). Hashes below are as reported from CoreHPC.

| Item | Value |
|---|---|
| Tarball (CoreHPC) SHA-256, 638,755 bytes | 14011a7940503a4e80d3fef3c449570328e4956228715a3f0522b2c84ff3bd14 |
| `timing.sbatch` SHA-256 | 6592fa60502ea8b0bee5b4e5697a9610868cbd7e8e398a2a5f2814126d13279e |
| Output `/scratch/user/mhuang8/tripwire_staging/d036_timing_20261207_v2/out/timing.json` SHA-256 | 2b369bf81272da7f2e5260a663d6f8bf8a2fa8c24de41df2f6c4d6036ba3d70a |

Local tarball hash not recorded here. GPU measurements are in report section 6; the 3-epoch detail (prepare 1.07 s and 0.99 s, fit 24.93 s and 15.56 s, split 14.26 s) is in the cap-arithmetic section below.

## Censored (Tobit) arm, phase A evidence (2026-12-08, local Mac, CPU; evidence is this checkout and in-session runs; no CoreHPC)

Summary in report section 8B.

| Item | Value |
|---|---|
| `prepared_v1/qhts_pretrain_v1.csv` SHA-256 (unchanged) | 50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce |
| `prepared_v2` dataset SHA-256 | 54d63e62765d302f64364358c21c44964984804d8b765f2b158dc5256d6a5caf |
| `prepared_v2` report SHA-256 | 310141fa0f07281d715c4662c49fb73cd6cd4f95fa93345b6e6e3084d3f4ee14 |
| Overlaps and dropped-records files | identical to v1 (same hashes as in the data-preparation table) |
| Frozen BCE config SHA-256 (unchanged) | e876718e4180e066d92832e44efc29688f36e5d013159b10d12713c94d0b1e40 |

Hashes as reported to the bookkeeper; not re-verified by the bookkeeper.

File hashes (computed in-session 2026-12-08 after the last edit of each file):

| File | SHA-256 |
|---|---|
| `cyp/scripts/build_qhts_pretrain_set.py` | 949a8df85a5c241f54a5fc3608e760c6a5c03f2d82e6ef6cd5b28df1e3698749 |
| `cyp/scripts/qhts_tobit.py` | 47774226182f548fa2121fcaa3ed03c2befacbda83ae3eb7e482db014c9243c0 |
| `cyp/tests/test_qhts_tobit.py` | 51d1998c76c0d09178c313a772a36ea67030776844c929832ea62eaf4a185a05 |
| `cyp/tests/test_build_qhts_pretrain_set.py` | ea1198db06186449f2d6854661b9b6cd3692e46a539ce027e6bb1d4c7b0292e4 |
| `cyp/artifacts/d036_qhts/qhts_censored_config.json` (draft) | 8fcdeb0ae84c086941051ad9a37a7c499de5f202625c09a9025570cfdbead85d |
| `qualification/d036_tobit_c0_stage1_20261208/stage1_tobit_production.py` | 56031299db7f38cd0524a15c98fa48397a3b0d84232937ee281edc9c77de38af |
| `qualification/d036_tobit_c0_stage1_20261208/stage1_tobit_c0.sbatch` | e616c5b1f40a093f43b0a91fb1652f2a596ab502cccffd28907e631a9353cdb5 |
| `qualification/d036_tobit_c0_stage1_20261208/build_package.py` | 3b23b45ccff5e86654bfaccf1ebfc6c88a550e52ffaf4cf6a6baad723bc2f33f |

Preserved phase A evidence in the repo, `qualification/d036_tobit_phaseA_20261208/`: `microfit_run.py` (SHA-256 95fd1a2d52a843e07cf4d9f67fbf982ffbd6bd80d85847bcdfc4e85fe484458e), `package_dry_run_driver.py` (be6154da7c09ce6f989bffa7d7f5ec72f176c88600f22b238ebf837256626dd8), `microfit_log.txt`, `microfit_time.txt`, `dry_run_package_SHA256SUMS.txt`, and `dedup_report_v2.json` (copy of the v2 report); hashes of the last four not provided.

Checks:
- v2 build: 12,246 rows; every v1 column byte-identical and in the same order on the real build; the canonical build matched an earlier scratchpad build byte for byte.
- Floors: every Inactive label has a floor (none masked): CYP1A2 3519, CYP2C9 6725, CYP3A4 6807, CYP2D6 6167. Four discrete levels (pAC50 about 4.243/4.244, 4.592, 4.942, 5.641); share at the 57 uM floor 54% / 43% / 63% / 53% (CYP1A2 / CYP2C9 / CYP3A4 / CYP2D6).
- PubChem descriptions read via REST description JSON (AIDs 410, 883, 884, 891); HTML pages returned a bot-check page. Result as in report section 8B.
- Tests (`scripts/run_tests.sh`): 11 + 9 + 4 + 5 + 10 = 39 passed.
- Micro-fit: 3 epochs BCE 22.9 s, Tobit 25.7 s (ratio 1.12); macro validation NLL 1.141, 0.956, 0.889; sigma about 1.04 to about 1.12 to 1.15. Extrapolation 4:44 x 1.12 is about 5.3 min vs 15-minute cap; not a GPU measurement.
- Package (22 files, `build_package.py`, `python -I`, Mac): stops on draft config, unlisted seed, tampered file, and "no CUDA device" with a frozen-marked dry-run copy; 2-epoch CPU run from the package alone reproduced validation NLL 1.1413, 0.9555; encoder file loads into the consuming model.
- Dedup context from the v2 report: 84 removed (internal test), 295 (train/validation); near neighbors (Tanimoto >= 0.70) among retained: 20 internal test, 3 challenge.
- Micro-fit script, log and timing, package dry-run driver, dry-run package SHA256SUMS and v2 report copy: preserved in `qualification/d036_tobit_phaseA_20261208/` (see above).

## Censored (Tobit) arm, phase B GO and reviewed package (2026-12-08)

Config freeze at GO: `cyp/artifacts/d036_qhts/qhts_censored_config.json` status `draft_pending_GO` to `frozen_at_GO_20261208`, only the status field changed; SHA-256 682effdf8952ec403ff6b54aa06b27a0aff0aa6cd64ba5e3b883c02cb0ee5b1f (draft 8fcdeb0ae84c086941051ad9a37a7c499de5f202625c09a9025570cfdbead85d). Frozen BCE config e876718e... and dataset v1 unchanged. Hashes as reported; not re-verified by the bookkeeper.

| Item | SHA-256 |
|---|---|
| Reviewed package `qualification/d036_tobit_c0_stage1_package_20261208.tar.gz` (22 files plus `SHA256SUMS.txt`; package sums verified locally) | 51756eeb3de2a163cb23154e513d448b2f4d43d5e898f4d186ac1a5a6ce2875e |
| In package: `qhts_tobit.py` | 47774226182f548fa2121fcaa3ed03c2befacbda83ae3eb7e482db014c9243c0 |
| In package: `stage1_tobit_production.py` | 56031299db7f38cd0524a15c98fa48397a3b0d84232937ee281edc9c77de38af |
| In package: prepared_v2 dataset | 54d63e62765d302f64364358c21c44964984804d8b765f2b158dc5256d6a5caf |
| In package: frozen config | 682effdf8952ec403ff6b54aa06b27a0aff0aa6cd64ba5e3b883c02cb0ee5b1f |
| `stage1_tobit_c0.sbatch` (not in the tarball; transferred separately) | e616c5b1f40a093f43b0a91fb1652f2a596ab502cccffd28907e631a9353cdb5 |

Checks before the GO (local Mac): 39 D036-related tests passed again after the freeze; the production script run from the real frozen package outside the repo under `python -I` passes the package-hash, config-status, derived-from and seed checks and stops at "no CUDA device" as intended. Not verified: the GPU path on CoreHPC.

## Censored (Tobit) arm, C0 stage-1 encoder results and cell package (2026-12-08; evidence is CoreHPC output as reported)

Array 3498333, run root `d036_tobit_stage1_20261208`; package 51756eeb... and sbatch e616c5b1... verified on CoreHPC before submission (PACKAGE_OK). Summary in report section 8B.

| Seed | Encoder `qhts_encoder.pt` SHA-256 (stage-record line equals `sha256sum` of the file) |
|---|---|
| 20261101 | 74cb9720bf2b4e0695ffce2d90c013c3a7f3ed0e7bca022fe783090988d6864f |
| 20261102 | 6876abfe32cdebdc0428a4079a6f7195f144bc524ed08da31baaf913e9966a6d |
| 20261103 | 3edfe7443df0be47df4078eaa49481027b4b7366a989c927d71a7c36a23909e1 |

Elapsed 4:44, 4:43, 4:41; fit 257.8 to 261.0 s plus about 15.6 s preparation.

Prepared, not yet transferred or submitted:

| Item | SHA-256 |
|---|---|
| `qualification/d036_tobit_c0_cells_package_20261208.tar.gz` (25 files) | 1243700593d33d347a99fd14ad0f5b67c4abdd0b522eaf7a47b5e989792f30a8 |
| `c0_tobit_cells.slurm` (run root `c0_d036_tobit_cells_run`, 30-minute cap, array 0-149) | 2c95dc81e59d179287ef2a338c636a07ab8c94e6433feee208e18d23b27c4ecc |
| `encoders.json` | 766cbb442bbb1d00fadf18f8aa5235c4fc73c943cdb4985bbfca5fc2db0aa378 |
| `qhts_pretrain.py` | 00572708... (matches the stage-1 implementation record) |
| `c0_qhts_cell.py` | e138327a... (reported byte-identical to the arm-4 cell package's) |
| `cyp007_cell_fit.py` | 625a64fa... (matches the executor check) |

Resolved (checked 2026-12-08): the stage-1 implementation table above records `cyp/scripts/c0_qhts_cell.py` as ae1739bb8b33... (2026-12-07); the file was edited after that record. The current repo file is e138327af5c5ab10ba40e224e23238185f663b94ade1f1b2e89cb369dd407eca, identical to the copies in the arm-4 cell package (`qualification/d036_c0_cells_20261208/package`, built 2026-12-08) and the Tobit cell package. Content of the edit: unknown (the file's first commit, de86609, came after the edit, so git holds no earlier version).

## Censored (Tobit) arm, C0 cells (2026-12-08; evidence is CoreHPC output as pasted in-session)

- Jobs: 3500303 (cell 0 gate, COMPLETED 0:0, 1:22 elapsed, macro ST-RAE 0.6979) and 3500997 (cells 1 to 149); run root `c0_d036_tobit_cells_run`; cell package SHA-256 1243700593d33d347a99fd14ad0f5b67c4abdd0b522eaf7a47b5e989792f30a8.
- Final check: 150 `result.json` and `provenance.json` read; three encoder groups, cell seed = encoder seed, 50 cells each (20261101: 74cb9720...; 20261102: 6876abfe...; 20261103: 3edfe744...).
- Slurm state (reported output): job 3500303 COMPLETED 0:0 x1; job 3500997 COMPLETED 0:0 x149; 150 of 150 tasks COMPLETED 0:0, no failures.
- File counts under `c0_d036_tobit_cells_run` (reported output): COMPLETED.json 150, INCOMPLETE.json 0, STARTED.json 150, `fit/best.ckpt` 150; all 150 `result.json` and `provenance.json` files read successfully.
- Per-cell tables `analysis/d036_dev_matrix_cell_tables_20261208/` (`arm2_s1.csv`, `arm2_s2.csv`, `arm2_s3.csv`, `arm4.csv`, `tobit_c0.csv`) SHA-256 (computed in-session just after the files were written): `arm2_s1.csv` 3273b867f185da7a5881ae5e0bd630e31a34abf23047538456213aac91c0f6fa; `arm2_s2.csv` c90a62d6e8184b28e9d414f464295661dcba73252de84604dd9071794da1baab; `arm2_s3.csv` 962ccd7a1513c965d2195aac0409a276d5be7f48d16fab9d04b1b000cc8cc4ee; `arm4.csv` 60dd5ae1d7e7181364b2ba4ffa10650106254e558b232056cb0db729525d5d50; `tobit_c0.csv` 818de0e17d3c063eed1dc64e6c76e3d0a9fabdbaf766a698057c2ea78e8f062e. The analysis was run in-session and is not saved as a script.

## Censored (Tobit) arm, updated-T121 stage local preparation (2026-12-08; local Mac, CPU; evidence is this checkout and in-session runs; nothing transferred)

Summary in report section 8B. Hashes as reported; not re-verified by the bookkeeper.

| File | SHA-256 |
|---|---|
| `cyp/scripts/t121_d036_layout.py` (with `--variant`) | b2f4f2e58792a5117c51a4d6e9a729ffe5aa5ab8c8e6c75081e0a2c8e483a204 |
| `cyp/tests/test_t121_d036_layout.py` (8 tests) | 57358eb41e930e6b9aac54740b7f1c1fa63e42ad90bcabe516a1a0368bf4dc8f |
| `cyp/tests/test_qhts_tobit.py` (12 tests, current file) | cd122caff21baa89dee80e33fe24361b3464a82d3775ce0d780b3beb44c61cc3 (the earlier 10-test version, 51d1998c..., is superseded for the current file and kept only as the earlier version) |
| `qualification/d036_tobit_t121_stage1_20261208/stage1_tobit_t121_production.py` | e3993155b8385827d39cf31c0889a9a6f2567244851f6ca8c85f8456afb717b9 |
| `.../stage1_tobit_t121.sbatch` | 316e06660202292533fdde909f821ea86a0aadf6efcf37fbb3d8a922077951a2 |
| `.../build_package.py` | ced5ceaf72a765b142dd62396db21221fe0ea4c361070f9a10bd7e6ee9f5529a |
| `qualification/d036_tobit_t121_stage1_package_20261208.tar.gz` (23 files plus `SHA256SUMS.txt`) | 5b6aa659496ade62946f127954a29f1410840e2458042435de370dcd2667efb7 |
| In package: `qhts_tobit.py` | 47774226... |
| In package: frozen censored config | 682effdf... |
| In package: dataset v2 | 54d63e62... |
| In package: `inputs/trial_121_proposal.json` (the T121 proposal already recorded in the project) | 71f4cad969981cbe60a0b5eccc904089ffe8b9b029d023cda6678661fe27dbe6 |

The hash 47774226... for `qhts_tobit.py` equals the value recorded in the phase A and phase B entries.

Preserved evidence, `qualification/d036_tobit_t121_prep_20261208/`: `microfit_t121_run.py` aaf2d7e7c6153d7e2425ee0e97d9847a5a0a1863e333d39907f78e1dd9d4b67a; `package_dry_run_driver_t121.py` afea729600ce0d0602719aed86444074815b442c77d32799313adfe80229d687; `microfit_t121_log.txt` af5688490dca15d56e795359fd3e82867cbc968306f2e02929e198f6a6ea81bc.

Checks: 44 tests passed (test_qhts_pretrain 11, test_build_qhts_pretrain_set 9, test_c0_qhts_plan_cells 4, test_t121_d036_layout 8, test_qhts_tobit 12); micro-fit BCE 77.8 s vs Tobit 78.0 s (ratio 1.001), Tobit validation NLL 1.2599, 0.9920, 0.8767; package dry run stops on bad seed, tampered proposal and "no CUDA device"; 2-epoch CPU package run reproduced 1.2599, 0.9920; deployed package `qhts_pretrain.py` pin 00572708a110e1d9d48f643ddb50dbc68779f0544dc9bb05856225e8c6babb1c matches the repo. Not verified: T121 Tobit GPU path; `sha256sum -c` of the deployed T121 package on CoreHPC (result not reported); screening manifests and cell environments.

## Censored (Tobit) arm, updated-T121 stage-1 encoder results and prepared manifests (2026-12-08; evidence is CoreHPC output as reported)

Array 3509216, run root `d036_tobit_t121_stage1_20261208`; package tarball 5b6aa659496ade62946f127954a29f1410840e2458042435de370dcd2667efb7 and sbatch 316e06660202292533fdde909f821ea86a0aadf6efcf37fbb3d8a922077951a2 (submission reported; pre-submission hash lines not seen). Summary in report section 8B.

| Seed | Encoder `qhts_encoder.pt` SHA-256 (stage-record line equals `sha256sum` of the file) |
|---|---|
| 20261101 | b5b2349fe8028f426b2f0640779328c2d5a0474de8ff9f7af54a832f2567fa3c |
| 20261102 | 1a4206ef0c1da390b2e0bda3d91726ceeef038a2ba1a7026eaf13126f0cd1012 |
| 20261103 | d91d1595024b1ae64b0d6fee7fb307c7d35d8f598e30bbe1606d3818d69f6610 |

Elapsed 7:07, 7:11, 7:10; fit 403.7, 406.6, 404.6 s plus about 15.7 s preparation.

Prepared locally, not yet transferred or submitted (`d036_launch/manifests_tobit/`; existing smoke evidence result SHA-256 9d8ef861b0656912f04a5a61d48dc072b161616b0faf7f624987200458d40734):

| File | SHA-256 |
|---|---|
| `screen_manifest_t121_d036_tobit_s1.json` | d68914f2f6dca70969aa2e7b47c9e8df302215bbca184a24f46b131a81f4e432 |
| `screen_manifest_t121_d036_tobit_s2.json` | c1515ca1247f1d78e1148752aad6961aacfb3ee5412ca827874e905f3321affd |
| `screen_manifest_t121_d036_tobit_s3.json` | a7e23353efe99f3190e755177713dfa5520ca11991d5b90841450dd3cc322e21 |
| `cells_env_t121_d036_tobit_s1.json` | d242e25c0a882e03b6c24ff501014a578ceb024a4eb3f7e6301b41f920a57c2c |
| `cells_env_t121_d036_tobit_s2.json` | 440972abde42287520e9c91748692a81ff1efaf77dcb08fac51f2b374d529dad |
| `cells_env_t121_d036_tobit_s3.json` | 6710d7b8cff1872c8767df9e87cc4d247ce80e5505fb14629772c91d7304dfc3 |
| `d036_launch/manifests_tobit_d036.tar.gz` | 0fda3979c944be6739a579058a353845aefa950c70cecebbfe57aea8c60ab4c3 |

Not verified: `sha256sum -c` of the deployed T121 package on CoreHPC (requested, result not reported); the screening runs; the cells.

## Censored (Tobit) arm, updated-T121 screening, cells and tables (2026-12-08/09; evidence is CoreHPC output as reported, tables transferred)

Summary in report section 8B.

| Item | Value |
|---|---|
| Screening jobs 3512333 / 3512334 / 3512335 | COMPLETED 0:0, 4:10 / 4:09 / 4:06; selected epochs 11 / 12 / 13 |
| `selected_screen_record.json` SHA-256, s1 | f8b87264875209b37f375bda394d1e906f7decbb9aa0399610c886a9ff42a1f0 |
| s2 | 282b1b9aec4757997d3e19e6493b5d79f841ab2bbacbbd3c68b3f44cc42fe976 |
| s3 | bc444d3a6ad1881d552e10576aa7bbe3dfaa42cc222039c8ea5a392cf3f232ca |
| Screen checkpoint SHA-256 prefixes (s1 / s2 / s3) | 8ed4a408... / 4c4e9f22... / cfb7ff48... (full values not provided) |
| `d036_launch/cells_env_tobit/` tarball `cells_env_tobit_d036.tar.gz` | ec8e0ec608b8a778a136df686b9ddbe98c29dacf268d10683b5960bbe0340f8c |
| `.sh` files (three) | 100dc544bf9f31e50b9c30fd6f0518bd7727fe3b93bd2adeed01ea4cf9c83925; ec46928222da89882a195988259f5c50c03d2e130c60a2db05faca00df5ddee1; e18108b3b815207ded368bfa9a4ec27fb5fed8fd905c238e104571f8581396ee (replicate order not stated) |
| Cell 0 gate, job 3512381 | COMPLETED 0:0, 2:01; macro ST-RAE 0.6536157, 38 epochs; screen checkpoint hash equal to the s1 selection record; encoder hash not separately checked |
| Cell arrays | 3512390 (s1 cells 1-149), 3512391 (s2 0-149), 3512392 (s3 0-149); per replicate COMPLETED/INCOMPLETE/STARTED/`best.ckpt` = 150/0/150/150; no non-COMPLETED sacct rows |
| `tobit_t121_tables.tar.gz` | 5526557430f9d8d41105a5d596fcaf9fb0ab26392a9cb15a70c5d41475c04390 (verified equal after transfer) |
| `tobit_t121_tables/` CSV s1 | a34aafccb395eb916cabec9c2b4bf2510ae497d3471aa97433b09b0bd9470fea |
| CSV s2 | b2872d0dd4650103d0abb74e096c7f985c087327232de1cb83fd96f2a6c0b890 |
| CSV s3 | baa5340060299fa5300ec65247e77d5315886a53d384c7aa31aecb2d7e58f3a5 |

Not seen: the pre-submission step-2 hash output (tarball, `.sh`, DEPLOYED_PACKAGE_OK) and the planner output. Hashes as reported; not re-verified by the bookkeeper. The analysis was in-session and is not saved as a script.

## Rejected comparison

CYP-002 C0 checkpoints, seeds 20261001 to 20261005: trained on the frozen 3,433-compound train split; about 82% of each development-matrix fold's held-out molecules were in their training set.
