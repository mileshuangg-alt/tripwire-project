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

## Rejected comparison

CYP-002 C0 checkpoints, seeds 20261001 to 20261005: trained on the frozen 3,433-compound train split; about 82% of each development-matrix fold's held-out molecules were in their training set.
