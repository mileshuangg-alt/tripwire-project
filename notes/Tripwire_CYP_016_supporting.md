# Tripwire-CYP-016 Supporting Record

Supports `notes/Tripwire_CYP_016.md`. Dates: 2026-12-12 (data pin), 2026-12-13 (code, config, tests).

## Pinned data directory

Location: `cyp/data/tdc_ppbr_astrazeneca_2026-12-12/` (untracked). Source: Harvard Dataverse, dataset doi:10.7910/DVN/21LKWG, dataset version 501722, file id 6413140.

| File | SHA-256 |
|---|---|
| `ppbr_az.tab` | `54c9520f4b6e04419b18bab7335583c3865d86fc53db40f74c2cff1577c8ec1b` |
| `ppbr_az.headers` | `fbbcef93bfeb9a6c66946331e6f6ab7e2071e333da4296b515d2cb4adf0f034a` |
| `ppbr_az.dv_file.json` | `d73d47c29b0c522df13efefa94404bcc179b8222a98cd572b81379b6c8d393c9` |
| `PROVENANCE.txt` | `3316668b440dcc722b7fe4990b5459cf383d35d2bad34cae48895e42f178c0cc` |

`SHA256SUMS` lists the first three files. Served-file md5 of `ppbr_az.tab` `f3b700ea6b1f624fdbcf6a1c67937b00` equals the server ETag.

## Code, config and test files (D059, 2026-12-13; written, not executed, uncommitted)

An ast syntax check was run on these files. After the test-file correction below, the owner reported that the tests passed (32 tests; reported by the owner, output not seen). The no-model split run was then executed (see the split output section).

| File | SHA-256 |
|---|---|
| `cyp/scripts/ppb_data.py` | `3ab60f257de4e35a79cc9964ae2e7033ceb1eb4adef92ac895ecfe5c163b89b0` |
| `cyp/scripts/ppb_head.py` | `8020692a09c09b07fbd8d35656cb0922e94f65d754c27ea54e0981743d32e483` |
| `cyp/scripts/ppb_run.py` | `a56485e5285512db432547653969351dfac835c809d5dde7eefcf14bc8fe7f37` |
| `cyp/tests/test_ppb_pipeline.py` | `4cc96b545a24f3edd5d02ef125aac72083314d9561edb7a159003ef3d696375f` (current; supersedes `a9c2feef044e5c33fd973b6f1e45deb1c11b14764807992bb6f9f9d7dc8eecaa`, replaced because two expected values in the test file were arithmetic errors, a Spearman tie case and an ensemble-mean offset case; no code or config change) |
| `cyp/artifacts/d059_ppb/ppb_config_v1.json` | `e716574eabe40011ca7d217b21c6f9ab6ff34ec339d63a349614380d7d2def82` |

## Split run output (2026-12-13)

Directory: `analysis/cyp_016_ppb_split_20261213/` (untracked). Output hashes were verified by the assistant against the directory's `SHA256SUMS`.

Input hashes: config `e716574eabe40011ca7d217b21c6f9ab6ff34ec339d63a349614380d7d2def82`; inhibition pool `b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278`; source `54c9520f4b6e04419b18bab7335583c3865d86fc53db40f74c2cff1577c8ec1b`.

| Output file | SHA-256 |
|---|---|
| `structures_dev.csv` | `65a3bd1a3511446f73f1a747a86380a3f48e67b73fa26e775b70571a08df3e06` |
| `structures_test.csv` | `23ad1ef835a6cbdf3645264df0fe7ad45ab67e5530cb78e549ff7110bd57ec8d` |
| `dev_fold_assignments.csv` | `822ef56f4e4539a0e664ac95c3081cbd7185fbf011c0bb12d51616208db21538` |
| `compounds.csv` | `9f1b904442702a03564f2f333a0c2f7c4ae507444d1d30e0f641013497302a15` |
| `split_report.json` | `90b1f604ebbcf9ecf6c985f74d3accaa48573c21be36331303534f6bf333a221` |
| `dev_fold_support.csv` | `91a1516260c5edfbef7ec353fc35fa5746130ea2dcc9febdb8fce67d5c3365ff` |

## Race output (2026-12-13)

Directory: `analysis/cyp_016_ppb_race_20261213/` (untracked). Run by the owner under D059.

| Output file | SHA-256 |
|---|---|
| `ppb_race_summary.json` | `b9302603186938d745057da81ca73ad6b9db7af44f2bddbcb9e638ea42997daa` |
| `ppb_race_val_predictions.csv` | `e28f5a711157f2c06b4ff4825eefb11f6a295c60eb5088e163ac4348968e9f55` |
| `ppb_race_member_metrics.csv` | `b60c3d53e82955bf3318080c9cda56ca8bde1d500fef8c595470780e4f587134` |
| `ppb_race_bin_report.csv` | `e9f190e579f5e44945c50438cca0ea1fa130bde7f04dc29404b06eb1fbfee06a` |

## D060 files (written 2026-12-13; executed later 2026-12-13, see the main log section 9; uncommitted)

Only a syntax check was run; no test result exists.

| File | SHA-256 |
|---|---|
| `cyp/scripts/ppb_weighted.py` | `16877e27ca5e9be80b092d4d249673d73fb916a42f4d3cb5128e0de31cd950ad` |
| `cyp/tests/test_ppb_weighted.py` | `080b0ff172da534ce8918961ba957a6a531774cdb6991d8da91695e06f20ae35` |

Frozen files verified unchanged (hash prefixes as supplied): `ppb_run.py` a56485e5..., `ppb_data.py` 3ab60f25..., `ppb_head.py` 8020692a..., `ppb_config_v1.json` e716574e... (full hashes in the code, config and test table above).

## D060 weighted comparison output (2026-12-13)

Directory: `analysis/cyp_016_ppb_weighted_20261213/` (untracked). Run by the owner under D060; hashes as reported by the owner. `test_file_loaded` false.

| Output file | SHA-256 |
|---|---|
| `ppb_weighted_summary.json` | `5eefc2183b4e4ce441bd4246c10c291e6d5c5f3a070531c3447c3140a2d941c3` |
| `ppb_weighted_member_metrics.csv` | `28449e0da462a0f0b50db1a5a1a5387b57e1d322dcfac699356ab1c6b4751cee` |
| `ppb_weighted_val_predictions.csv` | `af7be90d5213637bf45083bbde85866fca5af8fd5859909bff416b217f85f6e1` |

Inputs (prefixes as reported): config `e716574e...` (full hash above); saved race predictions `e28f5a71...` (full hash in the race output table); script `ppb_weighted.py` `16877e27...` (full hash in the D060 files table).

Note: `analysis/cyp_016_ppb_weighted_timing_20261213_r2/` and `analysis/cyp_016_ppb_timing_20261213/` exist untracked; their contents and hashes were not supplied and are not recorded here. Previously missing: the timing JSON hash for `ppb_timing_20261213` and `ppb_weighted_timing_20261213_r2` was recovered 2026-12-14 (see "Timing-run and input hashes").

## D061 files and calibration output (2026-12-13)

| File | SHA-256 |
|---|---|
| `cyp/scripts/ppb_calibrated.py` | `b64add0237d535f274bcc21db0e13a776ff6c200f8a1256a7ca46c5b3603dbff` |
| `cyp/tests/test_ppb_calibrated.py` | `5110041535a47bd0dcf2246a48645a85eeda5820aeb402528ecbff7e41117b5a` (current; supersedes `7042270e...`, replaced because two hand-checked values sat on a floating-point 10x boundary; test error, module unchanged) |

Tests: 12 passed (reported by the owner, output not seen).

Output directory `analysis/cyp_016_ppb_calibrated_20261213/` (untracked). Run by the owner under D061; hashes as reported by the owner. Inputs matched the frozen hashes; `test_file_loaded` false.

| Output file | SHA-256 |
|---|---|
| `ppb_calibrated_summary.json` | `23e591d12f03e64fa20cbb3bb02615037c0ee56c7622d5327ed32f70ce80f166` |
| `ppb_calibrated_member_metrics.csv` | `9539d63843094bf4b351280ee9e3ab0771d3f34049736a94395936b204e20772` |
| `ppb_calibrated_val_predictions.csv` | `d5d29210f4ca41846079374cc8c3109788a3dfc2bf76ef934eaac09a626a1b3f` |
| `ppb_calibrated_inner_oof_predictions.csv` | `0d1a7f7872b991a520270926b850d300266b6648921e9c9de6d3b11ee6fe4b0b` |
| `ppb_calibrated_parameters.csv` | `196eab16c643f0907cf73664a31844fbd06b2ac1f932a0eb33c9e233c7e5e8ba` |

Note: `analysis/cyp_016_ppb_calibrated_timing_20261213/` exists untracked; its contents and hashes were not supplied and are not recorded here. Previously missing: the timing JSON hash was recovered 2026-12-14 (see "Timing-run and input hashes").

## Feasibility check: ChEMBL logD fetch (2026-12-13)

Source: ChEMBL web API (`https://www.ebi.ac.uk/chembl/api/data/`), assay CHEMBL3301363 (document CHEMBL3301361), activity endpoint, 4 pages of up to 1,000 records plus the assay record. Location: session scratchpad `az_logd_chembl` (not durable; not in the repository; not pinned). Read-only check; nothing fitted; no sealed file opened.

| File | SHA-256 |
|---|---|
| `assay.json` | `3cf1c3e46dc846392ddd2225a521dbf16ae6b0ba006cbe574e94ec9cbde8f590` |
| `act_0.json` | `00e62a2f745aa303985ae3d292771314da050565aab6bc6768817ea98b99fd7f` |
| `act_1000.json` | `a1e6188a34b5b7e6c3d3a435b42435d8c760db77f8d77062b6e623be8637ae24` |
| `act_2000.json` | `bceb507171223e40e18df0d179fe399fe226abbd63d87569ca2d4105c2824058` |
| `act_3000.json` | `a5fc21826b031460daccacf777ec9fc7e45bdfdd060bdcc5b4eb4c0cfb7e3a41` |
| `act_4000.json` | `dc3d735269b01a3a8c3758c55a20571d098648f8ef669b0499d3e385b668660e` |

## cpLogD v2.0 staging and offline smoke (2026-12-13)

Registry-metadata copies are in the session scratchpad (not durable): amd64 manifest sha256 `281338b9...` (full digest below); config json `f704937a2ef1edcb7d9684dbd95c1bb8c83e35e31bb9b152dfbf3974e77e0d00`. The archive `cplogd_v2_amd64_281338b9.tar` hash and the SIF size were reported by the owner as checked but were not supplied to this record.

| Item | Value |
|---|---|
| amd64 manifest digest | `sha256:281338b9b99dede22782bfdf72170680b6dcafc4669d1f508034bc93e0224a72` |
| `latest-full` index digest | `sha256:b4a88168b121ce7a784774fcbb7b8e8320dcc412ea66dd24c309e51113269de8` |
| Config digest (expected image ID) | `sha256:5e7f1ae9edb6db4f005d8537670867de0b4f8cd8c7ef1b149fd08b49ce845096` |
| Source revision | `03acd66d5519777170e0a896ff27f9f4afdb7d60` |
| `cplogd_v2_amd64_281338b9.sif` | `002e12094e068d38606df7bcf2b182dbb6e5aa02d00f911c1650a963aebd3232` |
| `/var/lib/jetty/model.jar` (209,668,452 bytes) | `476eb55b02a0399a0d5951169897f50f4cd1ef8e3c2da6bde595f1f738bd216e` |
| `http.ini` (one line, bound read-only) | `f582012706664f78f8463ed62f6521ca1f0ef0dbad7f9ae718ad9c8d0cf6b06f` |
| `smoke2.sbatch` (job 3612330) | `9d30631caa93de7ec65e3a930cd4fd98db4145b6712446d6dd0d5d103234dde1` |
| `smoke.sbatch` (job 3612313, superseded) | `5315b7992863ffff763a383ef4f9ba624f9a41ed7ce6e466aff342df4f531a6d` |

Location on CoreHPC: `/mnt/fac/CX900004_DS117/tripwire-project/cplogd_v2/` (archive, images, provenance, smoke). Run artifacts under `smoke/run_3612330` (SHA256SUMS, hash prefixes as supplied; full hashes are in that directory's SHA256SUMS, not in this checkout):

| File | SHA-256 prefix |
|---|---|
| `health.json` | `abbc7a99...` |
| `modelInfo.json` | `21da81f4...` |
| `openapi.json` | `16fb59e0...` |
| `predict_get_c080.json` | `164650ff...` |
| `predict_get_c090.json` | `b1993d81...` |
| `predict_post_c080.json` | `164650ff...` |
| `server.log` | `ba480a1d...` |
| `list_config.txt` | `0978097e...` |
| `list_config_host_line.txt` | `5ce9c95a...` |
| `listen_addrs.txt` | `9d528e5c...` |

Training data file sizes (repository): `training_set.csv.gz` 28,203,566 bytes; `validation_set.csv.gz` 1,739,373 bytes; `cx_logd.csv.gz` 30,594,530 bytes (not used).

## cpLogD development inference, overlap audit and benchmark (2026-12-13)

Dev-only; no sealed file read; nothing fitted.

Inference, CoreHPC job 3612379 (cpu node gcpu2-06, offline):

| Item | SHA-256 |
|---|---|
| `cplogd_infer.sbatch` | `c32f88700bb1502361ce3fc19177039260bc7479f6c93ddc10fd4a3e77dd03f8` |
| `dev_input.tsv` (1,288 rows, InChIKey and SMILES only) | `307df0094f210476d2a8d49cded5a7c47fed4d2985c17a2d44ddcf5abbad9012` |
| source `structures_dev.csv` | `65a3bd1a3511446f73f1a747a86380a3f48e67b73fa26e775b70571a08df3e06` |
| staged SIF (verified in job) | `002e12094e068d38606df7bcf2b182dbb6e5aa02d00f911c1650a963aebd3232` |
| `predictions.tsv` (local copy in `analysis/cyp_016_cplogd_infer_3612379/`, equals job SHA256SUMS) | `608171fc04a60e8aa039c3e98ec4c70ab2ca0685e364b4d36b9e0f873b7fbc29` |

Overlap audit and benchmark (`cyp/scripts/cplogd_bench.py`, SHA-256 `decf175210211dc953dda202b6980d2acdf714bf305af16f842c2c869b2a026b`):

| Item | SHA-256 |
|---|---|
| `training_set.csv.gz` (2,211,523 rows, 11 unparsed) | `79a0feaa568728c54dacf091c644f15dd514de0a0dc992f91d4284b17c46fc30` |
| `validation_set.csv.gz` (100,000 rows, 1 unparsed) | `20b2b821545215834d76c9d6cbd1993461a2a9f7820117ad7eb5f0d35d6c3ab5` |
| `analysis/cyp_016_cplogd_overlap_20261213/overlap_by_structure.csv` | `6b6870b90b57bb859b7edb80d1c1442fcc0b6e8e3d2cc421ee9e39aa151e72d9` |
| `analysis/cyp_016_cplogd_benchmark_20261213/` summary | `cc5c2fa838cb2dd35f6acd58692a0532880229ae8327b4541a667f9fdbbebcea` |
| `analysis/cyp_016_cplogd_benchmark_20261213/` matched csv | `2bde3d4913e422463dfb7ffe0840966efcbaece0378fcadb20eef5ab8c008e23` |
| benchmark config (the D059 config) | `e716574eabe40011ca7d217b21c6f9ab6ff34ec339d63a349614380d7d2def82` |

Other untracked directories (`analysis/cyp_016_cplogd_input_20261213/`, `cyp/data/az_logd_chembl3301363_2026-12-13/`, `cyp/data/cplogd_v2_training_2026-12-13/`, `cyp/scripts/cplogd_infer.sbatch`, `cyp/tests/test_cplogd_bench.py`) exist; their contents and hashes were not supplied and are not recorded here. Previously missing: hashes of `dev_input_manifest.json` and `test_cplogd_bench.py` were recovered 2026-12-14 (see "Timing-run and input hashes"); the two data-pin directories are in "Data pins recovered 2026-12-14".

## pkasolver v0.3 pin and pKa smoke test (2026-12-13)

Feasibility only; no PPB fitting, no sealed file read. Pin directory `cyp/data/pkasolver_v0_3_pin_2026-12-13/` (untracked; `PROVENANCE.txt` and `SHA256SUMS` in that folder; hashes of those files and of the freeze files were not supplied). Smoke test directories `analysis/cyp_016_pka_smoke_20261213/` (earlier attempts) and `analysis/cyp_016_pka_smoke_20261213_r2/` (final attempt), both untracked.

| Item | Value |
|---|---|
| Source | github.com/mayrf/pkasolver tag v0.3, commit `3ce0304fcedba64eccaafc35e7df49b8bc9d3ece` |
| Commit archive (99,449,232 bytes) SHA-256 | `0450ad0679ee267801a7e552baaa833606ef1a547cadfe0e16d7b48b2997bafe` |
| Package-tree digest | `a193ac6c57797f24b29e22e740eb69a1ea49b40cf2423e303bc60f2bdc1c28b0` |
| `cyp/scripts/pka_smoke.py` | `b6153ae4fbe5231647bc3c8cac7d98f6a596e3670368b0a6ad423806183a4d32` |
| `analysis/cyp_016_pka_smoke_20261213_r2/pka_smoke_report.json` | `5af85b6d40e02c831f6e738ff1e62641aa306e6cd357fa4c200a11c253085d6c` |

Environment: `/Users/mileshuang/pkasolver_env_20261213/venv` (outside the project lock; CPython 3.12.14, torch 2.14.1, torch_geometric 2.8.1, rdkit 2026.03.6, numpy 2.5.5, pandas 3.1.2; 54 packages). `cyp/tests/test_pka_smoke.py` exists untracked; its hash and any test result were not supplied and are not recorded here.

### Old-stack (x86_64) attempt and native-stack smoke (2026-12-13)

Environment `/Users/mileshuang/pkasolver_env_20261213_x86/` (outside the project lock): micromamba 2.10.0 osx-64 (archive SHA-256 `17b20c4271d65c030a5c86788f5ca86eb575187209f626edabdb8c6a875c6838`, from micro.mamba.pm, not checked against a published hash), CPython 3.10.22 at `.../mm/py310`; 36 pip-installed pins; first resolve (rdkit 2026.3.6) failed for lack of a macOS x86_64 wheel; re-resolve used rdkit 2025.9.3. The native-stack smoke was run with network available.

| File | SHA-256 |
|---|---|
| `reqs_r2.in` | `53960bbd765ca0117735ca708e581c7fe9ea482d03656a20da51dc440faa7f16` |
| `reqs_r2_resolved.txt` | `a7f86ae80d9d1656493d293648212c18ea39cc7f20e419ee7d6dfa824b58dffe` |
| `freeze_r2.txt` | `54f238baa8c0fdca99f411274a2644c191c5c44199c3bc7f7ad302c38c25ffe8` |
| `cyp/scripts/pka_smoke.py` (with `--native-stack`; supersedes `b6153ae4...`) | `14cc60e42a0922ddd56aaf9095b4dd26806ce099b3e53abe39992fa0e10a6ecb` |
| `cyp/tests/test_pka_smoke.py` (supersedes `0b316a03...`; 18 passed, 2 skipped) | `ad0dfeb845e84fb20f6c9bb8d6dccc23df2263bbbd3d1d5690e24f07c4fba45e` |
| `analysis/cyp_016_pka_smoke_20261213_native/pka_smoke_report.json` | `e46aa4544a31fe103d2e028cae1ae82a16125e54118ba09107c23409b10830f7` |

Versions imported: torch 1.12.1, torch_geometric 2.0.1, torch_scatter 2.1.0, torch_sparse 0.6.15, rdkit 2025.09.3, numpy 1.26.4. Gate time 3.13 s. Directory `analysis/cyp_016_pka_smoke_20261213_native/` is untracked.

## Novartis test-set pKa check (D062, 2026-12-13)

Folder `analysis/cyp_016_pka_novartis_timing_20261213/` (untracked; `--limit 5` timing run, user-run, output pasted). Previously missing: hashes of `novartis_rows.csv` and `pka_novartis_report.json` recovered 2026-12-14 (see "Timing-run and input hashes").

Full run: folder `analysis/cyp_016_pka_novartis_20261213/` (untracked; user-run, output pasted). Script SHA-256 recorded in the report matches the reviewed script. Stack native: torch 1.12.1, torch_geometric 2.0.1, rdkit 2025.9.3, numpy 1.26.4, x86_64 under Rosetta.

| Output | SHA-256 |
|---|---|
| `pka_novartis_report.json` | `80e3b2f719557e5fc1d2ea3a5e3b7deb7ba1077001bae657ee29ac155d837bbd` |
| `novartis_rows.csv` | `2852c7e6b57bac6224d445d5d9e5b6e03060d25a0b18b75522b2d7f4822741bf` |

| File | SHA-256 |
|---|---|
| `data/Baltruschat/novartis_cleaned_mono_unique_notraindata.sdf` (pinned source, 280 records) | `c927b64f8f5819c9515286384a23abf8d682a4aaba5796b14f310e10a22019d6` |
| `cyp/scripts/pka_novartis.py` | `4e90cc0cb89654a6b700b6a023e4b2da3ca7696d6f2b60ba460862a928386936` |
| `cyp/tests/test_pka_novartis.py` (11 passed, assistant-run) | `e0e83712bad6488ca4b25e8fbb6a4895c4ca760a8d2df9e1882cd21920ed10ad` |
| cpLogD v2.0 training file (overlap check, report-only) | `d03c831eb4e7234d514eee2ccfa62e80cb3b774410b18124c9f102cadcec8aea` |

`cyp/tests/test_pka_smoke.py` unchanged (18 passed, 2 skipped).

## pKa full-pipeline coverage script and timing check (2026-12-13)

| File | SHA-256 |
|---|---|
| `cyp/scripts/pka_coverage.py` | `9a648654d44bf1e2d4e123826c6a949ee0fa5351ef8d4f36b1a4773965bd5e92` |
| `cyp/tests/test_pka_coverage.py` (11 passed, assistant-run via `scripts/run_tests.sh`) | `75e1dd8cf9186c46c348a76398f712d95b51970b3ef5242bf189bd78259acfe3` |

Verified inputs: `dev_input.tsv` `307df0094f210476d2a8d49cded5a7c47fed4d2985c17a2d44ddcf5abbad9012`; `structures_dev.csv` `65a3bd1a3511446f73f1a747a86380a3f48e67b73fa26e775b70571a08df3e06`.

Timing run: folder `analysis/cyp_016_pka_coverage_timing_20261213/` (untracked; user-run, output pasted; native stack, 1 worker, `--limit 8`, network possible).

| Output | SHA-256 |
|---|---|
| report | `6b080b96308bacc100fb08ccccb0e072ce208b27ffc8cf9e2b60411d3cac6cfd` |
| rows jsonl | `ee14caf41bb5fe6761fcf706b40c72fd0b354c27bb27f61189f1877c2a284c8c` |

Full coverage run: folder `analysis/cyp_016_pka_coverage_20261213/` (untracked; user-run with explicit approval, output pasted; native stack, 4 workers, 300 s per-structure limit). Script SHA-256 recorded in the report matches the reviewed `pka_coverage.py` hash above.

| Output | SHA-256 |
|---|---|
| `pka_coverage_report.json` | `1a942577b60cf3498286906d687078d74fce9b13312055430ffeb97ae034ab12` |
| `pka_coverage_rows.jsonl` | `fe5fa50fa6a8a6395808f6e295ac12430750b074b4343c9abb1a5d7d70411c7a` |

## Pair-saving rerun and site audit (2026-12-13)

Updated code (supersedes the `pka_coverage.py` and test hashes above; `pair_record` added):

| File | SHA-256 |
|---|---|
| `cyp/scripts/pka_coverage.py` | `2583accf70b5cbbc579fcff4b643c9b81a32672207036fd0025e72fe996012b1` |
| `cyp/tests/test_pka_coverage.py` (12 passed, assistant-run) | `187d79b3e245b79a6760d64a65300607824eb649629a2ce183e31ea7eb4e2c86` |

Rerun folder `analysis/cyp_016_pka_coverage_pairs_20261213/` (untracked; user-run with explicit approval, output pasted; 4 workers, wall 1,032 s).

| Output | SHA-256 |
|---|---|
| report | `8f864a1034bf59b1b1b1a5951db8a4f8d230e8414f53982a7791a20fa05fb352` |
| rows | `253d7be21405bd086a422579fdfc311c2e718bb313263b65ab25587a9c6a541e` |

Audit (reads the rerun rows only; no model, fit or sealed access):

| File | SHA-256 |
|---|---|
| `cyp/scripts/pka_site_audit.py` | `3e5901b2ff03e9a907492d2da1bf13744acbd00855751dc734d610b4da12ef61` |
| `cyp/tests/test_pka_site_audit.py` (21 passed, assistant-run) | `4ca3012c62233eeb6402236b1cdb40078b1dda48ad47f3814e47c84380d14241` |
| `analysis/cyp_016_pka_site_audit_20261213/selected_sites.csv` | `40469a688169118a053d569d22738a8a0331007b50901665ff89d3430d6c678e` |
| `analysis/cyp_016_pka_site_audit_20261213/site_audit_summary.json` | `64aeb24c46980596b3fc190907f49678f7596f89d2f19f628110d8e1b3b93431` |
| `analysis/cyp_016_pka_site_audit_20261213/tail_26_selected_sites.md` | `0d3019c13b6107825630982e0118c7eba740ef3c44e4ac3ac20bda64b0644ccd` |

## D065 files (decision date 2026-12-13; recorded 2026-12-14; written at that time, timing check and full run performed 2026-12-14, see the main log section 14; uncommitted)

Hashes as supplied; not re-computed by the bookkeeper. Tests assistant-run via `scripts/run_tests.sh`: `test_ppb_logd.py` 16 passed, `test_ppb_weighted.py` 11 passed (outputs not seen by the bookkeeper).

| File | SHA-256 |
|---|---|
| `cyp/scripts/ppb_logd.py` | `fe67e6c9de861f8dd744e1979d344fd1285622bd1c18a96cc27eeb27fd12d942` |
| `cyp/tests/test_ppb_logd.py` | `936bc97019b645bc0ab63aa55e7b9911d160a0068a2286b2e7e6653077262972` |
| `analysis/cyp_016_cplogd_infer_3612379/predictions.tsv` (logD input) | `608171fc04a60e8aa039c3e98ec4c70ab2ca0685e364b4d36b9e0f873b7fbc29` |
| `analysis/cyp_016_ppb_race_20261213/ppb_race_val_predictions.csv` (control) | `e28f5a711157f2c06b4ff4825eefb11f6a295c60eb5088e163ac4348968e9f55` |

## D065 timing check and full run output (2026-12-14)

Both runs were executed by the owner on the local CPU (1 LightGBM thread); output was pasted and seen, files were not re-hashed by the bookkeeper. test_file_loaded false in both; no sealed file read.

Timing check (`analysis/cyp_016_ppb_logd_timing_20261214`): 6.18 s for cell 0, 464 s extrapolated for 75 members (straight multiple, not a guarantee); control passed (unweighted C refit versus saved race predictions, maximum absolute difference 5.0e-9, tolerance 1e-5); 1,288 logD values joined; all input hashes matched.

Full run (`analysis/cyp_016_ppb_logd_20261214`): script SHA-256 recorded in the summary matches the reviewed script (`fe67e6c9de861f8dd744e1979d344fd1285622bd1c18a96cc27eeb27fd12d942`); control maximum absolute refit difference 4.9996714546196586e-09; member seconds total 359.8.

| File | SHA-256 |
|---|---|
| `analysis/cyp_016_ppb_logd_20261214/ppb_logd_summary.json` | `ba93ff8727890767a2ad2f9865d76aad6349314d6a4a565f4f289ce6473a4329` |
| `analysis/cyp_016_ppb_logd_20261214/ppb_logd_member_metrics.csv` | `2ed3e8a5947c915867436e53176c5e14a61aec75b11973b74a78d5fdf8bf0575` |
| `analysis/cyp_016_ppb_logd_20261214/ppb_logd_val_predictions.csv` | `7f05d47071c74ec82cead712580227b137eb1b264d937406cf8e4260c066ee67` |

## D066 frozen artifact (2026-12-14)

Hash as supplied; not re-computed by the bookkeeper. Written by the assistant under D066; loads through `ppb_run.load_winners` (assistant-checked); no run executed. Contents: winner C, `arm_to_model`, LightGBM parameters from the D059 config, race and variant provenance hashes, the documented limitation.

| File | SHA-256 |
|---|---|
| `cyp/artifacts/d059_ppb/ppb_winners_v1.json` | `2fadd2773f529f22ba82d39a5171c6ced3dc38bae1ebffb35ada844b5ffbdb1b` |

## Sealed-test scoring output (2026-12-14)

Hashes as read on disk by the assistant and supplied; not re-computed by the bookkeeper. One run of `ppb_run.py test` with `--authorize-inference` and `--authorize-test-scoring` (CPU; one LightGBM thread, one torch thread), output folder `analysis/cyp_016_ppb_test_20261214`. 75 members. Every member passed the reference gate (tolerance 1e-5; within_tolerance true for all 75 as read by the assistant; the maximum member reference-gate difference is 1.2026e-06, within the 1e-5 tolerance, computed by the assistant from the member gates in `ppb_test_summary.json`).

| File | SHA-256 |
|---|---|
| `analysis/cyp_016_ppb_test_20261214/ppb_test_summary.json` | `431db0ddecc0dafd6c5c145e2f3a89385a10edeb8ee5a2062488873568acfa56` |
| `analysis/cyp_016_ppb_test_20261214/ppb_test_ensemble.csv` | `39ed4082a09b7877e71ab7cadc09abe6d30d3f4c0c48d054dd11fd461c6600b8` |
| `analysis/cyp_016_ppb_test_20261214/ppb_test_member_preds.npy` | `b2d1f8144896c94b2432c93a07251beccfc32448f19e3b8502020e4fb0d14b0f` |
| `cyp/scripts/ppb_run.py` (script used; matches the race script) | `a56485e5285512db432547653969351dfac835c809d5dde7eefcf14bc8fe7f37` |
| `cyp/artifacts/d059_ppb/ppb_winners_v1.json` (winners file) | `2fadd2773f529f22ba82d39a5171c6ced3dc38bae1ebffb35ada844b5ffbdb1b` |
| structures_test (sealed structures file, 326 rows) | `23ad1ef835a6cbdf3645264df0fe7ad45ab67e5530cb78e549ff7110bd57ec8d` |

## Data pins recovered 2026-12-14 (previously missing)

The entries above state that the contents and hashes of these directories were not supplied. Recovered 2026-12-14 by reading the `SHA256SUMS` and `PROVENANCE.txt` files in each directory in this checkout (hashes as listed in those files, not re-computed by the bookkeeper). Original event dates: files fetched 2026-12-13; the date each pin directory was written is UNKNOWN. All three directories are untracked.

`cyp/data/az_logd_chembl3301363_2026-12-13/` (AstraZeneca measured logD, ChEMBL assay CHEMBL3301363, document CHEMBL3301361). `PROVENANCE.txt` records: ChEMBL web API activity endpoint, limit 1000, offsets 0 to 4000 kept (offset 5000 returned zero records and is not kept); 4,200 activity records, all type LogD7.4, no units, qualifiers or validity comments; 4,103 distinct connectivity blocks; 81 blocks with more than one record, 3 with spread above 0.5; files copied verbatim from the session scratchpad, no parsing. The file hashes equal the original fetch hashes in the ChEMBL logD fetch section above.

| File | SHA-256 |
|---|---|
| `PROVENANCE.txt` | `a6d706b08532d1c01486428cbf26eeb728879cbc0e818364a41d3e7d272779f7` |
| `act_0.json` | `00e62a2f745aa303985ae3d292771314da050565aab6bc6768817ea98b99fd7f` |
| `act_1000.json` | `a1e6188a34b5b7e6c3d3a435b42435d8c760db77f8d77062b6e623be8637ae24` |
| `act_2000.json` | `bceb507171223e40e18df0d179fe399fe226abbd63d87569ca2d4105c2824058` |
| `act_3000.json` | `a5fc21826b031460daccacf777ec9fc7e45bdfdd060bdcc5b4eb4c0cfb7e3a41` |
| `act_4000.json` | `dc3d735269b01a3a8c3758c55a20571d098648f8ef669b0499d3e385b668660e` |
| `assay.json` | `3cf1c3e46dc846392ddd2225a521dbf16ae6b0ba006cbe574e94ec9cbde8f590` |

`cyp/data/cplogd_v2_training_2026-12-13/` (cpLogD v2.0 published training and validation sets, pulled 2026-12-13 for the overlap audit). `PROVENANCE.txt` records: source raw.githubusercontent.com `pharmbio/cplogd-v2.0` `train_and_evaluate_model/` (default branch main, last pushed 2024-02-05); sizes equal the GitHub contents API sizes; gzip-valid; HTTP headers kept beside each file; tab-separated `canonical_smiles` and `cx_logd`; 2,211,523 training and 100,000 validation records; not verified that the deployed `model.jar` was trained from exactly these files; no license or terms stated, used for an internal, non-commercial structure-overlap audit only, not redistributed.

| File | SHA-256 |
|---|---|
| `PROVENANCE.txt` | `d107005c89443250a914d6c5634a4e0ef3366e5350b2a1a129d2ec3db018b2f7` |
| `training_set.csv.gz` | `79a0feaa568728c54dacf091c644f15dd514de0a0dc992f91d4284b17c46fc30` |
| `training_set.csv.gz.headers` | `e2b394f6b06ba138efc99ebebc81fd66fc420a62d5a40111699f00487cbae0d0` |
| `validation_set.csv.gz` | `20b2b821545215834d76c9d6cbd1993461a2a9f7820117ad7eb5f0d35d6c3ab5` |
| `validation_set.csv.gz.headers` | `a3c7e7287d4a877ad8075b812b446f471a7d9157c3c8fafd5add08b5ea830691` |

`cyp/data/pkasolver_v0_3_pin_2026-12-13/` (pkasolver v0.3 pin; source and archive hashes are in the pkasolver pin section above).

| File | SHA-256 |
|---|---|
| `PROVENANCE.txt` | `4335d9267598719d579f2f4aaf9019d6aa53ed241f8c9252fc63147a10b1d1e0` |
| `archive_download_headers.txt` | `5b22a780389e6bb7c0ebb466ed64de4911513a60e357e405921e7163102dfd3a` |
| `freeze_deps.txt` | `a2698df29f27689f02175dcbe97ad5e320282317f7c374562d1056b2d4aeaa39` |
| `freeze_deps_with_pandas.txt` | `bf949fa259bdbc5c7f048aef3a64da9d9172f0d2ee7727615187638a6493fe7f` |
| `requirements_pinned_request.txt` | `385c10eab940454b7c3cc3a4c900e67ad2a1a477f6c19c177fa7d0c6d9f7ab12` |

The training-file hashes equal those already recorded in the overlap audit section above. The sealed-test output in `analysis/cyp_016_ppb_test_20261214/` was read for this audit: `ppb_test_summary.json` carries ensemble MAE 0.3554382007215662, Spearman 0.7793263445513026 and, excluding pool-overlap rows, MAE 0.3563970391850088, Spearman 0.778220260338156, matching section 17 of the main log.

## Timing-run and input hashes (previously missing; recovered 2026-12-14)

Several entries above state that the contents and hashes of timing folders and input files were not supplied. Recovered 2026-12-14: SHA-256 values computed by the assistant with `shasum` on the files in this checkout, supplied to the bookkeeper and not re-computed by it. Original event dates: files produced 2026-12-13, except the logD timing run, 2026-12-14. All paths are in this checkout; the analysis folders are untracked.

| File | SHA-256 |
|---|---|
| `analysis/cyp_016_ppb_timing_20261213/ppb_timing_cell_000.json` | `7d77127a7bde2516ed9422ee82a98af2b738c8b9d7e7f1c075bca261a3364044` |
| `analysis/cyp_016_ppb_weighted_timing_20261213_r2/ppb_weighted_timing_cell_000.json` | `76cc8ff7b08a9fab1cea59fec5213467b866995b045701a258c9dd7137b19ec1` |
| `analysis/cyp_016_ppb_calibrated_timing_20261213/ppb_calibrated_timing_cell_000.json` | `9f8ddbc92debb6cad642fc9aa1fd6af61b6f74a8ef2cf4cdb72b56212a553b04` |
| `analysis/cyp_016_ppb_logd_timing_20261214/ppb_logd_timing_cell_000.json` | `32b4b46476b4c031d71e087feffecc8be78d930569f05e054a88f6c6b6b58d9a` |
| `analysis/cyp_016_pka_novartis_timing_20261213/novartis_rows.csv` | `ae8255ba14b6b17904202c977bae01bb07cb3a441f88847a7af7e32881e24fb1` |
| `analysis/cyp_016_pka_novartis_timing_20261213/pka_novartis_report.json` | `493a4561924a6ec4ae16cccba59da41938413acd25b7bbb0ba1113eb62f8d4cf` |
| `analysis/cyp_016_cplogd_input_20261213/dev_input_manifest.json` | `4ed16bd2cba1734364b0faf34e61a06e9768e2dc1fdf4eba57976cf9caf08fe2` |
| `cyp/tests/test_cplogd_bench.py` | `797e8a08e907e1c8b4af835d63a46ef1d3542862e2362abc659c3e7a9ed113cb` |

Values supplied that were already recorded above and agree with the existing entries (no conflict; not duplicated): `analysis/cyp_016_pka_coverage_timing_20261213/pka_coverage_report.json` `6b080b96...` and `pka_coverage_rows.jsonl` `ee14caf4...` (pKa coverage timing table); `analysis/cyp_016_cplogd_input_20261213/dev_input.tsv` `307df009...`, `cyp/scripts/cplogd_infer.sbatch` `c32f8870...` (inference table) and `cyp/scripts/cplogd_bench.py` `decf1752...` (overlap audit and benchmark section). Full values are in those sections.

Not recovered by this entry: contents and hashes of the `analysis/cyp_016_ppb_logd_timing_20261214` files other than the cell JSON, and any other file in these folders not listed here.

## Unchanged files reused

Full hashes supplied 2026-12-13.

| File | SHA-256 |
|---|---|
| `cyp/scripts/sub_data.py` | `f0af6408e42d389ff8eb7e54f68e87d31ec4d30e94fa89cbde6ec9c3c4481318` |
| `cyp/scripts/sub_head.py` | `43ed7859d1b615d858165aa5a18aad553ea68417c5691dd9fc444c89a117df0b` |
| `cyp/scripts/sub_run.py` | `fb88c54a6f13b3d998cdf20378043d6ec680285b8b85bd6c730fbb8bab701529` |
| `cyp/scripts/tdi_arms.py` | `92c4ea09faefcbd643c3b65aeca3d30584dc37a782ae47fd550e9f5e7358d27a` |
| `cyp/scripts/tdi_data.py` | `3dc56d0ee4cfd28da194662d39134621e3dcfbe75df6d08fa54459fc72f098f6` |
| `cyp/scripts/tdi_run.py` | `a79d09d628654ba734d666749a37b7982b7928bd61ecb67f5d344952c227aa6d` |
