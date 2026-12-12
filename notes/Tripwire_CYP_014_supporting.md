# Tripwire-CYP-014 Supporting Record

Supports `notes/Tripwire_CYP_014.md`. Date: 2026-12-11.

## TDC substrate files

Location: `cyp/data/tdc_cyp_substrate_carbonmangels_2026-12-11/` (also `PROVENANCE.txt`, `SHA256SUMS`). Source: Harvard Dataverse, dataset version id 501722, file version 1, lastUpdateTime 2025-08-27T12:05:20Z, ids via PyTDC 1.1.15 metadata. Served-file md5 equals server ETag.

| File | Dataverse file id | SHA-256 |
|---|---|---|
| `cyp2c9_substrate_carbonmangels.tab` | 4259584 | `a4b3d458cbca8cb74850464b15d5ab1f64787ea346cc38eedae29a388412f041` |
| `cyp2d6_substrate_carbonmangels.tab` | 4259578 | `6eab25986d9a65595140447940f46d134ffd6c7c3fca3f25b5aaabcc30aa57d5` |
| `cyp3a4_substrate_carbonmangels.tab` | 4259581 | `678341b7e40630a70b4e38b20e22dc73fbd8aff13fdd32cd7f6d702b62b5005e` |

## Ni et al. CYP1A2 files

Location: `cyp/data/ni2025_cyp1a2_substrate_figshare26630515_v4_2026-12-11/` (also `PROVENANCE.txt`, `SHA256SUMS`). Source: Figshare article 26630515 version 4 (published 2025-03-28; DOI 10.6084/m9.figshare.26630515.v4). Pinned 2026-12-11. The Figshare API reports no dataset license (null).

| File | Figshare file id | md5 (prefix) | SHA-256 |
|---|---|---|---|
| `CYP1A2_trainingset.csv` | 53278937 | 094c634c... (matches Figshare md5) | `dc6d38a18dbbe1336d97fa8301a02782357db14bca47ca8f788a434e3b3b6b67` |
| `CYP1A2_testingset.csv` | 53278934 | 898eeb74... (matches Figshare md5) | `bf0a753b445538c33b5c9cb618d117b956d8a8329b73335792cbbb5accefbac8` |

Cross-check: RDKit InChIKey matching on structures only; script `ni.py` in the session scratchpad (not in the repository, not hash-recorded). No TDI or other label files were read.

## D055 implementation files (written, uncommitted)

SHA-256 as reported 2026-12-11. Tests and the split have been run (below); timing and race have not.

| File | SHA-256 |
|---|---|
| `cyp/scripts/sub_data.py` | `f0af6408e42d389ff8eb7e54f68e87d31ec4d30e94fa89cbde6ec9c3c4481318` |
| `cyp/scripts/sub_head.py` | `43ed7859d1b615d858165aa5a18aad553ea68417c5691dd9fc444c89a117df0b` |
| `cyp/scripts/sub_run.py` | `fb88c54a6f13b3d998cdf20378043d6ec680285b8b85bd6c730fbb8bab701529` |
| `cyp/tests/test_substrate_pipeline.py` | `76110e979d07b50c8f15fa28413d4d271e18cf6ef9d53facb296c08f1f66c926` (current; earlier hash `2e1768268bdf131cc04e9007b106aaca8879b3da7ac3b62aff3af201f45f4b39`) |
| `cyp/artifacts/d055_substrate/substrate_config_v1.json` | `49da5abdf48ee2d9ac994d13ba17a5afeae620cf6891533d71e4d3d279d7410c` |

Test run against the earlier test-file hash (`2e1768...`): user-run `sh scripts/run_tests.sh cyp/tests/test_substrate_pipeline.py`, 21 passed, 1 failed in 4.99 s (output pasted in chat; no log file). Rerun against the edited test file (current hash above): all 22 tests passed (user-run, reported in chat, no log file).

## D055 split run outputs

Run: user-run `sub_run.py split` with `cyp/artifacts/d055_substrate/substrate_config_v1.json` (SHA-256 `49da5abdf48ee2d9ac994d13ba17a5afeae620cf6891533d71e4d3d279d7410c` as reported; see table above). Output directory: `analysis/cyp_014_substrate_split_20261211/` (also `split_report.md`, `split_report.json`, `dev_fold_support.csv`, `SHA256SUMS`). The files on disk were re-hashed and match `SHA256SUMS`.

| File | SHA-256 |
|---|---|
| `structures_dev.csv` | `aeea4a93cd13a565d45d3e4f310bb3fd6d66cc0c28da689bc95f67df2652ba23` |
| `structures_test.csv` | `c4ca4bf96ba5941be9c6967eb74df3c0a323601290e43d92a557e5fcd4021905` |
| `dev_fold_assignments.csv` | `1ef3e7e86d9201ed61ff834dc69e6128b16805be9f9bcd9145fac25047a29eb8` |
| `compounds.csv` | `0fb9728a1c439564ea1cc8e3afba34ece1f34f193ff04cb903bb511c35ffe3cc` |

## D055 one-member timing run (2026-12-11)

User-run, local interactive CPU, no Slurm; output pasted in chat and the file on disk checked: `analysis/cyp_014_substrate_race_timing_20261211_t1/substrate_timing_cell_000.json` (its per-member and extrapolated values match the pasted output). Command: `sub_run.py race --timing-only-cell 0`, host Miless-MacBook-Pro-10.local, batch size 256, reference tolerance 1e-5, `--lgbm-threads 1`, `--torch-threads 1`, `--requested-wall-seconds 7200`, LightGBM 4.7.0.

Input hashes matched: config `49da5abd...`, `structures_dev.csv` `aeea4a93...`, `dev_fold_assignments.csv` `1ef3e7e8...`, dataset `b8f79add...`, original split `4cea7193...`. `test_file_loaded` false. Encoder state SHA-256 `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, identical to the D038 timing runs for the same cell.

Code hashes re-checked on disk, unchanged: `sub_data.py` `f0af6408...`, `sub_head.py` `43ed7859...`, `sub_run.py` `fb88c54a...`, config `49da5abd...` (full values in the table above). Reused TDI code: `tdi_arms.py` `92c4ea09faefcbd643c3b65aeca3d30584dc37a782ae47fd550e9f5e7358d27a`, `tdi_head.py` `4c6ff75f52cd721b6389ad5c254088e7cb1e2fdc8e974326d4bf58dc50c7b4d4`, `tdi_run.py` `a79d09d628654ba734d666749a37b7982b7928bd61ecb67f5d344952c227aa6d`.

A first attempt with `--lgbm-threads 4` hung; its output directory was left behind and the completed run used a new directory name.

## D055 75-member development race outputs (2026-12-11)

User-run, CPU, host Miless-MacBook-Pro-10.local, `--lgbm-threads 1 --torch-threads 1`, LightGBM 4.7.0; output pasted in chat and the files on disk read. Directory: `analysis/cyp_014_substrate_race_20261211/`. `member_seconds_total` 1,350 s (timing run extrapolated 1,280 s). `test_file_loaded` false; all 75 members defined for every arm. Summary-file input hashes equal the logged ones (config `49da5abd...`, `structures_dev` `aeea4a93...`, folds `1ef3e7e8...`, dataset `b8f79add...`, original split `4cea7193...`); `script_sha256` `fb88c54a...` equals the logged `sub_run.py` hash.

| File | SHA-256 |
|---|---|
| `substrate_race_member_metrics.csv` | `3b888a24eedef18a580d90cbe7cadad9d161e6829f952ea6b1cff25415ded104` |
| `substrate_race_summary.json` | `09423180ebbedaab02b7c538ea7264b2cce79db6d8f559bd1e35675acff0b0c7` |
| `substrate_race_val_predictions.csv` | `7f324c5a0baab029be7119534a6115bdcdc6c76569dfe6d7dabe866849f833bb` |

File-to-hash mapping verified 2026-12-11 by `shasum` run on each of the three files by full name on disk; the mapping in the table is confirmed. An earlier message attributed `7f324c5a...` to the summary file; that attribution was wrong and is superseded by this verification.

## D055 frozen winners config (2026-12-11)

| File | SHA-256 |
|---|---|
| `cyp/artifacts/d055_substrate/substrate_winners_v1.json` | `58f037ee59f196656be67af7b671790008b20b7ba6bf9ac7803705157a8bd539` |

Written by the assistant and checked by script: the winners and the selection-biased mean AUPRC table in the file equal the race summary's selection block exactly. The file carries a race provenance block (race summary `09423180...`, member metrics `3b888a24...`, val predictions `7f324c5a...`, config `49da5abd...`, `sub_run.py` `fb88c54a...`) and arm A's selected L2 values (CYP1A2 10, CYP2C9 1000, CYP2D6 1000, CYP3A4 100), recorded as not winners. LightGBM parameters: binary objective, 300 estimators, learning rate 0.03, 15 leaves, max depth 4, min child samples 20, subsample 0.8 at every iteration, colsample 0.3, reg_lambda 5, deterministic, row-wise. The test table has not been read.

## D055 sealed test scoring outputs (2026-12-11)

User-run once: `sub_run.py test` with `--authorize-inference --authorize-test-scoring`, CPU, one LightGBM thread and one torch thread, output directory `analysis/cyp_014_substrate_test_20261211/`. Pre-run hash check given to the user: `sub_run.py` `fb88c54a...`, `sub_data.py` `f0af6408...`, `sub_head.py` `43ed7859...`, winners config `58f037ee...`. `substrate_test_summary.json` was read on disk and matches the pasted output: 75 members, winners CYP1A2 C, CYP2C9 B, CYP2D6 C, CYP3A4 C, `script_sha256` `fb88c54a...`, winners config `58f037ee...`, `structures_test` `c4ca4bf9...`, maximum reference-gate difference over the 75 members 1.20e-06 (tolerance 1e-5).

Output SHA-256 (`shasum` by full name):

| File | SHA-256 |
|---|---|
| `substrate_test_ensemble.csv` | `a6ab4361442f411d54f489df7401b831b9ae108e452907707f51fe04f5836f35` |
| `substrate_test_member_probs_CYP1A2.npy` | `9814b28b9ad2787fccf641197680a97d7a1dee24b1675620ea4845894a410b71` |
| `substrate_test_member_probs_CYP2C9.npy` | `7e46e596029ef27d9ff762e74e32dd191ab35ffed55a0b41602b91814cf01dac` |
| `substrate_test_member_probs_CYP2D6.npy` | `cac9edf52bd461f40f6e0467f4bcd8318d0b421caa436e0e7b06fde4327e2c27` |
| `substrate_test_member_probs_CYP3A4.npy` | `7409c9ff76b580ea4b01c65b908f90f9517e133ecc50176238a97d3ec2b41c27` |
| `substrate_test_summary.json` | `1c1bb08a3eacdcf0bef886b9106ad15d0cfddedf437267a1748d3b004000a6fd` |

## Cross-check provenance (TDC)

- Tooling: RDKit 2026.03.6 InChIKey matching; scripts `scratchpad/xcheck.py` and output `scratchpad/overlap_rows.csv` in the session scratchpad (not in the repository, not hash-recorded).
- Reference structure files used: `cyp-challenge-TRAIN_inhibition.csv` (pool, 4,905), `cyp-challenge-TEST-BLINDED.csv` (750 challenge structures), `pxr-challenge_TEST_BLINDED.csv` (513), partition `molecule_split_assignments.csv`.
- No TDI or other label files were read; the sealed TDI test file was not opened.
