# Tripwire-CYP-015 Supporting Record

Supports `notes/Tripwire_CYP_015.md`. Date: 2026-12-11.

## TDC Pgp_Broccatelli files

Location: `cyp/data/tdc_pgp_broccatelli_2026-12-11/` (also `SHA256SUMS`). Source: Harvard Dataverse, dataset doi:10.7910/DVN/21LKWG, dataset version id 501722, file version 1, Last-Modified 2026-02-15T20:09:12Z. File id 4259597 located through the Dataverse search API (read-only metadata query); PyTDC is not installed in the project environment. Served-file md5 `6915ccf0b5d6b9c8fe4d98cb5759a88a` equals the server ETag; the md5 in `pgp_broccatelli.dv_file.json` (`7aa092eeaa58652b412bdb31845bfacc`) is of the original CSV.

| File | SHA-256 |
|---|---|
| `pgp_broccatelli.tab` | `4fddc785a4f7109a92c60781fad9070a3917309cac5a78ac8e37bba17c54c9c0` |
| `pgp_broccatelli.headers` | `8ed794c7859ef965f33e4b3cb0bcc68a77b77b7b9ef441bab88da28263361081` |
| `pgp_broccatelli.dv_file.json` | `a0607abec5610605ed19e2e6d93ce9244fbf872bb17f37af3e9c52aabc32b454` |
| `PROVENANCE.txt` | `c8eda4e72cf93ef357673068a3ceea0e6238cce23b40e1d73a7883e897b41f9f` |

## Structure-only cross-check (2026-12-11, D056)

Script `scratchpad/pgp_xcheck.py` (not in the repository), run with the project .venv and RDKit. SHA-256 `dcbfdabf2ff6d1c9183fd7940edbe9fb1370cf84286a84c8762f43721cd1baab`. Output summary: scratchpad `pgp_xcheck_summary.json`. Only SMILES columns read; no TDI test label file opened (D039); the TDI file used is the training file.

Matches of the 1,219 raw P-gp rows (7 same-label duplicates not collapsed). Columns: exact SMILES / canonical SMILES / full InChIKey / connectivity block (first 14 characters); positives are P-gp label 1 among connectivity matches.

| Reference (rows) | Exact | Canonical | Full InChIKey | Connectivity | Positive |
|---|---|---|---|---|---|
| Inhibition pool (4,905) | 2 | 48 | 48 | 82 | 36 |
| Challenge, blinded (750) | 0 | 0 | 0 | 0 | 0 |
| TDI training (6,145) | 2 | 56 | 56 | 91 | 37 |
| PXR TRAIN (4,139) | 1 | 33 | 33 | 54 | 25 |
| PXR counter-assay (2,859) | 1 | 24 | 24 | 44 | 23 |
| PXR single-concentration (21,003) | 10 | 106 | 110 | 200 | 50 |
| PXR htchem (456) | 0 | 0 | 0 | 0 | 0 |
| PXR 96 semi-pure (96) | 0 | 0 | 0 | 0 | 0 |
| PXR TEST_BLINDED (513) | 0 | 0 | 0 | 0 | 0 |
| Substrate CYP2C9 (669) | 112 | 112 | 115 | 185 | 70 |
| Substrate CYP2D6 (667) | 111 | 111 | 114 | 182 | 67 |
| Substrate CYP3A4 (670) | 113 | 113 | 116 | 185 | 70 |
| CYP1A2 Ni train (1,996; 48 unparseable) | 79 | 79 | 79 | 164 | 56 |
| CYP1A2 Ni test (345; 13 unparseable) | 10 | 10 | 11 | 21 | 8 |
| 15-drug panel (isomeric SMILES) | 0 | 3 | 3 | 6 | not reported |

Panel source: `analysis/gui_panel_identity_20261126/panel_identity_reviewed.csv`. Panel drugs found in the P-gp data by connectivity block, with P-gp label: fluvoxamine 0, fluoxetine 1, verapamil 1, fluconazole 0, carbamazepine 0, phenytoin 0. Not found: paroxetine, mirabegron, clarithromycin, itraconazole, erythromycin, rifampin, ritonavir, levetiracetam, pregabalin.

## Code, config and test files (D056, 2026-12-11; uncommitted)

SHA-256 as reported at the time of writing.

| File | SHA-256 |
|---|---|
| `cyp/scripts/pgp_data.py` | `b81c10db9b93be72e6b60ce0a97ae9ff8088f2519f3415001f994397f91ce02b` |
| `cyp/scripts/pgp_head.py` | `9df60c241f3f701bf4b2f8bdb174b0b82116e259c1a17dbf48206cf639aa2420` |
| `cyp/scripts/pgp_run.py` | `894459f59d11946484cce1a3a2ee5417eba87a98ae7abb4fa158bb8ee026a0a2` |
| `cyp/tests/test_pgp_pipeline.py` | `6cb39a9ab1f4e3a7392afaadcd123fddbff565f014973d919e6751b15159c553` |
| `cyp/artifacts/d056_pgp/pgp_config_v1.json` | `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1` |

Unchanged D055 files reused:

| File | SHA-256 |
|---|---|
| `cyp/scripts/sub_data.py` | `f0af6408e42d389ff8eb7e54f68e87d31ec4d30e94fa89cbde6ec9c3c4481318` |
| `cyp/scripts/sub_head.py` | `43ed7859d1b615d858165aa5a18aad553ea68417c5691dd9fc444c89a117df0b` |
| `cyp/scripts/sub_run.py` | `fb88c54a6f13b3d998cdf20378043d6ec680285b8b85bd6c730fbb8bab701529` (equals the script hash in the CYP-014 winners file) |

Test run: `sh scripts/run_tests.sh cyp/tests/test_pgp_pipeline.py`, run by the user; all tests passed.

## Split run outputs (2026-12-11, D056)

Run by the user: `pgp_run.py split` with `cyp/artifacts/d056_pgp/pgp_config_v1.json` (SHA-256 `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1`). Output directory `analysis/cyp_015_pgp_split_20261211/` (untracked). Files re-hashed on disk; `shasum -c SHA256SUMS` reports OK for all four files it lists. No log file kept.

| File | SHA-256 |
|---|---|
| `structures_dev.csv` | `a8ba635b502838861c9e984fb707b0efe88b96386900a4f03d142130da520931` |
| `structures_test.csv` | `76e00acc46b3302db632cf5a18bcd6a48a0951f97440bf92741d3b6e1f5d5c2b` |
| `dev_fold_assignments.csv` | `8ac87959dcd2f6da3e8dcf3417a96926d60aad3cb456e8668e71283cb216cbc5` |
| `compounds.csv` | `ee9b75c232ec2abc136ec9842a430180080b86c9d3cfc2e7b426d797b13806dc` |
| `split_report.json` | `7592fdb28ce4c85d163ade8d466b730530bffc7af5b81c7a0675feb81430e607` |
| `dev_fold_support.csv` | `e57cda7ac50f1bf7662d32cc89a2a5add56d43c6201f647eff05608517c3fff7` |

`SHA256SUMS` (read from disk 2026-12-11) lists exactly `structures_dev.csv`, `structures_test.csv`, `dev_fold_assignments.csv` and `compounds.csv`; `shasum -c` reported OK for those four. `split_report.json` and `dev_fold_support.csv` are not listed in it; their hashes above were computed directly with `shasum -a 256`.

## One-member local timing (2026-12-11, D056)

Run by the user: `pgp_run.py race --timing-only-cell 0`, CPU, local interactive, no Slurm. Output pasted in chat. Evidence file `analysis/cyp_015_pgp_race_timing_20261211/pgp_timing_cell_000.json` (untracked).

| Item | SHA-256 |
|---|---|
| `pgp_timing_cell_000.json` | `6c1a6329cfeba1b3fccab14496be7196afed8532ac291ac68830f5f9025055ac` |
| `cyp/scripts/pgp_run.py` on disk at the run | `894459f59d11946484cce1a3a2ee5417eba87a98ae7abb4fa158bb8ee026a0a2` (equals the value recorded after the tests) |
| Encoder state hash | `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30` (equals the CYP-014 timing run, same cell) |

Input hashes in the file equal the logged values: config `62f9b049...` (`pgp_config_v1.json`), `structures_dev.csv` `a8ba635b...`, `dev_fold_assignments.csv` `8ac87959...`, dataset `cyp/data/cyp-challenge-TRAIN_inhibition.csv` `b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278`, original split `cyp/artifacts/cyp_baseline/molecule_split_assignments.csv` `4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902` (full values supplied by the coordinator from the pinned timing/race command and the CYP-014 timing record's input_sha256, which equals the P-gp timing file's; full values for the config, structures_dev and fold assignments are in the tables above). `test_file_loaded` false. Reference gate: 560 comparisons, maximum absolute difference 9.19e-07 (tolerance 1e-5). Step seconds and extrapolation are in the report, section 8.

## 75-member development race (2026-12-11, D056)

Run by the user: `pgp_run.py race`, CPU, one LightGBM thread, one torch thread, LightGBM 4.7.0. Printed selection pasted in chat. Evidence directory `analysis/cyp_015_pgp_race_20261211/` (untracked), read and hashed from disk by the assistant.

| File | SHA-256 | Content |
|---|---|---|
| `pgp_race_member_metrics.csv` | `7030af02e2fa6e24fd649987c3aaa3b67f75fc99520476c6fee3ffcbda728172` | 675 data rows (75 members x 9 arm labels) |
| `pgp_race_summary.json` | `9a7ddb2f3512c10c6a3b4ba4001d87bb6e9f39157c972504547820b5a4e90a4d` | summary |
| `pgp_race_val_predictions.csv` | `431d5dd588cfbfea40b193922485b5be6f8dd1c37eee29ac86cc8a0ea6c100c1` | 130,680 rows (968 structures x 15 holdouts x 9 labels) |

Input and script hashes in the summary equal the logged values (full SHA-256, read from disk and from `pgp_race_summary.json`, 2026-12-11):

| Item | SHA-256 |
|---|---|
| config `pgp_config_v1.json` | `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1` |
| `structures_dev.csv` | `a8ba635b502838861c9e984fb707b0efe88b96386900a4f03d142130da520931` |
| `dev_fold_assignments.csv` | `8ac87959dcd2f6da3e8dcf3417a96926d60aad3cb456e8668e71283cb216cbc5` |
| dataset `cyp-challenge-TRAIN_inhibition.csv` | `b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278` |
| original split `molecule_split_assignments.csv` | `4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902` |
| `pgp_run.py` | `894459f59d11946484cce1a3a2ee5417eba87a98ae7abb4fa158bb8ee026a0a2` |
| `pgp_data.py` | `b81c10db9b93be72e6b60ce0a97ae9ff8088f2519f3415001f994397f91ce02b` |
| `pgp_head.py` | `9df60c241f3f701bf4b2f8bdb174b0b82116e259c1a17dbf48206cf639aa2420` |
| `sub_head.py` | `43ed7859d1b615d858165aa5a18aad553ea68417c5691dd9fc444c89a117df0b` |
| `sub_run.py` | `fb88c54a6f13b3d998cdf20378043d6ec680285b8b85bd6c730fbb8bab701529` |
| `tdi_arms.py` | `92c4ea09faefcbd643c3b65aeca3d30584dc37a782ae47fd550e9f5e7358d27a` |
 `test_file_loaded` false. Reference gate: all 75 members within 1e-5, maximum absolute difference 1.20e-06. Member time total 610.1 s; timing-run extrapolation 553.1 s.

## Threshold step (2026-12-11, D056 section 6)

Evidence directory `analysis/cyp_015_pgp_threshold_20261211/` (untracked). Report read as supplied by the coordinator; `test_file_loaded` false.

| Item | SHA-256 |
|---|---|
| `pgp_threshold_report.json` | `7bd05ec8a13090966d5d31a60751fe8ffb18b6253d03a90c49d2f6a6340febdf` |
| race validation predictions `pgp_race_val_predictions.csv` (input) | `431d5dd588cfbfea40b193922485b5be6f8dd1c37eee29ac86cc8a0ea6c100c1` |
| config `pgp_config_v1.json` (input) | `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1` |
| `cyp/scripts/pgp_run.py` (abbreviated `894459f5...` as supplied; full value equals the race entry above) | `894459f59d11946484cce1a3a2ee5417eba87a98ae7abb4fa158bb8ee026a0a2` |
| `cyp/scripts/pgp_data.py` (abbreviated `b81c10db...` as supplied; full value equals the race entry above) | `b81c10db9b93be72e6b60ce0a97ae9ff8088f2519f3415001f994397f91ce02b` |

Threshold 0.4012973786666666; precision 0.8501, recall 0.8582, 527 flagged, 448 true positives (968 development structures, 522 positive).

## Frozen winners config and read-back (2026-12-11, D056 section 5)

| Item | SHA-256 |
|---|---|
| `cyp/artifacts/d056_pgp/pgp_winners_v1.json` | `5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78` (as supplied; not re-computed by the bookkeeper) |
| `pgp_threshold_report.json` (cited in file) | `7bd05ec8a13090966d5d31a60751fe8ffb18b6253d03a90c49d2f6a6340febdf` |
| `pgp_race_summary.json` (cited) | `9a7ddb2f3512c10c6a3b4ba4001d87bb6e9f39157c972504547820b5a4e90a4d` |
| `pgp_race_val_predictions.csv` (cited) | `431d5dd588cfbfea40b193922485b5be6f8dd1c37eee29ac86cc8a0ea6c100c1` |
| `pgp_race_member_metrics.csv` (cited) | `7030af02e2fa6e24fd649987c3aaa3b67f75fc99520476c6fee3ffcbda728172` |
| config `pgp_config_v1.json` (cited) | `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1` |
| `pgp_run.py` (cited) | `894459f59d11946484cce1a3a2ee5417eba87a98ae7abb4fa158bb8ee026a0a2` |

Read-back: the file was read from disk and its content compared with the supplied facts (winner, arm-to-model mapping, threshold block, race block). The hashes cited inside the file equal the hashes recorded in the race, threshold and code sections above. No deviation. The file was written 2026-12-11 by the assistant after the user's reference to it; it authorizes no run and no test scoring; the sealed test has not been scored. Fine-tune trigger false; mean AUPRC A 0.9130126465158874, B 0.9135847517826301, C 0.935744608267893, D 0.9022674165057429.

## P-gp reference-panel cross-check (2026-12-11, user-requested; preparation)

Hashes as supplied; not re-computed by the bookkeeper.

| Item | SHA-256 |
|---|---|
| user file `~/Downloads/pgp_reference_panel.csv` (36 drugs; 20 inhibitors, 16 clean) | `7847a5be01538c6bc53940b72b2535502b8f58e7fe9da764670bedb548938b6f` |
| scratchpad script `pgp_panel_xcheck.py` (not in the repository) | `b87b0df9444264550195a1cec623f0338251bb6629e6ffcddfaa003335d49118` |
| `analysis/cyp_015_pgp_split_20261211/compounds.csv` (matched against; no label column) | `ee9b75c232ec2abc136ec9842a430180080b86c9d3cfc2e7b426d797b13806dc` (recorded in the split section) |
| `analysis/cyp_015_pgp_panel_input_20261211/panel_scored_rows.csv` (columns name, smiles; 19 rows) | `8ff51438aaff3ed1cfdbbebf6bc77e44f425233d99dc1dfea718068ca7a7048c` |
| `cyp/scripts/pgp_panel.py` (new, uncommitted) | `1d5e1895e92804843e589db7a0673fd0a6a9a734817072089a30d31266598a42` |
| `cyp/tests/test_pgp_panel.py` (new, uncommitted; tests passed) | `1c013456f2038271ef5dac469896596ec8fca8f00cf579a57e71c748ae835b4c` |
| `cyp/scripts/pgp_run.py` (byte-identical to race version) | `894459f59d11946484cce1a3a2ee5417eba87a98ae7abb4fa158bb8ee026a0a2` |

Method: RDKit InChIKey connectivity block (first 14 characters), stereo-insensitive. All 36 SMILES parse. Overlap 17 of 36 (8 inhibitors, 9 clean); partition of each overlapping drug is listed in the report, section 12. Surviving 19 rows (12 inhibitors, 7 clean) form the scoring input. Scoring is recorded in the next section.

## Reference-panel scoring (2026-12-11, D056 context; user-run)

Run by the user: `pgp_panel.py`, CPU, one LightGBM thread, one torch thread. Printed summary pasted in chat (19 scored, 15 flagged, threshold 0.4012973786666666, winner C). Outputs in `analysis/cyp_015_pgp_panel_20261211/` (untracked) read and hashed on disk by the assistant; hashes as supplied, not re-computed by the bookkeeper. The `test_pgp_panel.py` tests passed before the scoring.

| Item | SHA-256 |
|---|---|
| `pgp_panel_scores.csv` | `f83e9137550a2134357f90027a6271cb2f386db28e5abcd06a5fae20d3171eeb` |
| `pgp_panel_summary.json` | `50a269efeac34308cc003f6610cc0b649fa426606cbcc46928830128d4189c54` |
| `pgp_panel_member_probs.npy` | `e0ccce069243e9ad67400ecd040ba6c28a093f0c310e8ccf7d949654e202586d` |
| `cyp/scripts/pgp_panel.py` | `1d5e1895e92804843e589db7a0673fd0a6a9a734817072089a30d31266598a42` |
| `cyp/scripts/pgp_run.py` (unchanged) | `894459f5...` (full value in the code section above) |

Input hashes in the summary equal the logged values (abbreviated as supplied): config `62f9b049...`, winners config `5e5dabad...`, structures_dev `a8ba635b...`, fold assignments `8ac87959...`, dataset `b8f79add...`, original split `4cea7193...`, panel input `8ff51438...`. `test_file_loaded` false; `labels_read` false (scoring input has only name and smiles; labels joined afterwards from the user's panel file). Reference gate within 1e-5 for all 75 members (maximum absolute difference 1.20e-06). Scores and flags are in the report, section 13.

## D057 supplement file and dry run (2026-12-11)

Hash as supplied; not re-computed by the bookkeeper. The dry-run script is not recorded here (not supplied).

| Item | SHA-256 |
|---|---|
| user file `~/Downloads/pgp_substrate_negatives.csv` (38 drugs) | `c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c` |
| config `pgp_config_v1.json` (unchanged; governs the v2 race) | `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1` |

Dry-run result is in the report, section 14. The v2 hashes follow in the next section.

## D057 stage 1: code, build, race, threshold, freeze (2026-12-11)

Assistant-run (CPU, one LightGBM thread, one torch thread, no Slurm); log `analysis/cyp_015_pgp_v2_stage1.log`. Hashes as supplied unless marked read from disk.

| File | SHA-256 |
|---|---|
| `cyp/scripts/pgp_supp.py` (new, uncommitted) | `cde94ef4dfe28a73ba26a6d0a1b46677ef1365c9a7d47e65df43efb772666b58` (also cited in the winners v2 file and `supplement_report.json`) |
| `cyp/tests/test_pgp_supp.py` (new; 6 tests passed) | `77d764b09f9555311be74b9801206529ee8b13727decf85d00891a9b85a85c4b` |
| `cyp/scripts/pgp_v2_stage1.sh` (new) | `c46559eabf13e2555ce582e6560b3346d16e0009897c138174159895dd3801ac` |
| `cyp/scripts/pgp_v2_stage2.sh` (new) | `8d44358d6a0b43ac30d70e02ad4e5f6609cfd000ee5f7c869002d7fcf613a1da` |
| `cyp/scripts/pgp_run.py`, `cyp/scripts/pgp_panel.py` (unchanged) | `894459f5...a0a2`; panel `1d5e1895...8a42` (full values above) |

Build, `analysis/cyp_015_pgp_v2_split_20261211/` (the six files below equal the entries in that directory's `SHA256SUMS`, read from disk):

| File | SHA-256 |
|---|---|
| `structures_dev.csv` | `28af243331aa13b9a8b15b51e4e066fd3c2cbad0ab68e9cac1781f443d72e3a3` |
| `structures_test.csv` (byte-identical to v1) | `76e00acc46b3302db632cf5a18bcd6a48a0951f97440bf92741d3b6e1f5d5c2b` |
| `dev_fold_assignments.csv` | `c5f6ef005f255a501378e98ebc0ebee86b0f5779be7178786e651690539b3ab1` |
| `compounds.csv` | `ac0e3c663929379d3bc46cc11ee3224a5ec97de8fbf7b4c819e1254f880e350f` |
| `dev_fold_support.csv` | `d88021ad6df1e7cf58c64ebaff2a421bba41d09b87e2567b9de072532966a0bc` |
| `supplement_report.json` | `3ebf3c9c7c98d81215fc60ae5d475a34c7768a9e3f58147f770e85aa46da447e` |
| `SHA256SUMS` | `7bc510448565766e088112d0920eca766e4f6f5ad7bceb0233c5a5ed68d0c35d` |

Provenance inside `supplement_report.json` (read from disk): base compounds `ee9b75c2...06dc`, base folds `8ac87959...cbc5`, base structures_dev `a8ba635b...0931`, base structures_test `76e00acc...2b`, P-gp source `4fddc785...c0`, pool `b8f79add...2bd2278`, supplement `c052f4af...7143c`; `pgp_data.py` `b81c10db...ce02b`.

Race, `analysis/cyp_015_pgp_v2_race_20261211/` (config `62f9b049...6e10e1`, unchanged; `pgp_run.py` `894459f5...a0a2`); `member_seconds_total` 521.6448 s (read from `pgp_race_summary.json`); `test_file_loaded` false (read from the summary); maximum reference-gate difference 1.20e-06 (read from the summary):

| File | SHA-256 |
|---|---|
| `pgp_race_summary.json` | `7513303adb7c7749f58749671acddea33790de1188683e67f751de98aa636d19` |
| `pgp_race_member_metrics.csv` | `007d7b48f329968548426c72a924c44fbee44c4a2be4d9a7eea229a400d48674` |
| `pgp_race_val_predictions.csv` | `46e45deae93bd0144455b7712f0674aaa3008ef5366a0b03006dc103c1c794c4` |

Threshold: `analysis/cyp_015_pgp_v2_threshold_20261211/pgp_threshold_report.json` `afeffddcf919068b5e927ee41cfc0336d4c1dd6b33315f223edc5dbce8bbd55f` (`test_file_loaded` false, status ok, read from the report).

Freeze: `cyp/artifacts/d056_pgp/pgp_winners_v2.json` `6a8bee4ce54a939ec6f5b5fd20c2f3648e744a4bcaa1426af61710d29b6e69ad` (as supplied; the bookkeeper cannot hash). The hashes cited inside the file (race summary, member metrics, validation predictions, threshold report, config, `pgp_run.py`, freeze script, supplement file and report, four development-data files) equal the supplied values above.

## D057 stage 2: sealed test scoring and panel re-read (2026-12-11)

Assistant-run (CPU, one LightGBM thread, one torch thread, no Slurm); log `analysis/cyp_015_pgp_v2_stage2.log`, exit 0. Winners v2 file `cyp/artifacts/d056_pgp/pgp_winners_v2.json` `6a8bee4ce54a939ec6f5b5fd20c2f3648e744a4bcaa1426af61710d29b6e69ad` read back unchanged on disk before the run. Hashes as supplied; not re-computed by the bookkeeper. The panel tests (4) passed. The score values in report section 16 were read from `pgp_panel_scores.csv` on disk.

Sealed test, `analysis/cyp_015_pgp_v2_test_20261211/`; threshold 0.44998781933333326; scored once:

| File | SHA-256 |
|---|---|
| `pgp_test_ensemble.csv` | `66756de25492e388ca09f1b7a89bf25fa4721df2263d13acecd8d2ab1c170ab4` |
| `pgp_test_member_probs.npy` | `e9e7fd55d426779fa292fe018ddff9b46c2f7b17a61487050519d3d59ac6f5a1` |
| `pgp_test_summary.json` | `debef9769f6c3c2dc23aa651b46413a0a6642fdb62065339a299186e23153b31` |

Panel re-read, `analysis/cyp_015_pgp_v2_panel_20261211/`; input `analysis/cyp_015_pgp_v2_panel_input_20261211.csv` (made by `pgp_supp.py panel-input` from the 19-row v1 input `8ff51438...048c`):

| File | SHA-256 |
|---|---|
| `analysis/cyp_015_pgp_v2_panel_input_20261211.csv` | `d139b8d757b467a8a07f7e93a80a872bc8783bd2a87d492528647d56c0a6aaec` |
| `pgp_panel_scores.csv` | `32d1ba0e1b17ee3005e37fd3d04e00102f316d5d3eaa04b1023d5eeb6410ec26` |
| `pgp_panel_summary.json` | `0ea5b19fa6c29b60666ef753b9ef25ffd7c920a81de8f4699d2ac7d0cd3d3a54` |
| `pgp_panel_member_probs.npy` | `7dac532fe5dda01312ebfa5b64c58f42b40d8cd9d9eaf1dd91756c46440bdb8a` |

Recount from `pgp_panel_scores.csv` (16 rows, threshold 0.4499878193333333): flag 1 for ritonavir, itraconazole, lapatinib, dronedarone, ranolazine, cobicistat, lopinavir, rolapitant, tucatinib (9 inhibitors) and losartan (1 clean); flag 0 for cyclosporine, clarithromycin, erythromycin, metformin, ibuprofen, cimetidine. Total flagged 10; inhibitors flagged 9 of 12. The supplied note listing "10 flagged" under the inhibitors was corrected to 9 inhibitors plus losartan; precision 9/10 = 0.90.

## Revert to v1 and planned second sealed scoring (2026-12-11; recorded before the scoring)

Identifiers as supplied; not re-computed by the bookkeeper.

| Item | Identifier |
|---|---|
| Shipping winners file | `cyp/artifacts/d056_pgp/pgp_winners_v1.json` `5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78` |
| Non-shipping winners file | `cyp/artifacts/d056_pgp/pgp_winners_v2.json` `6a8bee4ce54a939ec6f5b5fd20c2f3648e744a4bcaa1426af61710d29b6e69ad` |
| Restored development data pin | `cyp/data/tdc_pgp_broccatelli_2026-12-11`, source SHA-256 `4fddc785a4f7109a92c60781fad9070a3917309cac5a78ac8e37bba17c54c9c0` |
| v1 split | `analysis/cyp_015_pgp_split_20261211` |
| Sealed test structures (v1 and v2 split directories, same bytes) | `structures_test.csv` `76e00acc46b3302db632cf5a18bcd6a48a0951f97440bf92741d3b6e1f5d5c2b` |

Sealed scoring events for this partition (both complete; no third scoring): (1) v2 winner at 0.44998781933333326, `analysis/cyp_015_pgp_v2_test_20261211` (hashes above); (2) v1 winner at 0.4012973786666666, run once, assistant-run, log `analysis/cyp_015_pgp_v1_sealed.log`, exit 0, script `cyp/scripts/pgp_v1_sealed.sh` (SHA-256 `810a7f730f44da7ef5ef78a5e6e44d9e77134c6c4a4ee6a196c316a422c23a14`, computed from disk by the assistant; previously UNKNOWN, supplied later 2026-12-11).

v1 sealed output, `analysis/cyp_015_pgp_v1_test_20261211/`:

| File | SHA-256 |
|---|---|
| `pgp_test_ensemble.csv` | `a9049e33939c6778da12651c72e37d2b6233591d7d302a01196c1b7fee361d17` |
| `pgp_test_member_probs.npy` | `973cbd84d720dea1ba7f091b5866800076f61783a4ef27713ad9881e45990e82` |
| `pgp_test_summary.json` | `c43fdb94cc7a1ab7052ee2c9a3a59c6bdc42b66479bdb1c838b8f1305e7b3d93` |

Restored v1 pin verification (assistant, `shasum -c`, on disk): `cyp/data/tdc_pgp_broccatelli_2026-12-11` (`pgp_broccatelli.tab` `4fddc785...`, `.headers`, `.dv_file.json`, `PROVENANCE.txt` all OK); `analysis/cyp_015_pgp_split_20261211` (`structures_dev`, `structures_test`, `dev_fold_assignments`, `compounds` all OK); `pgp_winners_v1.json` `5e5dabad...` and `pgp_config_v1.json` `62f9b049...` unchanged.

Supplement artifact, `cyp/data/pgp_substrate_negatives_supplement_2026-12-11/`:

| File | SHA-256 |
|---|---|
| `pgp_substrate_negatives.csv` (unmodified copy) | `c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c` |
| `PROVENANCE.txt` | `07cd9738d3f414f1e18e1af46cd4cf7764ea3c3de9f6dfb41ffd1f98cc9bccd2` |
| `SHA256SUMS` | `ec6099e8dfb6cd23e6d8f3dbec98d41eb4a6366b8db55074f13496a7f3c31bcd` (previously not supplied; supplied later 2026-12-11) |

## Flag line: code, saved panel scoring and tests (2026-12-11)

Hashes computed from disk by the assistant and supplied; not re-computed by the bookkeeper.

| File | SHA-256 |
|---|---|
| `cyp/scripts/pgp_gui_panel_run.sh` | `ff157d4a9760ae15cd708bea5baafccc74ba493246b5248bf2d70585693da8f2` |
| `cyp/scripts/pgp_panel_gui.py` | `c2cf015f9cb81bd8d9ce8d313916319aa7afcd92bbce8973b3183c8d993e99dc` |
| `gui_backend/panel_pgp.py` | `dcf43f60fb92c8e9851d0eb331b18d1585e4f41c368ad5e05a071b38f6ee0c0a` |
| `gui_backend/verdict.py` | `b7913b4023eb4d8dbd255641ece969da889a7fa700305b653e9401af7b4d2a37` |
| `gui_backend/config.py` | `66bff36f8585dbfb1e3881cef3db87f66181a4e0de9bd2ae3e0d00d185748bb6` |
| `gui_backend/server.py` | `5cb76a4e8232385cf519a13b70e8e2a719c63ec9ad631ece0134d1417c48f28c` |
| `gui/index.html` | `5023f3dfd9a68a7970014b7079bd5e04b7209f7d5cf19c531cf34716b69b13cc` |
| `gui_backend/tests/test_verdict.py` | `a7dc0c1f61f664e3e9ed2cff075896a85562fb24b6b0d7e1873bd75643943095` |

Saved GUI panel scoring, `analysis/gui_panel_pgp_20261211/`:

| File | SHA-256 |
|---|---|
| `panel_pgp.csv` | `ec8f29e6e84aaff2f7bf44b6c00480ce748924b4db8fa7ff2b93274b269951f3` |
| `panel_input.csv` | `3d087b2c0f9e21d42ebf477cdf9e73f75f13e5b1cc185a95553d31c6a60a858a` |
| `structures_map.csv` | `af69baf8c1925020238afba7aaccc792ca44cdb50d848ad49f63470bb855a1cf` |
| `scoring/pgp_panel_scores.csv` | `6b99dc63c79d2502512cb7c0ec84c6639552123b0b2b51384f1741c1d66df2b6` |
| `scoring/pgp_panel_member_probs.npy` | `80f3fb98de1fcc7c80fda62765556b281bf238619dd59ae9faff6b2a29aa4929` |
| `scoring/pgp_panel_summary.json` | `a7a110fed677eb1bc2039c76438487348173a043583a09b8b056f8366b65151b` |

Tests: the new GUI P-gp tests and the P-gp pipeline, panel and supplement tests passed. The full run was 929 passed with one collection error in the tracked, unmodified `cyp/tests/test_t121_training_weights.py` (its source `cyp002_model.py` is unchanged); pre-existing and unrelated.

## Composition checks

Composition checks (reported 2026-12-11; script not recorded): 1,219 rows (651 label 1, 568 label 0); 1,212 unique canonical SMILES and unique full InChIKeys; 1,197 unique names; all SMILES parse in RDKit; 0 label conflicts among identical full InChIKeys.
