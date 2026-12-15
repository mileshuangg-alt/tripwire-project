# Tripwire-hERG-001 Supporting Record

Supports `notes/Tripwire_hERG_001.md`. Date: 2026-12-15.

Location of evidence: the audit downloads were made locally on 2026-12-15 into transient scratchpad directories. The release and the ChEMBL and BindingDB pulls are now pinned in the repository (see Durable pin and the lookups section). Audit scripts were scratchpad files outside the repository, run with the repo .venv python (RDKit 2026.03.6, pandas 3.0.6), unchanged since the run. Hashes computed 2026-12-15 after the scripts were run:

| Script | SHA-256 |
|---|---|
| audit1.py | `5109a198a39a5553dd184585e136e36487cdbcb5240d18c2ddea75f871d11e63` |
| audit2.py | `cd72b15811cf71f69d6afec7e786455ed459fb80f8ea5ec704fa37a357e6fa87` |
| audit3.py | `dd9fece32c9619b958c9bc58f6d7382f91fa5362832dc0e7c0c34c6178a33507` |
| pull_chembl.py | `0cc13ec41cfcd1d0f834576ae6acedee525b2093546ba31420d00bc06251cb31` |
| audit4.py | `44ffaa9f6617b8bfb6ed7aeb8bc58d4bad170ed0103ce278f5636a32875b30f4` |
| audit5.py | `0f055609a9fd581237fb0cf099ef22de39acb246987064caa48683482a5e08bc` |

## Durable pin (written 2026-12-15, uncommitted)

Directory `cyp/data/herg_karim_dataverse_vpzuhm_2026-12-15/`; `shasum -c SHA256SUMS` verified all nine listed files OK.

| File | SHA-256 |
|---|---|
| herg_karim_drugid.tab | `b47cbff0d65bbb5c6ade5ecd4c5bab20158c6cbf631a68f355efbe7e5fafc099` |
| herg_karim_drugid.csv | `cb99a0d6a38d7938043f0f5f840a258e3c072db911708b4c232c95e1a4a33239` |
| partition_assignment.csv (Drug_ID, partition, inchikey; training 12,620; external_test_I 44; II 41; III 740) | `98fc11834e83e5153cfd5ec5bc2a16678c1ad120cca7e3096d52e0856b96c011` |
| build_partition_assignment.py | `30c5212983a26830a3a903369528fd7fe1687326e589a18165fba0983db05cf6` |
| PROVENANCE.txt | `781f952cc9a15fb1d13da509f1332045ac5887aad0f7ea3de9c1361c2814789f` |

Also stored: the two HTTP headers files, dv_file.json, dv_dataset.json and SHA256SUMS (hashes in SHA256SUMS). The build script asserted InChIKey-set equality and label agreement for each external block before writing. The GitHub CardioTox CSVs are not stored; their hashes are in PROVENANCE.txt and in the GitHub partition-file table in this record.

## Release files

| File | Bytes | MD5 | SHA-256 |
|---|---|---|---|
| VPZUHM original upload `herg_karim_drugid.csv` | 858,182 | `9331d149a4a62ed0f7e799ba0218f38f` (matches the deposit metadata) | `cb99a0d6a38d7938043f0f5f840a258e3c072db911708b4c232c95e1a4a33239` |
| VPZUHM ingested tab (default download of file ID 6749376) | 885,072 | `cf699546d80721c9a160f4a6ac9b368b` | `b47cbff0d65bbb5c6ade5ecd4c5bab20158c6cbf631a68f355efbe7e5fafc099` |
| TDC hERG_Karim (file ID 6822246, dataset DVN/21LKWG, version 105, released 2025-08-27, CC0 1.0 per Dataverse metadata; published MD5 `cf699546d80721c9a160f4a6ac9b368b`) | 885,072 | `cf699546d80721c9a160f4a6ac9b368b` | `b47cbff0d65bbb5c6ade5ecd4c5bab20158c6cbf631a68f355efbe7e5fafc099` |

The TDC file is byte-identical to the VPZUHM tab. The original csv and the tab have identical content (pandas equality; 13,445 rows; columns Drug_ID, Drug, Y). The CC BY 4.0 statement seen earlier is on a third-party PyTDC mirror page, not what Dataverse states for the TDC-hosted dataset; both Dataverse records state CC0 1.0.

## GitHub CardioTox partition files (membership mapping only, per D067 item 3)

| File | Bytes | SHA-256 |
|---|---|---|
| `external_test_set_pos.csv` | 2,101 | `46d1599104d78e99f8037049a103a2fed8dd198e831cf90b76493657d9247f82` |
| `external_test_set_neg.csv` | 2,174 | `2e405e2c860af69f2d41802a03261d58cc518af9bfa4a8c6143dfd7e68e28402` |
| `external_test_set_new.csv` | 42,559 | `4791134dfd2ad633baba29e0c6139cde48b57b9c34e17d7f457ce20d3fedb99a` |

The 49.6 MB training archive was not downloaded. The GitHub API states no licence for the repository.

## Partition recovery by row order

| Partition | Rows (0-indexed) | n | Blockers / non-blockers |
|---|---|---|---|
| Training | 0 to 12,619 | 12,620 | 6,643 / 5,977 (matches the paper) |
| External test I | 12,620 to 12,663 | 44 | 30 / 14 |
| External test II | 12,664 to 12,704 | 41 | 11 / 30 |
| External test III | 12,705 to 13,444 | 740 | 34 / 706 |

For each external set the InChIKey set of the file block equals the GitHub file InChIKey set exactly and all labels agree (44/44, 41/41, 740/740). The GitHub test I file has 1 duplicate InChIKey. Test III is 34/706 in both files, against the paper's Table 1 (30/710) and text (53/786); recorded, not resolved.

## Content audit (both files identical)

- 13,445 rows; no nulls; all SMILES parse; 13,445 unique SMILES. Y: 6,718 blockers, 6,727 non-blockers (prevalence 0.4997). No partition column.
- Unique full InChIKeys 13,267; 176 keys with more than one row (177 duplicate rows, all inside the training block); 0 conflicting labels on full InChIKey.
- Connectivity block (first 14 characters of InChIKey): 11,120 unique blocks; 1,983 with more than one row; 83 with conflicting labels (stereoisomer or form variants; to be reported per the D055 hygiene rule at the data-pin step).

## Cross-partition overlap

No full InChIKey is shared between the training block and any external set, or between external sets. Connectivity-block overlap: training with test I 6 blocks, with test II 2, with test III 0; none among external sets.

## Overlap with Tripwire tables (connectivity-block identity only)

No label columns read; no sealed or TDI label files opened; the inhibition training file was read for its SMILES column only.

| Table | Blocks | In hERG file | Detail |
|---|---|---|---|
| Substrate union | 2,521 | 288 | 226 training block, 15 test I, 6 test II, 47 test III; of 506 substrate sealed-holdout blocks, 70 in hERG file |
| P-gp | 1,173 | 125 | 235 P-gp holdout blocks, 27 in hERG file |
| PPB | 1,578 | 376 | 318 PPB holdout blocks, 83 in hERG file |
| CYP inhibition training | 4,901 | 102 | none |

15-drug demo panel: 9 of 15 have their connectivity block in the hERG file. Fluvoxamine is in external test I. Fluoxetine, paroxetine, itraconazole (all four cis isomers share one block), verapamil, fluconazole, carbamazepine, phenytoin and ritonavir are in the training block. Mirabegron, clarithromycin, erythromycin, rifampin, levetiracetam and pregabalin are absent.

## 36-drug P-gp reference panel overlap (2026-12-15)

Panel file (user file) SHA-256 `7847a5be01538c6bc53940b72b2535502b8f58e7fe9da764670bedb548938b6f`, matching the hash recorded in `notes/Tripwire_CYP_015.md`. Only the drug_name and smiles columns were read; all 36 parse; 36 unique connectivity blocks. Script audit6.py (scratchpad, outside the repository) SHA-256 `e0753abb797a3910b441123d402602afecc1a5f9fd2038caea902ea03cbb42f8`.

| Measure | Result |
|---|---|
| Panel drugs with connectivity block in the hERG file | 21 of 36 (training block 19; external test I 1, carvedilol; external test III 1, dabigatran etexilate) |
| Full-InChIKey (stereo-exact) matches | 13: verapamil, itraconazole, ketoconazole, diltiazem, dronedarone, ranolazine, propafenone, lopinavir, dabigatran etexilate, midazolam, losartan, acetaminophen, cimetidine |
| Block-only matches (stereo or form differences) | 8: ritonavir, quinidine, amiodarone, carvedilol, saquinavir, fexofenadine, atenolol, ibuprofen |
| Absent | 15 |

Nothing was scored. Reads of a hERG head against this panel are not independent for the 21 matched drugs.

## D068 code, config and tests (written 2026-12-15, uncommitted)

Hashes as supplied with the entry; not recomputed by the record keeper. Only py_compile was run (all four Python files passed); the tests were not run.

| File | SHA-256 |
|---|---|
| cyp/artifacts/d068_herg/herg_config_v1.json | `3be312d9ffa43a974e6874aa0240285a96a12fe97914e9b8fe89e8a4e014b814` |
| cyp/scripts/herg_data.py | `1537a39f908fe98998d6a10aa095fcbbf32d1e6a9bacb965abb78c1aabfed37a` |
| cyp/scripts/herg_slices.py | `acbe1698a09a664c59aed268560cfc261a1a6208647d960de93f94d21061ab42` |
| cyp/scripts/herg_run.py | `6741ac8a36b571cb988c1d4395b55c97075ff3ffabb5fec9c8cd4e239f16ba86` |
| cyp/tests/test_herg_pipeline.py | `d7b8e4cc51bf1fb572583377a0cfb062b074ad02e533471855200bf1472a7f5a` |

Source config for generation: `cyp/artifacts/d056_pgp/pgp_config_v1.json` (hash in session report section 6). ChEMBL pin SHA256SUMS hash used in the config for slices: `139e87bd97c0557ba08b6153e6465c65c7768a84b2b6863004f2e8a508125fd8`.

## Slice build and split outputs (2026-12-15; source: owner's terminal output, repo root)

Test file `cyp/tests/test_herg_pipeline.py` passed against the hashes above. Slice build used config SHA-256 `3be312d9ffa43a974e6874aa0240285a96a12fe97914e9b8fe89e8a4e014b814`.

| File | SHA-256 |
|---|---|
| analysis/herg_001_slices_20261215/slice_table.csv | `382e2351953fbaec1f7437f687924e60debb624f2668eaafdadfdab29e0d8d8b` |
| analysis/herg_001_split_20261215/structures_dev.csv | `a01551df2e64bebba5079f7f06faa8a47c1ec38b459737e5d48dd2e88067b311` |
| analysis/herg_001_split_20261215/structures_holdout.csv | `557612aaa4f898f380d45a2ff458742f441f251d4cf033d31f5e30fbbee0757e` |
| analysis/herg_001_split_20261215/structures_external_test_I.csv | `f0efced3e29996de80d16381eac0e424c7d1b09bb0d825415f3f5ee86a126a80` |
| analysis/herg_001_split_20261215/structures_external_test_II.csv | `4a1a2e3187da74ad65a70f555492da2b7b29b057800e2cec7474b9a98e0e0efe` |
| analysis/herg_001_split_20261215/structures_external_test_III.csv | `a95c0e576952554814aa9b264c4e0bf438c0ee7489f233b3f70cd5483b9df033` |
| analysis/herg_001_split_20261215/dev_fold_assignments.csv | `5ab0b08f3c4a5866f364097725d1b44dd0f8ceac45d6ad40f2d2d6908145b933` |
| analysis/herg_001_split_20261215/compounds.csv | `38480ade7ee865371489d49b354299533121d433bcb26db7bcdf9e98c5998898` |

Previously missing, recovered 2026-12-15 from the disk files in `analysis/herg_001_split_20261215` (split_report.md and shasum):

| File | SHA-256 |
|---|---|
| SHA256SUMS (its seven lines equal the seven split hashes above) | `9b64b8d8e3539cb0eb95f1f143927fff6d120d999af00442fe1423cb2caea9ae` |
| split_report.json (not listed in SHA256SUMS) | `a7124e28967b29b16abe593bd0ba0c7ee6405b70636564b868c7b4b8816d4155` |
| dev_fold_support.csv (not listed in SHA256SUMS) | `fc44accaba6e1536df35fa3dc81d0e30faa915f5310adee7d8d3bf07aac430ca` |

Per-slice counts and the inhibition-pool overlap are in session report section 8.

## One-member timing run (2026-12-15; source: printed JSON from the local run)

Output directory `analysis/herg_001_race_timing_20261215`; its file hash is not yet recorded. The `herg_run.py` hash on disk at the run was not recorded. Input hashes in the output equal the logged values:

| Input | SHA-256 |
|---|---|
| config | `3be312d9ffa43a974e6874aa0240285a96a12fe97914e9b8fe89e8a4e014b814` |
| structures_dev | `a01551df2e64bebba5079f7f06faa8a47c1ec38b459737e5d48dd2e88067b311` |
| dev_fold_assignments | `5ab0b08f3c4a5866f364097725d1b44dd0f8ceac45d6ad40f2d2d6908145b933` |
| dataset | `b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278` |
| original_split | `4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902` |
| encoder state | `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30` |

Results are in session report section 8.

## Development race (2026-12-15; user-run local CPU)

Evidence directory `analysis/herg_001_race_20261215/`, read and hashed from disk; log `analysis/herg_001_race_20261215.log` (hash not recorded). Input hashes in the summary equal the logged values (config, structures_dev, dev_fold_assignments, dataset, original split; full values in the timing section above). The 75-member reference gate result was not re-read from the summary.

| Output | SHA-256 |
|---|---|
| herg_race_summary.json | `de3820783a26ab604ed66a62f08a2bfca36fdb84cb6bd3e48447aeea6ea16802` |
| herg_race_val_predictions.csv | `6c8964d5092c115fd2a12b7d0b922625b6c9ad261c6045839bc2b2b980d3a9a1` |
| herg_race_member_metrics.csv | `cef23b1184e0daec7fc2c9baa0a8f19df976173c6e47260eeec67f52486f09c3` |

Script hashes recorded in the summary:

| Script | SHA-256 |
|---|---|
| herg_run.py (equals the file on disk now; equals the race-time value, not checked at the timing run) | `6741ac8a36b571cb988c1d4395b55c97075ff3ffabb5fec9c8cd4e239f16ba86` |
| herg_data.py (equals disk) | `1537a39f908fe98998d6a10aa095fcbbf32d1e6a9bacb965abb78c1aabfed37a` |
| head script | `9df60c241f3f701bf4b2f8bdb174b0b82116e259c1a17dbf48206cf639aa2420` |
| sub_head | `43ed7859d1b615d858165aa5a18aad553ea68417c5691dd9fc444c89a117df0b` |
| sub_run | `fb88c54a6f13b3d998cdf20378043d6ec680285b8b85bd6c730fbb8bab701529` |
| tdi_arms | `92c4ea09faefcbd643c3b65aeca3d30584dc37a782ae47fd550e9f5e7358d27a` |

Results are in session report section 8.

## Threshold table (2026-12-15; user-run, arm C, no floor, count or decision reference)

Evidence directory `analysis/herg_001_threshold_20261215/`, read and hashed from disk.

| Output | SHA-256 |
|---|---|
| herg_threshold_report.json | `438f632d27bf9320dc286eb08d78efec63e653fd17a53188a1eb0fa6a8efbd00` |
| herg_threshold_table.csv | `17a9c9912ad8f67b3e0c1863d29c8c143c11be43481e49f90b8289916ea0d9e8` |

Inputs: config `3be312d9ffa43a974e6874aa0240285a96a12fe97914e9b8fe89e8a4e014b814`; validation predictions `6c8964d5092c115fd2a12b7d0b922625b6c9ad261c6045839bc2b2b980d3a9a1`; `herg_run.py` 6741ac8a... and `herg_data.py` 1537a39f... (full values in the code table above). Results are in session report section 8.

## Arm C error audit (2026-12-16; read-only)

Scratchpad scripts, outside the repository, run with the project .venv (RDKit 2026.03.6), in `/private/tmp/claude-501/s/209361119756/scratchpad/scripts/`:

| File | SHA-256 |
|---|---|
| audit_c_build.py | `f44dad23cd634a8f4a015cfd2945e8d6fbf319bbca6ab00c6cdf2a9d22b5ad6e` |
| audit_c_tables.py | `8a1443d42f9e1aa4fe731e92c72c960ecf5745cde83d937177cc97268d31fc1d` |
| audit_c_strict.py | `962aff70e338c4f72be9c8b097656e823ba1a4ecd25c96d4a81886af5203cf03` |
| audit_c_scaffold.py | `9672d49ee4a94433befedd1eed614e262bdf4a4ff8fcc169628a7f804f503c0b` |
| audit_c_examples.py | `1c15a583ac13118727ea13b22e254ba8e8f207e065fec396415ff2d3edd59939` |
| audit_c_table3.csv (per-compound table, same directory) | `a4d446ed2bc3fe72f213098573909763719dfeb359851b3690230ddb3950a038` |

Inputs: `herg_threshold_table.csv` `17a9c9912ad8f67b3e0c1863d29c8c143c11be43481e49f90b8289916ea0d9e8`; `herg_race_val_predictions.csv` `6c8964d5092c115fd2a12b7d0b922625b6c9ad261c6045839bc2b2b980d3a9a1` (arm C only); `structures_dev.csv` `a01551df2e64bebba5079f7f06faa8a47c1ec38b459737e5d48dd2e88067b311`; `chembl_herg_ic50_clean_derived.csv` in the ChEMBL pin (hash in that directory's SHA256SUMS). Results are in session report section 8.

## Fold-specific nearest-neighbour check (2026-12-16; dev-only, read-only)

Scratchpad scripts, outside the repository, in `/private/tmp/claude-501/s/209361119756/scratchpad/`:

| File | SHA-256 |
|---|---|
| audit_c_nn_build.py | `d03baaf4a181d208297f23d3e8b86a3b0373b4632e75fc1be58754158be29870` |
| audit_c_nn_tables.py | `980715ecf3ca4ae0255daa42c4f5898f90e5ac3f9134ce563053b0b2567f3966` |
| audit_c_nn_examples.py | `2cd2efd85b036f518c4d83f0110434ce554e3c99955baafdec092f5210acbd99` |
| audit_c_nn.csv (per-compound table) | `f3db0e94e3415f1ea9de3f5719226253fc2da4d4b2dc3b5a077daec66f76a19b` |

Inputs: `dev_fold_assignments.csv` `5ab0b08f3c4a5866f364097725d1b44dd0f8ceac45d6ad40f2d2d6908145b933`; `structures_dev.csv` `a01551df2e64bebba5079f7f06faa8a47c1ec38b459737e5d48dd2e88067b311`; `herg_race_val_predictions.csv` `6c8964d5092c115fd2a12b7d0b922625b6c9ad261c6045839bc2b2b980d3a9a1`; audit table `audit_c_table3.csv` `a4d446ed2bc3fe72f213098573909763719dfeb359851b3690230ddb3950a038`. Results are in session report section 8.

## Arm B versus arm C, clear functional blockers (2026-12-16; dev-only, read-only)

Scratchpad scripts, outside the repository, in `/private/tmp/claude-501/s/209361119756/scratchpad/`:

| File | SHA-256 |
|---|---|
| audit_c_bc.py | `9a3f84ffe2ba67de69c94200a614dc188c207ee2ca89cc96e4c9f4a24f741859` |
| audit_c_bc_cases.py | `c26744f381c990256ef102074b45e12c0fd6cea1e93890f3448224792c9ca8fb` |
| audit_c_bc.csv (per-compound table) | `981300f8342602801fb3aee3681e6373528c0e838019925625936ac34558d619` |

Also used: `audit_c_nn.csv` `f3db0e94e3415f1ea9de3f5719226253fc2da4d4b2dc3b5a077daec66f76a19b` and `herg_race_val_predictions.csv` `6c8964d5092c115fd2a12b7d0b922625b6c9ad261c6045839bc2b2b980d3a9a1`. The bucket-boundary check and the Spearman and distance-to-cutoff calculation were unsaved inline snippets. Results are in session report section 8.

## D069 challenger code, config and one-member timing (2026-12-16; uncommitted)

Hashes on disk 2026-12-16, unchanged between the timing run and recording:

| File | SHA-256 |
|---|---|
| cyp/scripts/herg_challenger.py | `9af829304c77b353718a29aeec862b27fa4e2cd2028381dff1fdcbfb5315d46b` |
| cyp/tests/test_herg_challenger.py | `f5532906f646f52e2f51d08ace5121322a7f1d2d4fb3448b593bc54bbc9a45ea` |
| cyp/artifacts/d068_herg/herg_challenger_config_v1.json | `404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2` |

Timing output directory `analysis/herg_001_challenger_timing_20261216` (source: printed JSON; file hash not recorded). Encoder state SHA-256 `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`. Input hashes in the output equal the logged values. Results are in session report section 8.

## D069 full challenger run (2026-12-16; source: printed run manifest JSON, confirmed against the directory on disk)

Output directory `analysis/herg_001_challenger_run_20261216` (3.4 GB): `members/` (75 cell directories), `embeddings/` (75 .npy files), `smiles_order.txt`, `run_state.json`, `run_manifest_1797372873.json`. Per-file hashes of the manifest, `run_state.json` and `smiles_order.txt` are not recorded here; each `member.json` carries the arrays and curves hashes (not inventoried here). Run settings: local interactive CPU, no Slurm, host Miless-MacBook-Pro-10.local, one LightGBM thread, one torch thread, batch 256, LightGBM 4.7.0, reference tolerance 1e-5. 75 of 75 members in 3,810.7 s.

Input hashes in the manifest equal the logged values:

| Input | SHA-256 |
|---|---|
| config (herg_config_v1.json) | `3be312d9ffa43a974e6874aa0240285a96a12fe97914e9b8fe89e8a4e014b814` |
| structures_dev | `a01551df2e64bebba5079f7f06faa8a47c1ec38b459737e5d48dd2e88067b311` |
| dev_fold_assignments | `5ab0b08f3c4a5866f364097725d1b44dd0f8ceac45d6ad40f2d2d6908145b933` |
| dataset | `b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278` |
| original_split | `4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902` |
| challenger config | `404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2` |
| race predictions (herg_race_val_predictions.csv) | `6c8964d5092c115fd2a12b7d0b922625b6c9ad261c6045839bc2b2b980d3a9a1` |

Script hash in the manifest, `cyp/scripts/herg_challenger.py`: `9af829304c77b353718a29aeec862b27fa4e2cd2028381dff1fdcbfb5315d46b`, equal to the file on disk at recording. sealed_file_loaded false. The per-member rung-1 maximum differences against the saved arm C have not been read. The summarize step had not been run at that recording (see the next section).

## D069 summarize (2026-12-16; user-run `herg_challenger.py summarize`, local, no model, no encoder; source: printed JSON and `challenger_summary.json` read from disk)

First summarize run on real data; no error. Output directory `analysis/herg_001_challenger_summary_20261216`.

| File | SHA-256 |
|---|---|
| challenger_summary.json | `9b2440625c98f08657fded922001c7c4dd9f611ed545d75347becc6090b51c50` |
| curves_summary.csv | `27dcb8f2b75447a942df8beb4428978d8f8fd7e411ccf2f300ebe08ed253709d` |
| member_table.csv | `e683acb9286d8060d20d0c02bfd65c99e5cf97aa3d13e8b6bb3988a476ae490f` |

Script `cyp/scripts/herg_challenger.py` `9af829304c77b353718a29aeec862b27fa4e2cd2028381dff1fdcbfb5315d46b` and challenger config `404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2`, both equal to the values recorded above. Results are in session report section 8. Development evidence only; sealed holdout and externals not touched.

## Rung 3 development threshold check (2026-12-16; read-only on saved predictions; source: user-run script output)

Script outside the repository (scratchpad `rung3_threshold.py`, run with the repository .venv python): `dfcd03b6fdbbf5e04f47fd1623c451380994d8d87b8f814a9499de659d2a9084`. Output directory `analysis/herg_001_challenger_threshold_20261216`:

| File | SHA-256 |
|---|---|
| rung3_threshold_table.csv (9,912 distinct cutoffs) | `081c002cfc107690f85e12488980119c6f04360559594f11fdb461e481874d24` |
| rung3_member_manifest.csv (75 members: cell, repetition, fold, seed, arrays, checkpoint, split-manifest, encoder-state and embedding hashes, rung-1 reproduction diff) | `b91506dd87bf0e54af09c2a2e7641e7c4a896199c8197829428291e2ae83cb6d` |
| rung3_pooled_scores.csv | `aa55e08fa733a292594a0309dd1b7667ebf76065b172613808b0e53fbf6a3bda` |
| rung3_threshold_report.json | `d22231165caec05ff779692186540abdb98a6f450d07dbfaf7a953ad8c1b7130` |

An earlier run wrote the table with numpy-repr text in three columns; that directory was deleted before any use and rerun (other three files identical). Input hashes checked equal to the logged values: structures_dev `a01551df...`, folds `5ab0b08f...`, challenger config `404768e5...`, race predictions `6c8964d5...`, race summary `de382078...`, challenger script `9af82930...`, challenger summary `9b244062...`; run_state hashes and script hash matched. Results are in session report section 8; proposals only, nothing decided.

## D070 stage: test path and frozen-head config (written 2026-12-16, uncommitted; hashes on disk at recording; no run, no readback)

| File | SHA-256 |
|---|---|
| cyp/scripts/herg_challenger.py (with `test` subcommand and helpers) | `e71993f7a7fdfa22c1d92f5a04f66c7c9ed264f3d02a09ae0803d42d5c9a7eb0` |
| cyp/tests/test_herg_challenger.py | `e827b7eb0ddfcb22c54f4a4de1fe390eefaa2af00b6bee15c849debac25212b4` |
| cyp/artifacts/d068_herg/herg_head_rung3_v1.json | `c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a` |
| cyp/artifacts/d068_herg/herg_challenger_config_v1.json (unchanged) | `404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2` |
| cyp/scripts/herg_run.py (unchanged) | `6741ac8a36b571cb988c1d4395b55c97075ff3ffabb5fec9c8cd4e239f16ba86` |

Previous `herg_challenger.py` `9af829304c77b353718a29aeec862b27fa4e2cd2028381dff1fdcbfb5315d46b` is the version recorded in the dev run, summarize and threshold-check evidence above; the added code is the test mode and its helpers, with run and summarize logic unchanged. Previous test file hash `f5532906...`. Head config references dev table `rung3_threshold_table.csv` `081c002cfc107690f85e12488980119c6f04360559594f11fdb461e481874d24`. Results and behavior are in session report section 8.

## D070 dev-only timing rehearsal of the `test` mode, cell 0 (2026-12-16; user-run, interactive local CPU, no Slurm; source: printed JSON)

Host Miless-MacBook-Pro-10.local; 1 LightGBM thread, 1 torch thread; batch 256; reference tolerance 1e-5; LightGBM 4.7.0. Output directory `analysis/herg_001_sealed_timing_20261216`; output file hash not recorded. Hashes printed in the output, each equal to the value logged above:

| Item | SHA-256 |
|---|---|
| cyp/scripts/herg_challenger.py (equals the file on disk) | `e71993f7a7fdfa22c1d92f5a04f66c7c9ed264f3d02a09ae0803d42d5c9a7eb0` |
| herg_head_rung3_v1.json | `c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a` |
| herg_challenger_config_v1.json | `404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2` |
| rung3_threshold_table.csv (dev table) | `081c002cfc107690f85e12488980119c6f04360559594f11fdb461e481874d24` |

Results are in session report section 8. sealed_file_loaded false.

## D070 sealed scoring, rung 3 head (2026-12-16; user-run `herg_challenger.py test`, interactive local CPU, no Slurm; source: printed summary and files read from disk)

Host Miless-MacBook-Pro-10.local; 1 LightGBM thread, 1 torch thread; batch 256; reference tolerance 1e-5; LightGBM 4.7.0. Scored once. Output directory `analysis/herg_001_sealed_20261216`:

| File | SHA-256 |
|---|---|
| herg_sealed_summary.json | `bf66f8d8fd9975b2376807efb66bd1deed3e2d78255b17ba07468fea527c9289` |
| herg_sealed_ensemble.csv | `9f28fa5a7d47ed2fd1b5b107b5c23331f439899d2a210bdb97301f606e577924` |
| herg_sealed_member_probs.npy | `e6acb7d31ff43f0a818c8e557097aef4422ec7ad90d6932373519ef8d9c38910` |

Code and config hashes (each equal to the value logged above; the script equals the file on disk and the timing run):

| Item | SHA-256 |
|---|---|
| cyp/scripts/herg_challenger.py | `e71993f7a7fdfa22c1d92f5a04f66c7c9ed264f3d02a09ae0803d42d5c9a7eb0` |
| herg_head_rung3_v1.json | `c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a` |
| herg_challenger_config_v1.json | `404768e5becc6738b90d26f16a28cb58ea938b53148025293cd01340eefe2ac2` |
| rung3_threshold_table.csv (dev table) | `081c002cfc107690f85e12488980119c6f04360559594f11fdb461e481874d24` |

Sealed inputs verified by hash against the split `SHA256SUMS` (values equal the split table above):

| Input | SHA-256 |
|---|---|
| structures_holdout.csv | `557612aaa4f898f380d45a2ff458742f441f251d4cf033d31f5e30fbbee0757e` |
| structures_external_test_I.csv | `f0efced3e29996de80d16381eac0e424c7d1b09bb0d825415f3f5ee86a126a80` |
| structures_external_test_II.csv | `4a1a2e3187da74ad65a70f555492da2b7b29b057800e2cec7474b9a98e0e0efe` |
| structures_external_test_III.csv | `a95c0e576952554814aa9b264c4e0bf438c0ee7489f233b3f70cd5483b9df033` |

Total member seconds 1,249.9 (timing extrapolation 1,211.4). Results are in session report section 8.

## Not done

Overlap with the TDI training file and the unblinded OpenADMET files (deliberately not opened); any model work.

## Assay-type lookups and durable pins (2026-12-15)

Public read-only APIs queried by target; no Tripwire or user data sent. ChEMBL release 37 (2026-05-01); BindingDB queried live; results are indicative, not a reconstruction of the authors' inputs.

Durable pins (written 2026-12-15, uncommitted; every listed file verified OK against SHA256SUMS):
- `cyp/data/chembl37_herg_chembl240_ic50_2026-12-15/` (36 MB): page files act_0000 to act_0019 (19,130 IC50 activities for CHEMBL240; concatenation hash in the table below), chembl_status_at_pull.json (ChEMBL_37, released 2026-05-01), pull_chembl.py, chembl_herg_ic50_clean_derived.csv, PROVENANCE.txt, SHA256SUMS. The derived csv was built by scratchpad script audit4.py (hash at the top of this record), which is not stored in the pin.
- `cyp/data/bindingdb_herg_q12809_2026-12-15/` (5.7 MB): q12809_cutoff1e8.json (18,767 affinities; byte-identical to the scratchpad copy), response headers, PROVENANCE.txt, SHA256SUMS. Live query; no release identifier.

| Artifact | SHA-256 |
|---|---|
| ChEMBL pull, concatenation of 20 page files act_0000 to act_0019 in order | `a481868806596a8714bc86b0f92ca356d448645e4e270c7756348da4244e55ed` |
| chembl_herg_ic50_clean.csv | `c7b13a49df85e2230ed9bad819c4c04e07bef5ec85fb75f93527f6d0d02a2ff8` |
| BindingDB q12809_cutoff1e8.json (getLigandsByUniprots, Q12809) | `f7dfd01ed9541e9b4ab2fbbb636f99cff98013d4ffae705e53dea0e9f903ff72` |

Script hashes are in the table at the top. Numerical results are in section 5 of the session report. Additional detail: ChEMBL standard_type IC50 on CHEMBL240, 19,130 activities, 378 with a data-validity comment (not excluded); assay_type field B 16,198, T 2,649, F 237, A 46; heuristic classes electrophysiology 8,555, binding 5,660, other/unspecified 4,037, flux/fluorescence 878. BindingDB: 18,767 affinities, IC50 15,761 (all with DOI, 12,514 with PMID), cutoff 1e8; 7,116 file compounds matched on full InChIKey, "=" medians agree for 5,275 and disagree for 11 (train 6, test III 3, test I 1, test II 1). ChEMBL label disagreements 13 (train 5, test III 5, test I 2, test II 1); ChEMBL match by partition: training 7,981 of 12,620, test I 13 of 44, II 1 of 41, III 16 of 740.
