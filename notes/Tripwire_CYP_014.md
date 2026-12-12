# Tripwire-CYP-014 Session Log

**Date:** 2026-12-11 (opened)  
**Branch:** tripwire-extension  
**Archive:** none.  
**Supporting record:** `notes/Tripwire_CYP_014_supporting.md` (hashes and check detail).  
**Status:** Open. TDC data pulled and cross-checked. The dataset question is closed by D052 (approved 2026-12-11). D053 (approved 2026-12-11) fixes three items: CYP1A2 re-pooled and re-split by the project's own scaffold-grouped split, per-isoform winner selection, and dropping of the 61 unparsed CYP1A2 rows. D054 (approved 2026-12-11), as amended the same day (Amendment 1), fixes the challenger encoder as the frozen updated-T121 encoder (D015) with the frozen D038 TDI head, not fine-tuned on substrate data. D052 Amendment 1 (approved 2026-12-11) accepts the Ni et al. dataset license for this academic use and pins the challenger as one Chemprop head on the frozen updated-T121 encoder with four masked outputs (one per isoform). D055 (approved 2026-12-11) fixes the benchmark contract and split plan (four arms, one scaffold-grouped partition over the union, 75 members per isoform, member-to-checkpoint rule, one sealed test scoring per isoform winner); its approved scope is writing the code, config, tests and split artifacts. Done under it (user-run, 2026-12-11): the tests (22 passed), the split (section 4A), the one-member timing (section 4B) and the 75-member development race (section 4C; winners CYP1A2 C, CYP2C9 B, CYP2D6 C, CYP3A4 C). The winners are frozen in `substrate_winners_v1.json` (section 4D) and the sealed test was scored once (section 4E: test AUPRC CYP1A2 0.491, CYP2C9 0.249, CYP2D6 0.637, CYP3A4 0.762); no further test scoring or Slurm submission is authorized. The Ni et al. CYP1A2 data are pinned and cross-checked.

## 1. Purpose and starting state

Work: add a CYP substrate classifier to the CYP arm, one classifier per isoform. At opening the highest decision was D051 and the highest prior session log is `notes/Tripwire_CYP_013.md`.

Decision D052 (2026-12-11) fixes the isoforms (CYP1A2, CYP2C9, CYP2D6, CYP3A4) and one canonical source per isoform, with no blending: TDC Carbon-Mangels for 2C9, 2D6 and 3A4; Ni et al. 2025 for 1A2. It closes the dataset question and authorizes nothing else.

Plan, as fixed by D055 (2026-12-11): a four-arm race per isoform on the development matrix, with per-isoform AUPRC selection (D053): A, L2 logistic on the frozen updated-T121 embedding; B, LightGBM on Morgan ECFP4 (TDI arm3 settings); C, LightGBM on the frozen embedding (TDI arm2 settings); D, the shared four-output Chemprop head on the frozen encoder. Ties go to the simpler arm in the order A, B, C, D. One scaffold-grouped partition over the union of the four canonical sources holds out about 20 percent as the sealed test set; the rest is the development set with 5 x 5-fold grouped CV x 3 seeds, 75 members per isoform. Substrate member (r, f, s) uses the updated-T121 cell with the same repetition, fold and seed. Each isoform's winner scores the sealed test once as a 75-member ensemble mean. Full contract: D055. Illustrative feasibility (scratchpad `union.py`, not frozen): 2,521 union compounds in 1,267 scaffold groups; the CYP2C9 and CYP2D6 validation folds are noisy (smallest fold positives over 200 random draws, worst/median: CYP2C9 4/12, CYP2D6 3/14; CYP1A2 26/55; CYP3A4 11/32). Dev numbers are selection-biased; the sealed test score is the unbiased figure.

D054 (2026-12-11) with Amendment 1 (same day) fixes the challenger encoder: the frozen updated-T121 encoder (D015; production inhibition encoder; 150 member checkpoints from the 5 x 10 x 3 matrix; embedding dimension 600) with the frozen D038 TDI head, not fine-tuned on substrate data because the substrate sets are too small. The challenger form "a head on fixed embeddings, one per isoform" is superseded by D052 Amendment 1: one shared Chemprop head on the frozen encoder with four masked outputs (CYP1A2, CYP2C9, CYP2D6, CYP3A4), not four separate heads, because the label sets are too small to support separate heads and the shared head keeps cross-isoform signal. Races and the sealed test stay per isoform: each isoform's challenger score comes from its own output and is compared with that isoform's LightGBM baseline; any tiebreaker goes to the simpler model (D052 Amendment 1 sub-item, superseding the earlier tie-to-LightGBM wording for the race). Each isoform keeps one canonical label source. The logistic and LightGBM setups follow those of the TDI work (D038, `tdi_head_config_v3` and the race config). The logistic arm (logistic regression on the frozen embedding) is a competing third arm alongside the LightGBM baseline and the shared Chemprop head, following the D038 setup. The exact arm list and simplicity order are pending in the contract. The D022 fine-tuning recipe does not apply and the D022 CheMeleon fine-tuned encoder (not preferred per D023) is not used; existing inhibition, TDI and PXR encoders, checkpoints and heads are untouched and hash-verified. The original D054 wording (frozen pretrained CheMeleon encoder, no inhibition-trained weights) was a misreading of the intent and is superseded by the amendment; the earlier-proposed full fine-tune with D022 settings was not approved.

Noted consequences (not decisions): the encoders were trained on inhibition labels for the training pool, which overlaps about 90 to 140 substrate compounds per isoform (including some in the pool's spent internal-test partition); this is representation overlap, not substrate-label leakage, and the report will give a with-overlap versus without-overlap AUPRC diagnostic. The comparison is inhibition-pretrained embeddings versus a Morgan fingerprint, not a pure model-class comparison. The mapping of the 75 substrate development-matrix members (5 x 5 x 3) to the 150 checkpoints needs a fixed rule in the pending split proposal. Shared-head hyperparameters and training recipe are pending.

## 2. Data pull (2026-12-11, completed)

Source: Therapeutics Data Commons (TDC) substrate sets (Carbon-Mangels) on Harvard Dataverse, located through PyTDC 1.1.15 metadata ids. Dataverse dataset version id 501722 (file version 1, lastUpdateTime 2025-08-27T12:05:20Z). Local interactive downloads only; no Slurm. Files are in `cyp/data/tdc_cyp_substrate_carbonmangels_2026-12-11/` (`PROVENANCE.txt`, `SHA256SUMS`); the md5 of each served file equals the server ETag. SHA-256 values are in the supporting record.

| Isoform | Rows | Positives | Prevalence |
|---|---|---|---|
| CYP2C9 | 669 | 141 | 21.1% |
| CYP2D6 | 667 | 191 | 28.6% |
| CYP3A4 | 670 | 355 | 53.0% |

- All SMILES parse.
- CYP1A2: TDC has no CYP1A2 substrate set (PyTDC 1.1.15 metadata lists only 2C9, 2D6, 3A4). The original Carbon-Mangels paper could not be read (publisher access blocked), so whether it holds a CYP1A2 set is unverified. D052 selects Ni et al. 2025 (Scientific Data; Figshare article 26630515) as the CYP1A2 source (CC BY-NC-ND 4.0 article; dataset license unconfirmed); the CYPstrate core set (296 substrates, 1,428 non-substrates; CC BY 4.0) was considered and not chosen. These data were pinned and cross-checked afterwards (section 3A).
- Duplicates within each set: 3 duplicate canonical-SMILES/full-InChIKey pairs (sulfamoxol/sulfatroxazole, levofloxacin/ofloxacin, bupivacaine/levobupivacaine); 4 duplicate InChIKey-connectivity (first 14 characters) pairs (adds betamethasone/dexamethasone).
- Label conflicts: CYP2D6 bupivacaine = 1 versus levobupivacaine = 0 (in `cyp2d6_substrate_carbonmangels.tab` the two rows have the byte-identical SMILES `CCCCN1CCCC[C@H]1C(=O)Nc1c(C)cccc1C`, hence the identical full InChIKey LEBVLXFERQHONN-INIZCTEOSA-N, with labels 1 and 0; this is the one identical-full-InChIKey label conflict). CYP3A4 betamethasone 0 versus dexamethasone 1 are connectivity-only duplicates (stereoisomers).
- Across isoforms: 672 unique compounds by InChIKey connectivity (673 by full InChIKey); 655 compounds are in all three sets; pairwise shared 658 to 661.

## 3. Structure cross-check against challenge material (2026-12-11)

Structures only. No TDI or other label files were read, and the sealed TDI test file was not opened (D039). The 750 challenge structures came from `cyp-challenge-TEST-BLINDED.csv`. Matching by RDKit 2026.03.6 InChIKey. Cross-check scripts ran from the session scratchpad (`scratchpad/xcheck.py`, overlap rows `scratchpad/overlap_rows.csv`), not in the repository.

TDC rows matched in reference sets (exact SMILES / canonical SMILES / full InChIKey / connectivity block):

| Isoform | Pool 4,905 (`cyp-challenge-TRAIN_inhibition.csv`) | Challenge 750 | PXR 513 (`pxr-challenge_TEST_BLINDED.csv`) |
|---|---|---|---|
| CYP2C9 | 6 / 83 / 86 / 132 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| CYP2D6 | 6 / 82 / 85 / 131 | 0 | 0 |
| CYP3A4 | 6 / 83 / 86 / 132 | 0 | 0 |

Pool connectivity matches by the pool's frozen partition (`molecule_split_assignments.csv`):

| Isoform | Train | Validation | Test |
|---|---|---|---|
| CYP2C9 | 88 | 18 | 26 |
| CYP2D6 | 87 | 18 | 26 |
| CYP3A4 | 88 | 18 | 26 |

Positive TDC rows among the pool-matched compounds: CYP2C9 27, CYP2D6 58, CYP3A4 77.

## 3A. CYP1A2 source pin and cross-check, Ni et al. 2025 (2026-12-11, completed)

Source: Figshare article 26630515 version 4 (published 2025-03-28; DOI 10.6084/m9.figshare.26630515.v4), pinned in `cyp/data/ni2025_cyp1a2_substrate_figshare26630515_v4_2026-12-11/` (`PROVENANCE.txt`, `SHA256SUMS`); file md5 values match Figshare; SHA-256 values are in the supporting record. The Figshare API reports no dataset license (null), so the license remains unconfirmed (the article is CC BY-NC-ND 4.0). Columns: Name, SMILES, Label, Source. This resolves the pinning limitation stated in D052; the D052 text is unchanged (editing it would modify an existing decisions-log entry).

Composition (provided pre-split):

| Set | Rows | Positives | Prevalence |
|---|---|---|---|
| Provided train | 1,996 | 490 | 24.5% |
| Provided test | 345 | 56 | 16.2% |
| Pooled | 2,341 | 546 | 23.3% |

Rows by source: Holmer 1,364 (144 positive), Yamashita 505 (105), DrugBank 305 (198), CYP Knowledgebase 93 (53), SuperCYP 29 (19), Siyang_Tian 21 (21), others small.

Quality:
- 61 rows (all Holmer, all non-substrates, acyl-CoA-type phosphorus-hydride SMILES) fail RDKit parsing, leaving 2,280 parsed rows with 546 positives.
- 35 duplicated names; 0 duplicate exact SMILES, but 75 duplicate full InChIKeys and 76 duplicate connectivity blocks; 1 label conflict among identical full InChIKeys.
- 4 compounds appear in both the provided train and test files.
- 1,130 Bemis-Murcko scaffolds among parsed rows (acyclic 351, benzene 167, coumarin 25).

Structure cross-check (structures only, parsed rows matched):
- Pool 4,905: exact 3, canonical 90, full InChIKey 96, connectivity 143. Matched compounds by frozen pool partition: train 95, validation 20, test 28; 72 positive rows among the matched.
- Challenge 750: 0 on all four match levels. PXR 513: 0 on all four.
- Informational overlap with the TDC sets (sources not blended): full InChIKey 184 (CYP2C9), 183 (CYP2D6), 182 (CYP3A4); connectivity 413, 412, 414.

Decisions on this source (D053, 2026-12-11):
- The provided train and test files are re-pooled and re-split by the project's own scaffold-grouped split (approach of D014); the provided partition is not used. Basis (illustrative, scratchpad check `nn.py`, Morgan radius 2, 2048 bits): provided test rows have median nearest-neighbor Tanimoto 0.56 to training, 27% with a neighbor at or above 0.7, and 65% sharing a Bemis-Murcko scaffold with training, versus 0.39, 10% and 0% for a scaffold-grouped holdout of the same pooled data. The files also share 4 compounds and differ in prevalence (24.5% versus 16.2%). The exact construction is part of the pending split proposal.
- The 61 unparsed rows are dropped, leaving 2,280 parsed rows with 546 positives.
- The unconfirmed dataset license (article CC BY-NC-ND 4.0, Figshare license null) is accepted for this academic use by D052 Amendment 1, which closes this item.

No split or run has been performed.

## 4. Structure statistics (informational, for the pending split proposal)

- Butina clustering at Tanimoto 0.7 (Morgan radius 2, 2048 bits): about 606 to 608 clusters per isoform for about 667 to 670 compounds, 562 to 564 singletons, largest cluster 5. The set is near-degenerate at this threshold, as in the D014 PXR finding.
- Bemis-Murcko scaffolds (no chirality): 450 to 453 per isoform; largest groups benzene (53 to 54) and acyclic (21).
- Illustrative feasibility draw (not a frozen split): union 672 compounds in 455 scaffold groups; holding out about 20% of small scaffold groups as test (135 compounds) leaves a development set of 537 compounds. Minimum validation-fold positives in development under random scaffold-group assignment, worst / median over 200 draws:

| Isoform | k = 5 | k = 10 |
|---|---|---|
| CYP2C9 | 10 / 17 | 2 / 6 |
| CYP2D6 | 14 / 21 | 4 / 8 |
| CYP3A4 | 35 / 45 | 14 / 20 |

At k = 10 the CYP2C9 and CYP2D6 validation folds can fall to very few positives.

## 4A. D055 split run (2026-12-11, completed)

User-run `sub_run.py split` with the frozen config (SHA-256 `49da5abd...`; hashes in the supporting record). Output: `analysis/cyp_014_substrate_split_20261211/` (`split_report.md`, `split_report.json`, `dev_fold_support.csv`, `SHA256SUMS`, `structures_dev.csv`, `structures_test.csv`, `dev_fold_assignments.csv`, `compounds.csv`); the output files were re-hashed on disk and match `SHA256SUMS`. Evidence lives in this checkout; no log file was kept for the run.

Union: 2,753 structures, 2,521 compounds, 1,622 scaffold groups. Test 506 compounds; development 2,015.

| Isoform | Kept (positives) | Dev (positives) | Test (positives) |
|---|---|---|---|
| CYP1A2 | 2,264 (534) | 1,807 (460) | 457 (74) |
| CYP2C9 | 666 (141) | 535 (115) | 131 (26) |
| CYP2D6 | 663 (190) | 530 (154) | 133 (36) |
| CYP3A4 | 667 (354) | 534 (277) | 133 (77) |

The kept counts equal the earlier illustrative `union.py` figures. Drops: CYP1A2 61 unparseable (0 positive), 14 same-label duplicates collapsed (11 positive), 2 rows in a conflicting-label same-InChIKey pair (1 positive); CYP2C9 3 duplicates (0 positive); CYP2D6 2 duplicates (0), 2 conflicting rows (1 positive); CYP3A4 3 duplicates (1 positive).

Development validation folds (25 per isoform), n and positives:

| Isoform | Fold n | Fold positives (median) |
|---|---|---|
| CYP1A2 | 332 to 445 | 65 to 141 (88) |
| CYP2C9 | 85 to 145 | 15 to 31 (23) |
| CYP2D6 | 85 to 144 | 17 to 48 (31) |
| CYP3A4 | 85 to 142 | 36 to 76 (54) |

No fold lacked a class; the stop condition did not fire. Inhibition-pool overlap by connectivity block: 149 development compounds and 26 test compounds.

Observation (not a decision): the largest scaffold group is benzene (`c1ccccc1`, 178 compounds), kept whole in development, so one validation fold per repetition holds all 178 and is larger (repetition 5 fold 3: 491 compounds against about 380 in the others; repetition 4 fold 3: 474), and the member trained for that fold never sees the benzene scaffold. Other large groups: coumarin 25, steroid-type 22, indole 19. The RDKit "explicit valence for atom P, 7" warnings in the run output come from the 61 unparseable acyl-CoA-type phosphorus SMILES (all dropped non-substrates) and are benign.

Decision (2026-12-11, within D055 scope; dated note under the D055 split item): the split from this run is kept as is, including the 178-compound benzene scaffold group staying whole in development, so one validation fold per repetition holds it. No finer grouping is used. The frozen config (`49da5abd...`) and the four split artifacts stay as hashed.

## 4B. One-member local timing (2026-12-11, completed)

User-run `sub_run.py race --timing-only-cell 0` on CPU (local interactive, no Slurm; batch size 256, reference tolerance 1e-5, one LightGBM thread, one torch thread, LightGBM 4.7.0, requested wall 7,200 s as the D038 reference value). Evidence: `analysis/cyp_014_substrate_race_timing_20261211_t1/substrate_timing_cell_000.json` (hashes and detail in the supporting record).

| Step (cell 0, one member) | Seconds |
|---|---|
| Build | 1.46 |
| Reference gate | 0.40 |
| Embed (2,192 structures, 600 dims) | 1.84 |
| Heads (all arms, four isoforms) | 13.33 |
| Member total | 17.06 |

Extrapolated to 75 members: 1,279.6 s (21.3 min), 17.8 percent of the 7,200 s reference; fits (a straight multiple, not a guarantee). Reference gate: 560 comparisons, maximum absolute difference 9.19e-07, within the 1e-5 tolerance. The encoder state hash equals that of the D038 timing runs for the same cell. Input and code hashes matched the logged values, and `test_file_loaded` was false. The full race has not been run.

Process note (not a decision): a first attempt with 4 LightGBM threads hung. The same 4-versus-1 thread difference occurred in the D038 race timing (a suspected macOS OpenMP conflict between LightGBM and PyTorch, never confirmed by traceback). The run with one LightGBM thread and one torch thread completed, matching the D038 race's recorded `lgbm_threads` 1.

## 4C. D055 75-member development race (2026-12-11, completed)

User-run on CPU (one LightGBM thread, one torch thread, LightGBM 4.7.0); 75 members, 1,350 s total member time (the timing run extrapolated 1,280 s); `test_file_loaded` false; all 75 members defined for every arm. Evidence: `analysis/cyp_014_substrate_race_20261211/` (`substrate_race_summary.json`, `substrate_race_member_metrics.csv`, `substrate_race_val_predictions.csv`); input and script hashes equal the logged values (supporting record, which also holds the shasum-verified output hashes).

Mean per-member validation AUPRC over 75 members (selection-biased; mean prevalence in brackets). Arms: A logistic on embedding, B LightGBM on ECFP4, C LightGBM on embedding, D shared four-output head.

| Isoform [prevalence] | A | B | C | D | Winner |
|---|---|---|---|---|---|
| CYP1A2 [0.253] | 0.560 | 0.627 | 0.641 | 0.574 | C |
| CYP2C9 [0.216] | 0.402 | 0.423 | 0.410 | 0.357 | B |
| CYP2D6 [0.287] | 0.587 | 0.584 | 0.602 | 0.551 | C |
| CYP3A4 [0.519] | 0.661 | 0.675 | 0.686 | 0.646 | C |

Winners follow the pre-set rule (highest mean; an exact tie goes to the simpler arm). Arm A selected L2 by mean AUPRC with none at a grid edge: CYP1A2 10, CYP2C9 1000, CYP2D6 1000, CYP3A4 100. Mean AUROC of the winners: CYP1A2 0.839, CYP2C9 0.684, CYP2D6 0.775, CYP3A4 0.661.

Paired AUPRC difference versus arm A, mean (members better out of 75):

| Isoform | B | C | D |
|---|---|---|---|
| CYP1A2 | +0.067 (73) | +0.081 (74) | +0.014 (44) |
| CYP2C9 | +0.021 (48) | +0.008 (42) | -0.045 (21) |
| CYP2D6 | -0.003 (35) | +0.015 (45) | -0.036 (23) |
| CYP3A4 | +0.014 (46) | +0.026 (53) | -0.015 (27) |

The challenger (arm D, shared head) won no isoform and is below arm A on CYP2C9, CYP2D6 and CYP3A4.

Pool-overlap diagnostic (AUPRC excluding compounds overlapping the inhibition pool; diagnostic only, not used for selection), winners' means: CYP1A2 C 0.641 to 0.632; CYP2C9 B 0.423 to 0.422; CYP2D6 C 0.602 to 0.579 (arm A 0.587 to 0.579, so C's lead over A vanishes at three decimals); CYP3A4 C 0.686 to 0.671.

Arm D training diagnostic (shared head, same for all isoforms): best epoch minimum 1, median 10, maximum 49; epochs run median 30; 6 of 75 members ran the full 50. Hypothesis only, not tested: the head peaks near the end of the 10-epoch warmup and then overfits.

Boundary: development-matrix numbers are selection-biased (best of grid and best of arms); only the sealed test score is unbiased. At the time of the race no winners config had been frozen and no test scoring had been run (superseded by sections 4D and 4E).

## 4D. Frozen winners (2026-12-11)

Decision (within D055 scope; the selection rule was set before the race): the per-isoform winners of the development race are frozen in `cyp/artifacts/d055_substrate/substrate_winners_v1.json` (SHA-256 in the supporting record), with the winning model stated by name.

| Isoform | Winner |
|---|---|
| CYP1A2 | Arm C: LightGBM classifier on the 600-dimensional frozen updated-T121 encoder embedding (TDI arm 2 parameters, 300 trees) |
| CYP2C9 | Arm B: LightGBM classifier on Morgan ECFP4 fingerprints, radius 2, 2048 bits (TDI arm 3 parameters, 300 trees) |
| CYP2D6 | Arm C (same model as CYP1A2) |
| CYP3A4 | Arm C (same model as CYP1A2) |

LightGBM parameters: binary objective, 300 estimators, learning rate 0.03, 15 leaves, max depth 4, min child samples 20, subsample 0.8 every iteration, colsample 0.3, reg_lambda 5, deterministic, row-wise. The file carries a race provenance block (race output and input hashes, the selection-biased mean AUPRC table, and arm A's selected L2 values recorded as not winners). A script check confirmed that the winners and mean table in the file equal the race summary's selection block exactly. The file authorizes no test scoring; the test table has not been read. D055 carries a dated note.

## 4E. Sealed test scoring of the frozen winners (2026-12-11, completed once)

User-run once (explicit call for the test step): `sub_run.py test` with `--authorize-inference --authorize-test-scoring`, CPU, one LightGBM thread and one torch thread. Evidence: `analysis/cyp_014_substrate_test_20261211/` (`substrate_test_summary.json` read on disk and matching the pasted output; output hashes in the supporting record). 75 members; code, winners config (`58f037ee...`) and test structures hashes matched; maximum reference-gate difference over the 75 members 1.20e-06 (tolerance 1e-5). The 75-member ensemble mean is the unbiased single scoring; the dev-race mean AUPRC (selection-biased) is shown for comparison.

| Isoform (winner) | n / positives / prevalence | Test AUPRC | Test AUROC | Dev-race mean AUPRC |
|---|---|---|---|---|
| CYP1A2 (arm C, LightGBM on embedding) | 457 / 74 / 0.162 | 0.491 | 0.838 | 0.641 |
| CYP2C9 (arm B, LightGBM on ECFP4) | 131 / 26 / 0.198 | 0.249 | 0.598 | 0.423 |
| CYP2D6 (arm C) | 133 / 36 / 0.271 | 0.637 | 0.794 | 0.602 |
| CYP3A4 (arm C) | 133 / 77 / 0.579 | 0.762 | 0.765 | 0.686 |

Excluding inhibition-pool-overlap compounds (diagnostic): CYP1A2 n 438, AUPRC 0.477, AUROC 0.841; CYP2C9 n 111, 0.251, 0.596; CYP2D6 n 112, 0.639, 0.807; CYP3A4 n 112, 0.761, 0.779.

Per-member test AUPRC mean (sd): CYP1A2 0.466 (0.024), CYP2C9 0.251 (0.015), CYP2D6 0.585 (0.041), CYP3A4 0.754 (0.020); all 75 members defined for every isoform.

Prevalence, dev versus test: CYP1A2 0.25 versus 0.16; CYP2C9 0.22 versus 0.20; CYP2D6 0.29 versus 0.27; CYP3A4 0.52 versus 0.58.

Observations (not decisions): CYP2C9 test AUPRC 0.249 is only slightly above its prevalence 0.198 (AUROC 0.598), with 26 test positives. The CYP1A2 AUPRC fall from the dev mean tracks the prevalence drop; its AUROC (0.838) equals the dev AUROC (0.839). The test was scored once; no repeat run, and no further test scoring is authorized.

## 5. Claim boundary

The benchmark contract and split plan are approved (D055). The split artifacts exist (section 4A), the one-member timing and the development race have been run (sections 4B and 4C), the winners are frozen (4D), and the sealed test was scored once (4E); no further test scoring is authorized. The pool overlap in section 3 means the substrate sets are not independent of the frozen CYP inhibition partition; D055 handles it by a with/without-overlap AUPRC diagnostic, and the encoders are not changed.

## 6. Stopping point

TDC data are preserved and cross-checked locally; the dataset question is closed by D052, and D054 (Amendment 1) fixes the challenger as a head on the frozen updated-T121 encoder. The Ni et al. CYP1A2 data are pinned and cross-checked (section 3A). The benchmark contract, split plan, shared-head recipe and member-to-checkpoint rule are approved as D055. Approved scope: writing the code, config, tests and split artifacts, and preparing the commands for local timing.

Implementation state (2026-12-11): the code, config and tests are written and uncommitted (hashes in the supporting record): `cyp/scripts/sub_data.py`, `cyp/scripts/sub_head.py`, `cyp/scripts/sub_run.py`, `cyp/tests/test_substrate_pipeline.py` and `cyp/artifacts/d055_substrate/substrate_config_v1.json`. Tests and split have been run (below); timing and race have not. Design: `sub_run.py` has subcommands `split` (no model), `race` (development matrix only; never takes a test path) and `test` (a separate authorized step that needs the frozen winners config and an authorization flag). It reuses the `tdi_run` helpers, `tdi_arms`, `tdi_head` and the TDI reference gate. Arm D is a one-hidden-layer FFN (2000 hidden units, dropout 0.4) with four masked outputs, Adam, batch size 16, a Noam-shaped schedule, 50 epochs and patience 20. Split construction: acyclic structures are singleton scaffold groups and scaffold groups of 8 or more compounds go to development; this differs slightly from the illustrative `union.py` draw, which treated all acyclic structures as one large development group, so the split report numbers could differ from the illustrative ones in section 1 (the kept counts turned out equal; see section 4A). The `split` command stops if any development validation fold lacks a class for an isoform. Split seeds are 20261211 (test) and 20261212 plus the repetition index (folds), chosen as dates and not tuned. The user runs all commands.

First test run (user-run `sh scripts/run_tests.sh cyp/tests/test_substrate_pipeline.py`, against the earlier test-file hash): 21 passed, 1 failed. The failure was `test_shared_head_learns_a_simple_signal_and_is_reproducible` at its AUROC assertion (0.787 against a 0.8 bar); the reproducibility assertion directly above it passed. Cause: a test-fixture problem, not a head defect; the synthetic run (8 epochs) never left the 10-epoch learning-rate warmup of the real schedule. The test was edited the same day within the approved test scope to a constant learning rate 5e-3, 30 epochs, patience 30, with a comment; the schedule shape keeps its own passing test. Rerun against the edited test file (SHA-256 `76110e97...`, supporting record): all 22 tests passed (user-run `sh scripts/run_tests.sh`; reported in chat, no log file). The split run is in section 4A. Timing and race have not been run.

The one-member local timing run (section 4B) and the 75-member development race (section 4C) are complete. Winners by the pre-set rule: CYP1A2 C, CYP2C9 B, CYP2D6 C, CYP3A4 C. The winners config is frozen (section 4D) and the sealed test was scored once (section 4E; results there). No further test scoring is authorized. No next step is defined in the records.

Not authorized: any race or test run, any Slurm submission, reading any TDI label file, changes to existing encoders, checkpoints or heads, and scoring the test partition before winners are frozen.
