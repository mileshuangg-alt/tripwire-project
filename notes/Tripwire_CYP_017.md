# Tripwire-CYP-017 Session Log

**Date:** 2026-12-16 (opened); closed 2026-12-17  
**Branch:** tripwire-extension (exploratory branch; nothing goes to main; no merge into main before Stanford finishes grading)  
**Archive:** `notes/archive/Tripwire_CYP_017_archive_20261217.md` (report before the 2026-12-17 restructuring; its sections 2, 6 to 8 and 12 are superseded by sections 2, 6, 7, 8 and 11 below (the archive's claim-boundary section was removed from the live report on closing); no entry in `notes/Decisions.md` cites its section numbers). The supporting record has the matching archive `notes/archive/Tripwire_CYP_017_supporting_archive_20261217.md`. The archive copies were written from the live text without a shell, so their SHA-256 equality with the originals was not computed.  
**Supporting record:** `notes/Tripwire_CYP_017_supporting.md` (hashes and check-by-check evidence).  
**Status:** Closed on declaration, 2026-12-17. D072 (Approved, 2026-12-16) and its dated notes (2026-12-17) cover a victim-side P-gp substrate head built on the pinned Esposito set. The protected-set purge, rebuilt split, development race (arm C), dev-tuned floor 0.86 and minimum count 42 with cutoff 0.6590085246666668, pinned 75-member scorer, label-free holdout scoring and one descriptive holdout evaluation (precision 0.8043, recall 0.8740, FPR 0.3293; no pass/fail rule) are complete (sections 6 to 9.7). The overlap audit is INCOMPLETE (section 7). No report wiring; nothing is committed. Carried-forward open items: section 11.

## 1. Purpose and starting state

Purpose: a victim-side P-gp substrate head, so that a future report may add a possible transporter-interaction note when the perpetrator is flagged as a P-gp inhibitor and the affected drug is predicted a substrate. No exposure estimate, no verdict change, no report wiring. At opening the highest decision is D071 and the prior CYP session log is `notes/Tripwire_CYP_016.md`. The TDI test labels remain sealed; none was opened.

## 2. Decision D072 (Approved, 2026-12-16; scope planning and prefit only) and its 2026-12-17 notes

Decision text is in `notes/Decisions.md`. In brief: Esposito et al. 2020 (JCIM 60:4730) si_002 as the only source; D055 hygiene with expected counts 1,115 deposited, 25 same-label duplicates collapsed, 2 conflict rows removed, clean set 1,088 (703 substrates, 385 non-substrates); the saved D055/D056 split with the repository allocator and seeds; four comparators A to D ranked by mean development AUPRC; stop before inference, fitting, cutoff choice, job submission, sealed labels and report wiring. The precision floor and minimum flagged count are not set and are decided at the prefit review.

First 2026-12-17 note (Approved; data preparation and split only): removal before the split of every Esposito row whose connectivity block matches a protected test (CYP substrate 014, P-gp inhibition 015 v1, PPB 016, hERG 001), union deduplicated; hERG external sets and the TDI test checked only against permitted structure-only manifests, with unchecked sets named and the audit marked incomplete; reserved reference compounds kept out of training; PXR, qHTS and ActFound added to the structure-only training-pool audit; dev, holdout and folds rebuilt with the same splitter and seeds.

Later 2026-12-17 note (Approved; same scope): (1) the 36-drug inhibition panel stays reserved and is not a source of substrate negatives; (2) a 38-drug candidate counts as a positive only if a checked source states P-gp substrate status, and aliskiren stays reserved and is reported separately as a disagreement; (3) the PXR blinded test is a protected test, the PXR dose-response-curve file is audited only if it contributed to a checkpoint in scope, and ActFound is out of scope; (4) hERG external sets are checked only where membership is verifiable without sealed labels; (5) TDI test equivalence with the 750 blinded challenge structures must be verified from recorded provenance or a structure-only manifest, and until then zero overlap is a proxy check only; (6) the 8 hERG external overlaps are report only, with no purge, no split change and no relabeling. These replace the earlier interpretation assumptions (a) "no contested note", (c) the TDI stand-in and (d) PXR report-only. Assumption (b) (36-drug panel matches purged) stands.

Prefit-review note (Approved; scope the cutoff procedure only): the precision floor and the minimum flagged count remain OPEN; 0.85 and 42 are proposals only and bind nothing. This does not authorize a fit and does not clear any outstanding prefit check. After a separately approved race, the winning arm's saved out-of-fold development predictions give a tradeoff table (exact score cutoff, distinct flagged count, precision, recall, false-positive rate); the floor and count are then chosen from it and recorded as development-tuned, as for hERG, not preregistered. The cutoff maximizes development recall while meeting both constraints; if none qualifies the head stays research-only. The holdout (209 structures, 206 compounds) stays sealed until the model and cutoff are locked and scoring is separately approved, and is not used to choose the floor, count or cutoff. `pgpsub_run.py` has no table-only mode by design; writing one needs a separate approval. (Superseded by the tradeoff-table note below: floor 0.86 and count 42 were set after review of the table, section 9.3.) Review document: `analysis/cyp_017_pgpsub_prefit_review_20261217.md` (hash in the supporting record); the earlier version proposing 0.85 and 42 is superseded.

Interpretation made by the assistant, not separately decided (an explicit decision entry is required if it should change): evidence tiers for the 38-drug list; the headline tier is a checked source stating substrate status unhedged, including FDA table footnotes and in vitro label statements, and the headline tier is what is reserved.

## 3. Code, tests and config

- `cyp/scripts/pgpsub_data.py`: data loading, hygiene, split and overlap code, with `purge_by_blocks`, `reserved_candidate_blocks`, `reference_check_set` and the kinds `reserved_reference` and `other_test_structures`.
- `cyp/scripts/pgpsub_run.py`: modes split, gate, race, tradeoff (development tradeoff table), and fit-heads, score-holdout and evaluate (section 9.4; written 2026-12-17; `fit-heads` run on development data, section 9.5; `score-holdout` run label-free, section 9.6, with `OMP_NUM_THREADS=1`; `evaluate` run once, section 9.7), with `--smoke-cell` and `--timing-only-cell`; no threshold mode and no test mode. Purge before the split, extra protected and report-only structure files, a stop on remaining overlap, and `purge_detail.csv`.
- `cyp/tests/test_pgpsub_pipeline.py`: 41 tests pass (`sh scripts/run_tests.sh cyp/tests/test_pgpsub_pipeline.py`).
- `cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json`: Esposito pin, columns id `CMPD_CHEMBLID`, smiles `smiles`, label `class_labels`, ER `ER_avg`; label map 0 to 0 and 1 to 1; license `permits_use` true. Split block equals the saved `substrate_config_v1.json` and `pgp_config_v1.json` (test seed 20261211, fold seed base 20261212); arm B and C parameters and the shared head equal `pgp_config_v1.json`; arm A is class-weighted (balanced). Training pools include PXR train x5 and qHTS v2. `reserve_rule` is `evidence_tier_headline` tied to the evidence file hash. The PXR blinded test is a protected structure file (512 unique blocks of 513 rows); hERG external partitions are report-only via the pinned label-free partition map; `proxy_checks` and `out_of_scope` lists were added and `not_checked` is now empty.

Existing pipeline files outside these are unchanged. Hashes are in the supporting record.

## 4. Source data

The supplement was previously blocked (HTTP 403, publisher bot challenge, not bypassed). It was then supplied by a manual browser save: archive `ci0c00525_si_002.zip`, 7,469,762 bytes, SHA-256 matching the value supplied. The data file `Supplementary_Materials/public_dataset_human_pgp_1114_compounds.csv` was extracted unchanged (101,018 bytes) and pinned in `cyp/data/esposito_pgp_substrate_si002_2026-12-17/` with `PROVENANCE.txt` and `SHA256SUMS`; the archive is not stored.

- Attribution: Esposito, Wang, Lange, Oellien, Riniker, J. Chem. Inf. Model. 2020, doi 10.1021/acs.jcim.0c00525.
- Item: https://acs.figshare.com/articles/dataset/Combining_Machine_Learning_and_Molecular_Dynamics_to_Predict_P_Glycoprotein_Substrates/12841135
- License: CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/) as listed on the deposit; supplied in the task instruction, the deposit page was not fetched by the session.
- Columns: `CMPD_CHEMBLID`, `smiles`, `ER_avg`, `ER_std`, `ER_max`, `ER_min`, `class_labels`.
- The supplement text stating the efflux-ratio (ER) orientation was not read; orientation was checked from the data only.

## 5. Real-data cleaning (D055 hygiene)

Output: `analysis/cyp_017_pgpsub_split_20261217/` (hashes verified against its `SHA256SUMS`).

- 1,115 deposited rows (720 label 1, 395 label 0), 0 unparseable.
- ER check consistent: substrates ER at least 5.0, non-substrates ER at most 1.0, none missing.
- 25 same-label rows collapsed by full InChIKey (16 substrates; 15 groups).
- 2 conflict rows removed (CHEMBL1089302 and CHEMBL1089502, one label each).
- Kept 1,088 (703 substrates, 385 non-substrates). All reconciliation counts match the D072 expectations.
- Review flag: CHEMBL634 (alfentanil) is present with ER_avg 1,100,000 and label 1; kept unchanged and logged. The ER value is orders of magnitude above any other recorded ER scale. Open review item; an explicit decision entry is required for any treatment.

## 6. Purge and purged split

### 6.1 Superseded pre-purge split

The first split (`analysis/cyp_017_pgpsub_split_20261217/`, kept on disk) was built on all 1,088 cleaned rows with no purge: 1,083 compounds in 712 groups, holdout 218 structures, development 870 structures, 25 folds. It is superseded by the purged split and is not used.

### 6.2 Purge (before the split)

Starting from the 1,088 cleaned rows; labels kept, CHEMBL634 kept with its review flag. Matches by connectivity block:

| Source | Unique blocks | Rows | Substrates / non-substrates |
|---|---|---|---|
| CYP substrate 014 sealed | 2 | 2 | 1 / 1 |
| P-gp inhibition 015 v1 sealed | 15 | 15 | 14 / 1 |
| PPB 016 sealed | 4 | 4 | 2 / 2 |
| hERG 001 sealed | 27 | 27 | 12 / 15 |
| Blinded challenge structures (TDI proxy, section 7) | 0 | 0 | 0 / 0 |
| PXR blinded test (protected) | 0 | 0 | 0 / 0 |
| 36-drug panel | 7 | 7 | 4 / 3 |
| Headline candidate positives reserved (section 8) | 5 | 5 | 4 / 1 |

Per-source blocks sum to 60; the union is 55 unique blocks (5 shared hits counted once); 55 rows removed (33 substrates, 22 non-substrates). After the purge: 1,033 rows (670 substrates, 363 non-substrates).

### 6.3 Rebuilt split

Output: `analysis/cyp_017_pgpsub_split_purged_20261217/`, rerun with the final config as `analysis/cyp_017_pgpsub_split_evidence_20261217/` (9 of 9 `SHA256SUMS` lines verified). The rerun's split files (structures_dev, structures_holdout, dev_fold_assignments, compounds, dev_fold_support) are byte-identical to the purged split, so the split did not change; only the report files and the source label in `purge_detail` differ. Same splitter and seeds (test seed 20261211, fold seed base 20261212, large-group minimum 8, test fraction 0.2); no label stratification.

- 1,028 compounds, 669 groups (547 development, 122 holdout; 11 large groups, all in development).
- Development: 824 structures (543 substrates, 281 non-substrates; prevalence 0.659). Holdout: 209 structures (127 substrates, 82 non-substrates; prevalence 0.608).
- 25 grouped development folds (5 by 5): validation sets of 162 to 172 structures, 95 to 122 substrates, 45 to 72 non-substrates, 89 to 127 groups. Both classes are present in every validation and training fold; smallest training fold 421 substrates and 209 non-substrates.
- No block or group crosses development/holdout. Remaining overlap is 0 with every purged source: the four sealed manifests (506, 235, 318 and 2,061 sealed blocks), the blinded challenge structures, the PXR blinded test, the 36-drug panel and the headline candidates.

## 7. Overlap audit (report only; not purged except as in section 6.2)

Training pools, new compounds remaining in the purged set, development / holdout:

| Set | Dev / holdout |
|---|---|
| CYP inhibition pool | 9 / 0 |
| TDI train release | 10 / 0 |
| PXR TRAIN | 6 / 1 |
| PXR counter-assay | 6 / 1 |
| PXR single-concentration | 16 / 1 |
| PXR htchem libraries | 0 / 0 |
| PXR 96-compound | 0 / 0 |
| qHTS v2 | 13 / 2 |
| 014 development parts | 24 / 2 |
| 015 development parts | 27 / 5 |
| 016 development parts | 14 / 3 |
| hERG 001 development parts | 56 / 31 |

hERG external sets (new overlap; decided report only, no purge, no split change, no relabeling): membership from the pinned label-free partition map (external I / II / III = 44 / 41 / 740 rows; 43 / 41 / 739 unique blocks); the structure file was read for id and SMILES only and its label column was not accessed. Overlap by connectivity block with the purged set: set I 1 compound (development), set II 0, set III 7 compounds (6 development, 1 holdout), identical under the repository normalization and the map's raw InChIKey blocks. The 8 compounds are CHEMBL192 (set I); CHEMBL460472, CHEMBL1706858, CHEMBL252164, CHEMBL565612, CHEMBL296468, CHEMBL560895 (set III, development); CHEMBL31354 (set III, holdout). These sets were scored once under D071.

TDI: recorded provenance does not show that the TDI test equals the 750 blinded challenge structures. The dataset card describes a 750-compound blinded test and a 750-compound TDI test, and equal counts do not prove identity; the only recorded use of the blinded file as the TDI test structure source is session 014. Verifying by names would require reading the sealed TDI file, which was not opened, and the TDI prediction file carries labels and was not used. Zero overlap with the blinded list (748 unique blocks of 750 rows) is therefore a proxy check only.

PXR dose-response-curve file: not audited. The in-scope encoder members (updated-T121, screening stage; enzymes CYP1A2, CYP2C9, CYP2D6, CYP3A4 only, 11,357 molecules per enzyme) carry no recorded PXR training; PXR-004 checkpoints are separate and not in scope. ActFound: out of scope, corpus not pulled.

Audit status: INCOMPLETE, because the TDI equivalence is unverified.

## 8. Reference compounds (38-drug candidate list)

`cyp/data/pgp_substrate_negatives_supplement_2026-12-11/pgp_substrate_negatives.csv` carries the label `substrate_negative` on all 38 rows; that label belongs to the inhibition-head control use, not to substrate status. The list is inspected as candidate positives only. Each candidate was reviewed against the cited sources; per-drug table `cyp/artifacts/d072_pgpsub/candidate_evidence_v1.csv`. Method and limits: pages fetched by web-fetch subagents; 13 PDFs (12 US labels plus the EU aliskiren SmPC) came back unreadable, were extracted locally with PDFKit and read as text; 8 DailyMed labels were re-fetched to read the substrate sentence; the FDA 2020 archive copy could not be fetched; the PubMed and J Pharm Sci pages returned no content; the ezetimibe DOI redirects to another host and was not followed.

- Headline tier, 31 (30 in the headline positive panel plus aliskiren): digoxin, dabigatran etexilate, fexofenadine, loperamide, talinolol (FDA in vitro table only), edoxaban, apixaban, rivaroxaban, betrixaban, colchicine, topotecan, prazosin (FDA table footnote), sitagliptin, saxagliptin, linagliptin, maraviroc, dolutegravir, naloxegol, naldemedine, sirolimus, everolimus, sofosbuvir, tenofovir disoproxil fumarate, adefovir dipivoxil and oseltamivir (FDA page footnote on the prodrugs), tenofovir alafenamide, ubrogepant, rimegepant, atogepant, niraparib, and aliskiren (EU SmPC; reported separately).
- Secondary, 3, not used: paclitaxel (database, in vitro only), etoposide (label hedged "may be", in vitro), domperidone (animal abstract).
- Not supported, 3: docetaxel (the cited FDA page lists only OATP, the database lists only OATP, not on the Table 3-1 page), celiprolol (interaction wording hedged; substrate wording only for OATP), ondansetron (rat knockout study, implied and hedged).
- Unverified, 1: ezetimibe (no source content retrievable).

Headline positive panel: 30 drugs, 26 absent from Esposito and 4 reserved from Esposito with agreeing labels (digoxin, fexofenadine, talinolol, prazosin). Aliskiren is reserved from Esposito and reported separately: the Esposito label is non-substrate, the EU SmPC supports substrate status, and the label is not changed. Paclitaxel, etoposide, domperidone and docetaxel stay in the split with their labels not printed; docetaxel's holdout label was not opened.

This replaces the earlier rule that excluded only contested rows. Contested flags no longer decide anything; linagliptin, dolutegravir, sofosbuvir, rimegepant, atogepant and niraparib are headline on verified label text, and docetaxel is not supported.

The 36-drug inhibition panel is reserved and is not a source of substrate negatives; its 7 Esposito matches are purged (assumption (b)).

## 9. Frozen-encoder member mapping and development race

### 9.1 Member mapping

Verified from the local cell plans (`~/tripwire_models/run_root/trials/trial_121`, 150 plans): 75 members with repetition at most 5 and fold at most 5, 75 unique (repetition, fold, seed), 3 seeds per (repetition, fold) (20261101 to 20261103). They agree with `analysis/herg_001_race_20261215/herg_race_summary.json`. All 75 `best.ckpt` files were re-hashed and equal the recorded checkpoint hashes (0 mismatches).

### 9.2 Gate, smoke test, timing and race (2026-12-17; local CPU, interactive, no Slurm)

Run on host Miless-MacBook-Pro-10.local with one LightGBM thread, one torch thread, batch 256, LightGBM 4.7.0. Development matrix only; no cutoff, precision floor, minimum count, holdout or sealed access. The result is selection-biased.

Code change before the run: `pgpsub_run.py` also reports in-sample training-fold AUPRC and AUROC (`train_auprc`, `train_auroc`; summary fields `train_auprc` and `train_minus_val_auprc`), because the first race code recorded no training metrics. `pgpsub_data.py` unchanged; 31 tests pass. Inputs (config, structures_dev, folds) were verified against the split `SHA256SUMS` before the run.

Checks: encoder gate on cell 0 passed (560 compared, max absolute difference 9.19e-07 against tolerance 1e-05). One-member smoke test (cell 0) passed all checks (9 metric rows, 1,467 prediction rows, probabilities finite in [0,1], labels equal the structure table, all AUPRC defined). Timing cell 7.93 s per member, extrapolated 595.0 s for 75 members, 8.3 percent of a requested 7,200 s wall. The race took 629 s wall (617.5 s of member time); all 75 member reference gates were within tolerance (max absolute difference 1.20e-06); `holdout_file_loaded` false. Out-of-fold coverage verified: 111,240 prediction rows = 9 arm labels x 824 development structures x 15 held-out predictions each; labels equal the table; probabilities in [0,1].

Mean validation AUPRC over 75 members (SD across members, descriptive; prevalence 0.6591 in every row):

| Arm | Val AUPRC (SD) | Minus prevalence | Val AUROC | Train AUPRC (in-sample) | Mean train minus val gap |
|---|---|---|---|---|---|
| A class-weighted logistic (best l2 100, interior of grid) | 0.8272 (0.0438) | 0.1681 | 0.7661 | 0.9408 | 0.1136 |
| B LightGBM on ECFP4 | 0.8701 (0.0369) | 0.2110 | 0.7971 | 0.9706 | 0.1005 |
| C LightGBM on frozen embedding | 0.8910 (0.0288) | 0.2319 | 0.8328 | 1.0000 (four decimals) | 0.1089 |
| D single-output head | 0.8358 (0.0445) | 0.1767 | 0.7754 | 0.9591 | 0.1234 |

- Winner by the rule (highest mean validation AUPRC): C. Selection-biased; not a performance claim.
- Arm A l2 means: 0.1 0.8113, 1 0.8152, 10 0.8230, 100 0.8272, 1000 0.8173, 10000 0.8088.
- Fine-tune trigger (reported only): not triggered, since C beats B.
- Paired difference against A (mean; members better of 75): B +0.0429 (73), C +0.0638 (75), D +0.0085 (47). Per-member C validation AUPRC ranges 0.819 to 0.944. Excluding structures in the inhibition pool changes means by under 0.001.
- Every arm's training AUPRC exceeds its validation AUPRC by about 0.10 to 0.12; arm C is fit to the training folds essentially perfectly in-sample.

Outputs: `analysis/cyp_017_pgpsub_gate_20261217`, `analysis/cyp_017_pgpsub_smoke_20261217`, `analysis/cyp_017_pgpsub_timing_20261217`, `analysis/cyp_017_pgpsub_race_20261217` (hashes in the supporting record).

### 9.3 Development tradeoff table and cutoff (2026-12-17)

The tradeoff mode was written in `pgpsub_run.py` at the user's request (32 tests pass) and run on the race's saved out-of-fold predictions; the holdout was not loaded. Arm C pooled score = mean of each structure's 15 held-out predictions; flag when score is at least the cutoff; 824 development structures (543 substrates, 281 non-substrates).

After review of the table, the precision floor is set to 0.86 and the minimum flagged count to 42, both dev-tuned and not preregistered, as for hERG (later D072 note, 2026-12-17; supersedes the earlier 0.85 proposal). The recall-maximizing cutoff meeting both constraints is 0.6590085246666668:

| Quantity | Value |
|---|---|
| Distinct structures flagged | 518 |
| True / false positives | 446 / 72 |
| False negatives / true negatives | 97 / 209 |
| Precision | 0.8610 |
| Recall | 0.8214 |
| False-positive rate | 0.2562 |

The count constraint (at least 42) does not bind. One more flagged structure (519) gives precision 0.8593, below the floor, so the floor sits at the edge. Report-only precision re-weighted to assumed prevalences: 0.445 at 0.2, 0.263 at 0.1, 0.144 at 0.05. Development recall at neighbouring floors: 0.85, 0.856 (547 flagged); 0.87, 0.779 (486); 0.88, 0.705 (435); 0.90, 0.654 (394). These numbers are selection-biased (best of four arms; arm A best of an l2 grid). No final fit, holdout scoring, report wiring, commit or merge has occurred or is authorized.

### 9.4 Holdout scorer design (2026-12-17; written and synthetically tested only)

Approved design (later D072 note, 2026-12-17): the scorer is the 75 arm C members that produced the development predictions, each being the frozen updated-T121 encoder of its cell with the arm C LightGBM head refit on that member's training fold; there is no refit on all development data, because that would be a different model from the one the cutoff was set on. All 75 members score every holdout structure (none saw holdout rows); the structure score is the mean of the 75 member scores; a structure is flagged at or above the stored cutoff 0.6590085246666668 (floor 0.86, count 42, not reopened). Development structures were each scored by 15 held-out members, so the holdout mean has the same expected score and less spread.

The pre-sealed review readout found the scorer was not pinned because the fitted heads from the race were never saved. The `fit-heads` mode addresses this.

A pre-run readback found and fixed one gap in `fit-heads` within its approved scope: it now stops with a clear message, per member before any value comparison, if the saved race predictions do not cover exactly that member's validation-fold structures (previously a missing ID raised a raw key error and extra IDs were ignored). The test sits inside the existing fit-heads test (still 40 tests). Read-only verifications confirmed that the rule re-derives the stored cutoff and counts, the race winner is C, the holdout was not loaded, ID coverage is exact for all 75 members, and all 75 encoder checkpoints match the race record hashes (hashes in the supporting record). `fit-heads` on real data has not been run and is not yet approved to run.

Three modes added to `pgpsub_run.py` (with the rule function `rule_cutoff`; no shared scripts touched), 40 tests pass on synthetic data and the recorded tradeoff table (the rule gives cutoff 0.6590085246666668, 518 flags, 446 TP, 72 FP, 97 FN, 209 TN):

- `fit-heads`: development data only; refits the 75 heads, stops unless they reproduce the saved race out-of-fold predictions within tolerance, saves each head and checks the reload, and writes a scorer manifest (head, checkpoint, state, config and script hashes, the cutoff re-derived by the rule, the expected holdout hash).
- `score-holdout`: needs both `--authorize-inference` and `--authorize-holdout-scoring`; verifies the manifest, scripts and hashes; reads holdout identity columns only (label column not read); writes member and mean scores, no labels.
- `evaluate`: needs `--authorize-holdout-labels`; joins labels once to the frozen scores; confusion counts, precision, recall, false-positive rate, prevalence-adjusted precision, AUPRC, AUROC and a group-level bootstrap interval; applies no pass or fail rule (pass_fail null).

When this section was written nothing had been run on real data; `fit-heads` has since run (section 9.5). Not decided: what counts as a holdout pass or fail; whether to run a development-only averaging-count check (5, 10 and 15 members), which is not written.

### 9.5 fit-heads run on development data (2026-12-17)

The approved `fit-heads` run (development data only) was executed locally on CPU (host Miless-MacBook-Pro-10.local, no Slurm, one LightGBM thread, one torch thread, batch 256, LightGBM 4.7.0). Attempts 1 and 2 ended with a segmentation fault (exit 139) after the first head was saved: reloading a saved LightGBM head and calling predict with its default thread pool conflicts with torch's OpenMP library in the same process (confirmed on a synthetic probe: default predict crashes, one thread works). Neither wrote a manifest; the partial outputs are kept as `analysis/cyp_017_pgpsub_heads_20261217_failed_segfault1` and `..._failed_segfault2` (one head file and `stdout_stderr.txt` each). An earlier empty output directory of the same name, created when a pre-run argument check was mistakenly started with the authorization flag included, was removed with rmdir before the first attempt.

Code fix, within the approved scope: the booster predict used by the reload check and by holdout scoring passes one thread (one test added; 41 tests pass). The third attempt is a rerun of the approved run on code that differs from the go/no-go reviewed version by this one line.

Result of the third attempt (exit 0; 258 s wall, manifest field 249.5 s), `analysis/cyp_017_pgpsub_heads_20261217`: 75 heads (`heads/head_cell_NNN.txt`) and `pgpsub_scorer_manifest.json`.

- All 75 heads reproduced the saved race arm C out-of-fold predictions per member within the 1e-8 tolerance; maximum absolute difference 4.9996e-09, the 8-decimal rounding bound of the saved predictions, so no member differs beyond rounding.
- Saved structure IDs matched each member's validation fold for all 75 (the run stops otherwise); reload check maximum difference 0.0; all 75 reference gates within 1e-5 (max 1.20e-06); all 75 head file hashes equal the manifest hashes.
- The manifest records `holdout_file_loaded` false and the expected holdout hash `84d44d5e9773cbdd1af774c5457e5699d5552e929bd8595a4f83e27515b8e69a`; the holdout file was not opened.
- The cutoff 0.6590085246666668 was re-derived by the rule from the tradeoff table (floor 0.86, minimum 42): 518 flagged, 446 TP, 72 FP, 97 FN, 209 TN.
- The manifest records the config, development split, dataset, original split, race and script hashes.

The scorer is pinned for review. At the end of this run, not done: holdout scoring (since run label-free, section 9.6), holdout labels (`evaluate`), report wiring, commit, merge.

### 9.6 Label-free holdout scoring (2026-12-17)

`score-holdout` was run locally on CPU (host Miless-MacBook-Pro-10.local, no Slurm, one LightGBM thread, one torch thread, batch 256) with the pinned scorer manifest and the pinned holdout file (hash verified by the scorer at run time against the manifest and the command). `pgpsub_run.py` was unchanged (`527eb2a5...`).

- First attempt: segmentation fault (exit 139) after 13 s in the OpenMP runtime, the same family as the two fit-heads crashes; nothing was written; the empty output directory was removed with rmdir; no scores existed.
- Second attempt, identical command and code with the environment variable `OMP_NUM_THREADS=1` set: exit 0, 193 s wall (184.7 s in the manifest). That variable was the only difference; it is required for this process on this machine.

Output `analysis/cyp_017_pgpsub_holdout_scores_20261217` (hashes in the supporting record): 209 structure scores (columns ik, compound_id, group, score, flagged, n_members; every row n_members 75), 15,675 member scores (209 x 75; each structure has 75 scores) and a summary json. Each holdout structure was therefore scored by all 75 members (a dev structure had 15 held-out members); the structure score is the mean of the 75.

Checks: the summary records `holdout_labels_loaded` false; all 75 reference gates within 1e-5 (max 1.20e-06); every stored flag equals (mean score at or above 0.6590085246666668); mean scores range 0.0412 to 0.9818; 138 of 209 structures are flagged (a count of flags only; no label is known to the scorer). The score files carry no label field. The holdout CSV was read with Python's csv reader, so the label column was read as text and dropped, never converted or used.

At the end of this step no holdout performance was known and none was claimed; labels were joined later in section 9.7.

### 9.7 Single descriptive holdout evaluation (2026-12-17)

The `evaluate` mode was run once, locally, with `OMP_NUM_THREADS=1` and the holdout-label authorization flag, on inputs pinned by hash: the holdout scores, the score summary and the holdout file (hashes in the supporting record), with `pgpsub_run.py` `527eb2a5...`. Exit 0; the scorer and evaluator checks passed (score set equals the holdout set; stored flags equal score at or above the cutoff). The evaluation is descriptive only; no pass or fail rule was set (that open item is closed as "descriptive only, no rule"; `pass_fail` is null).

The cutoff 0.6590085246666668, the precision floor 0.86 and the minimum flagged count 42 were fixed before this evaluation and were not changed by it. Scores are the mean of 75 member scores per structure. Bootstrap settings were chosen by the assistant, not specified in the decision: 5,000 resamples, seed 20261217, resampling whole scaffold groups (122 groups) with replacement, percentile 95 percent interval.

| Quantity | Holdout (one scoring) | Development at the same cutoff (dev-tuned, selection-biased) |
|---|---|---|
| Structures / substrates / prevalence | 209 / 127 / 0.6077 | 824 / 543 / 0.659 |
| Flagged | 138 (109 to 170) | 518 |
| TP / FP / FN / TN | 111 / 27 / 16 / 55 | 446 / 72 / 97 / 209 |
| Precision | 0.8043 (0.717 to 0.881) | 0.861 |
| Recall | 0.8740 (0.796 to 0.937) | 0.821 |
| False-positive rate | 0.3293 (0.212 to 0.464) | 0.256 |
| AUPRC / AUROC | 0.915 / 0.873 | not compared |

Report-only prevalence-reweighted precision on the holdout: 0.399 at prevalence 0.2, 0.228 at 0.1, 0.123 at 0.05. Description only: holdout precision 0.804 is below the dev-tuned floor of 0.86, and the holdout interval (0.717 to 0.881) contains 0.86; recall is higher than on development and the false-positive rate is higher. Holdout prevalence 0.608 differs from development 0.659 (context, not a finding).

One scoring only. The holdout is now opened and is not used to change the model, cutoff, floor or count. Not done and not authorized: any change to the head or cutoff, report wiring, commit, merge. Outputs in `analysis/cyp_017_pgpsub_holdout_eval_20261217` (the joined file contains the holdout labels joined to the scores; hashes in the supporting record).

## 10. Corrections

- The 38-drug candidate list SHA-256 was previously recorded only as a partial hash; the full value is in the supporting record.
- An earlier run of the edited code wrote a mislabeled "kept" count; that output directory was deleted and the code fixed before the recorded run.
- The earlier reserve rule (uncontested candidates only) and the accounting built on it (26 independent positives, 12 contested) are replaced by section 8.
- The earlier treatment of the 750-structure file as the TDI test stand-in is replaced by a proxy-only check (section 7).
- Corrected 2026-12-17 (pre-sealed review readout): the holdout scorer was not pinned, because the race's fitted heads were never saved; `fit-heads` (section 9.4) addresses this.
- Corrected 2026-12-17: the tradeoff table and summary json hashes were previously recorded swapped in the supporting record; the corrected values (re-verified by shasum) are in its tradeoff section. The report and `notes/Decisions.md` carry no hash for these files.

## 11. Stopping point and carried-forward open items

Session closed 2026-12-17 on declaration. The data preparation, purge, split, development race, tradeoff table, floor and count, scorer pinning, label-free holdout scoring and single descriptive holdout evaluation are complete (sections 6 to 9.7). The 8 hERG external overlaps are report only. Not authorized: any change to the head, cutoff, floor or count, any second scoring used for selection, any refit on all development data, jobs, report wiring, commit, merge.

Carried forward, unresolved:
- Development-only averaging-count check (5, 10 and 15 members): not written, not decided.
- TDI test equivalence with the 750 blinded challenge structures: unverified; the zero-overlap result is a proxy check only and the overlap audit is incomplete.
- CHEMBL634 (alfentanil) ER of 1,100,000: kept unchanged, label unchanged; any treatment needs an explicit decision entry.
- Evidence-tier interpretation of the 38-drug list: an assistant interpretation; an explicit decision entry is required if it should change.
- This session's notes files and analysis outputs are untracked and uncommitted.
- The copies in `notes/archive/` for this session are reconstructions written without a shell; their SHA-256 equality with the originals was not verified.
