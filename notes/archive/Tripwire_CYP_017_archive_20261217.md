# Tripwire-CYP-017 Session Log

**Date:** 2026-12-16 (opened); updated 2026-12-17  
**Branch:** tripwire-extension (exploratory branch; nothing goes to main; no merge into main before Stanford finishes grading)  
**Archive:** none.  
**Supporting record:** `notes/Tripwire_CYP_017_supporting.md` (hashes and check-by-check evidence).  
**Status:** Open. D072 (Approved, 2026-12-16) covers planning and prefit work for a victim-side P-gp substrate head; a dated note under D072 (2026-12-17) covers the protected-set purge, reserved reference compounds and rebuilt split. The Esposito supplement is pinned, the config is filled, and the purged split is built (no model, no fitting, no inference, no sealed labels read). The overlap audit is INCOMPLETE (section 7). Stopped before the prefit review. Nothing is committed.

## 1. Purpose and starting state

Purpose: a victim-side P-gp substrate head, so that a future report may add a possible transporter-interaction note when the perpetrator is flagged as a P-gp inhibitor and the affected drug is predicted a substrate. No exposure estimate, no verdict change, no report wiring. At opening the highest decision is D071 and the prior CYP session log is `notes/Tripwire_CYP_016.md`. The TDI test labels remain sealed; none was opened.

## 2. Decision D072 (Approved, 2026-12-16; scope planning and prefit only) and its 2026-12-17 note

Decision text is in `notes/Decisions.md`. In brief: Esposito et al. 2020 (JCIM 60:4730) si_002 as the only source; D055 hygiene with expected counts 1,115 deposited, 25 same-label duplicates collapsed, 2 conflict rows removed, clean set 1,088 (703 substrates, 385 non-substrates); the saved D055/D056 split with the repository allocator and seeds; four comparators A to D ranked by mean development AUPRC; stop before inference, fitting, cutoff choice, job submission, sealed labels and report wiring. The precision floor and minimum flagged count are not set and are decided at the prefit review.

The 2026-12-17 note (Approved; data preparation and split only) requires: removal before the split of every Esposito row whose connectivity block matches a protected test (CYP substrate 014, P-gp inhibition 015 v1, PPB 016, hERG 001), union deduplicated; hERG external sets and the TDI test checked only against permitted structure-only manifests, with unchecked sets named and the audit marked incomplete; reserved reference compounds kept out of training; PXR, qHTS and ActFound added to the structure-only training-pool audit (reported, not purged unless protected or reserved); dev, holdout and folds rebuilt with the same splitter and seeds. Four interpretation assumptions made by the assistant are recorded in the note; an explicit decision entry is required if any should change: (a) "independently supported" means the candidate row has no contested note (the list's own label basis cites FDA tables); (b) 36-drug panel matches are also purged; (c) the 750-structure file `cyp-challenge-TEST-BLINDED.csv` stands in for the TDI test structures as in CYP-014 (equal to the 750 TDI test rows by count; the sealed TDI file was not opened, so structure-set equality is not verified); (d) PXR blinded test structures are reported only.

## 3. Code, tests and config

- `cyp/scripts/pgpsub_data.py`: data loading, hygiene, split and overlap code; 2026-12-17 adds `purge_by_blocks`, `reserved_candidate_blocks`, `reference_check_set` and the kinds `reserved_reference` and `other_test_structures`.
- `cyp/scripts/pgpsub_run.py`: modes split, gate and race, with `--smoke-cell` and `--timing-only-cell`; no threshold mode and no test mode. 2026-12-17 adds the purge before the split, extra protected and report-only structure files, a stop on remaining overlap, and `purge_detail.csv`.
- `cyp/tests/test_pgpsub_pipeline.py`: 29 tests pass (`sh scripts/run_tests.sh cyp/tests/test_pgpsub_pipeline.py`), on synthetic fixtures plus label-free hash and part checks of the pinned overlap manifests; new tests cover the purge union, the reference check and an end-to-end purge on synthetic data.
- `cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json`: filled (Esposito pin, columns id `CMPD_CHEMBLID`, smiles `smiles`, label `class_labels`, ER `ER_avg`; label map 0 to 0 and 1 to 1; license `permits_use` true). The split block equals the saved `substrate_config_v1.json` and `pgp_config_v1.json` (test seed 20261211, fold seed base 20261212); arm B and C parameters and the shared head equal `pgp_config_v1.json`; arm A is class-weighted (balanced) as in `pgp_config_v1.json`. 2026-12-17 adds PXR train x5 and qHTS v2 as training pools, the protected structure file TEST-BLINDED (750 rows), report-only PXR TEST_BLINDED (513 rows), `reserve_rule` uncontested_only and a `not_checked` list, and removes the not-covered note. The config was edited after being filled; the earlier hash is superseded.

Existing pipeline files outside these are unchanged. Hashes are in the supporting record.

## 4. Source data

The supplement was previously blocked (HTTP 403, publisher bot challenge, not bypassed). It was then supplied by a manual browser save: archive `ci0c00525_si_002.zip`, 7,469,762 bytes, SHA-256 matching the value supplied. The data file `Supplementary_Materials/public_dataset_human_pgp_1114_compounds.csv` was extracted unchanged (101,018 bytes) and pinned in `cyp/data/esposito_pgp_substrate_si002_2026-12-17/` with `PROVENANCE.txt` and `SHA256SUMS`; the archive is not stored.

- Attribution: Esposito, Wang, Lange, Oellien, Riniker, J. Chem. Inf. Model. 2020, doi 10.1021/acs.jcim.0c00525.
- Item: https://acs.figshare.com/articles/dataset/Combining_Machine_Learning_and_Molecular_Dynamics_to_Predict_P_Glycoprotein_Substrates/12841135
- License: CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/) as listed on the deposit; supplied in the task instruction, the deposit page was not fetched by the session.
- Columns: `CMPD_CHEMBLID`, `smiles`, `ER_avg`, `ER_std`, `ER_max`, `ER_min`, `class_labels`.
- The supplement text stating the efflux-ratio (ER) orientation was not read; orientation was checked from the data only.

## 5. Real-data cleaning (D055 hygiene)

Output: `analysis/cyp_017_pgpsub_split_20261217/` (hashes verified against its `SHA256SUMS`; see the supporting record).

- 1,115 deposited rows (720 label 1, 395 label 0), 0 unparseable.
- ER check consistent: substrates ER at least 5.0, non-substrates ER at most 1.0, none missing.
- 25 same-label rows collapsed by full InChIKey (16 substrates; 15 groups).
- 2 conflict rows removed (CHEMBL1089302 and CHEMBL1089502, one label each).
- Kept 1,088 (703 substrates, 385 non-substrates). All reconciliation counts match the D072 expectations.
- Review flag: CHEMBL634 (alfentanil) is present with ER_avg 1,100,000 and label 1; kept unchanged and logged. The ER value is orders of magnitude above any other recorded ER scale. This is an open review item; an explicit decision entry is required for any treatment.

## 6. Purge and purged split (supersedes the pre-purge split)

### 6.1 Superseded pre-purge split

The first split (`analysis/cyp_017_pgpsub_split_20261217/`, kept on disk, hashes recorded) was built on all 1,088 cleaned rows with no purge: 1,083 compounds in 712 groups, holdout 218 structures, development 870 structures, 25 folds, and a report-only overlap table. It is superseded by the purged split below and is not used. Its overlap table and its statement that 7 of the 38 candidates were in development (including 3 contested) are superseded by sections 6.2 and 8.

### 6.2 Purge (before the split)

Starting from the 1,088 cleaned rows; labels kept, CHEMBL634 kept with its review flag. Matches by connectivity block:

| Source | Unique blocks | Rows | Substrates / non-substrates |
|---|---|---|---|
| CYP substrate 014 sealed | 2 | 2 | 1 / 1 |
| P-gp inhibition 015 v1 sealed | 15 | 15 | 14 / 1 |
| PPB 016 sealed | 4 | 4 | 2 / 2 |
| hERG 001 sealed | 27 | 27 | 12 / 15 |
| TDI test (challenge structures) | 0 | 0 | 0 / 0 |
| 36-drug panel | 7 | 7 | 4 / 3 |
| Independent candidate positives reserved | 5 | 5 | 4 / 1 |

Per-source blocks sum to 60; the union is 55 unique blocks (5 shared hits counted once); 55 rows removed (33 substrates, 22 non-substrates). After the purge: 1,033 rows (670 substrates, 363 non-substrates).

### 6.3 Rebuilt split

Output: `analysis/cyp_017_pgpsub_split_purged_20261217/` (all `SHA256SUMS` verified, 0 failures; hashes in the supporting record). Same splitter and seeds (test seed 20261211, fold seed base 20261212, large-group minimum 8, test fraction 0.2); no label stratification.

- 1,028 compounds, 669 groups (547 development, 122 holdout; 11 large groups, all in development).
- Development: 824 structures (543 substrates, 281 non-substrates; prevalence 0.659). Holdout: 209 structures (127 substrates, 82 non-substrates; prevalence 0.608). Partition membership differs from the pre-purge split because the compound set changed.
- 25 grouped development folds (5 by 5): validation sets of 162 to 172 structures, 95 to 122 substrates, 45 to 72 non-substrates, 89 to 127 groups. Both classes are present in every validation and training fold; smallest training fold 421 substrates and 209 non-substrates.
- No block or group crosses development/holdout (recomputed independently from the output files). Remaining overlap with each purged source is 0, by the internal check and by independent recomputation from the four sealed manifests (506, 235, 318 and 2,061 sealed blocks; 0 remaining).

## 7. Training-pool audit (report only; not purged)

New compounds remaining in the purged set, development / holdout:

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
| PXR blinded test structures (report-only) | 0 / 0 |

Audit status: INCOMPLETE. Not checked: hERG external test sets I, II and III (no label-free structure manifest; their structure files carry label columns and were not opened); the ActFound ChEMBL32 firewalled pretraining corpus (CoreHPC only; the checkout holds the raw ChEMBL32 SQLite archive, not the corpus; its SHA-256 is recorded in session 005). The PXR DRC parquet was not read. The TDI test is checked only through the 750-structure stand-in (assumption (c)).

## 8. Reference compounds (38-drug candidate list)

`cyp/data/pgp_substrate_negatives_supplement_2026-12-11/pgp_substrate_negatives.csv` (SHA-256 in the supporting record) carries the label `substrate_negative` on all 38 rows. That label belongs to the inhibition-head control use, not to substrate status. Under D072 the list is inspected as candidate positives only; some rows carry caveats (etoposide, ezetimibe, prazosin FDA footnote only, paclitaxel, docetaxel, ondansetron, linagliptin).

Accounting under assumption (a), inspection only:

- 26 independent positives are used for the reference check: 21 absent from Esposito; 5 present in Esposito and reserved (purged from training): digoxin, fexofenadine, talinolol, prazosin (Esposito label substrate) and aliskiren (Esposito label non-substrate; the disagreement is documented, not relabeled).
- 12 contested candidates are not used: 4 present in Esposito and left where the split placed them (paclitaxel, docetaxel, etoposide, domperidone; their Esposito labels were not printed); 8 absent.
- Docetaxel's label was not opened.

The 36-drug inhibition panel is not a source of substrate negatives; its 7 Esposito matches are purged (assumption (b)).

## 9. Frozen-encoder member mapping

Verified from the local cell plans (`~/tripwire_models/run_root/trials/trial_121`, 150 plans): 75 members with repetition at most 5 and fold at most 5, 75 unique (repetition, fold, seed), 3 seeds per (repetition, fold) (20261101 to 20261103). They agree with the members recorded in `analysis/herg_001_race_20261215/herg_race_summary.json`. All 75 `best.ckpt` files were re-hashed and equal the recorded checkpoint hashes (0 mismatches).

## 10. Corrections

- The 38-drug candidate list SHA-256 was previously recorded only as a partial hash. The full value is `c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c`; the Downloads copy and the repo copy match.
- An earlier run of the edited code wrote a mislabeled "kept" count; that output directory was deleted and the code fixed before the recorded run.
- The earlier accounting of 7 candidates in development (3 contested) is replaced by section 8.

## 11. Claim boundary

No substrate head result exists. Nothing here supports a substrate or transporter-interaction claim, a cutoff, a precision floor or a flag count. The real-data steps so far are data cleaning, protected-set purge, split and label-free overlap reporting only. The purge is complete only for the sets checked; the audit is incomplete.

## 12. Stopping point and next step

Stopped before the prefit review. Not run: encoder gate, smoke test, timing, fitting, inference, cutoff, jobs, sealed scoring, report wiring, commit, merge. Open items, each needing an explicit decision entry: the four interpretation assumptions (section 2); the CHEMBL634 ER of 1,100,000 (review item, label unchanged); how to complete the audit for the hERG external sets and ActFound; the precision floor and minimum flagged count at the prefit review. Nothing is committed.
