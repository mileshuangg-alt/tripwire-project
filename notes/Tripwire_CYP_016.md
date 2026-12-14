# Tripwire-CYP-016 Session Log

**Date:** 2026-12-12 (opened; data pull and audit), 2026-12-13 (decisions)  
**Branch:** tripwire-extension (exploratory branch; nothing goes to main; no merge into main before Stanford finishes grading)  
**Archive:** none.  
**Supporting record:** `notes/Tripwire_CYP_016_supporting.md`.  
**Status:** Closed for this session (2026-12-14). Final state: the PPB head is frozen as unweighted arm C (D066) and was scored once on the sealed test (section 17; no rerun, nothing changed afterward); the D065 variant (C plus predicted logD) met its development rule but is not adopted; pKa is rejected in this form under D064; the GUI is untouched and nothing is merged. The human PK lookup (Part 2) is on hold by decision. The human PK lookup and the exposure and GUI wiring each need their own explicit go; no further PPB fitting, run or Slurm submission is authorized. The text below records the course of the session in order; where an earlier statement of status (for example no sealed test or no winner freeze) conflicts with sections 16 to 18, sections 16 to 18 govern. Course of the session: Addition 3 (plasma protein binding head and a human PK lookup, following D055 and D056) has a pinned and audited data file. D058 (Approved, 2026-12-13) covers three items. D059 (Approved and frozen, 2026-12-13) freezes the PPB rule package; the code, config, tests and data-pin files are written; the owner reported the tests passed (32 tests; output not seen) and the no-model split run has been executed (section 6). The development race has been run (section 7; arm C leads, not frozen). D060 (Approved for writing the module and tests only, 2026-12-13) covers a band-weighted arm C comparison (section 9); module and tests are written, and the paired comparison has been run: weighted C is not preferred, unweighted C stays (section 9). D061 (Approved for writing the module and tests only, 2026-12-13) covers a single linear calibration of unweighted arm C (section 10); module and tests are written, and the paired comparison has been run: calibrated C is not preferred, unweighted C stays (section 10). A read-only feasibility check of an ionization and logD feature comparison found the tail coverage requirement not met and the comparison was not run (section 11; no decision). A cpLogD v2.0 single-feature comparison was assessed: the pinned image was staged on CoreHPC, an offline smoke passed, offline inference on the 1,288 development structures completed, and the overlap audit and the benchmark against AstraZeneca measured logD are complete (section 12; no decision; no PPB fitting done; no PPB fitting done at that stage). pkasolver-lite (pinned v0.3) failed its package regression gate; under D062 it was judged on the Novartis test set (MAE 0.854, pass), pKa values were produced for the development structures, and the two candidate pKa features were rejected in this form before any fitting under D064 (section 13; no PPB result for or against pKa). The one matched development comparison, C versus C plus predicted logD, is decided as D065 (section 14): module and tests written; the timing check and the full 75-member run were then performed (2026-12-14; section 14). D066 (Approved and frozen, 2026-12-14) freezes unweighted arm C (section 16), and the single sealed-test scoring was run once (section 17). The PK lookup contents beyond D058 items 2 and 3, and any wiring, are not decided.

## 1. Purpose and starting state

Work: a PPB head plus a sourced human PK lookup, kept separate from the reversible-CYP ratio. At opening the highest decision is D057 and the prior session log is `notes/Tripwire_CYP_015.md`. The TDI test labels remain sealed (D039); no TDI test label file was opened.

## 2. Data pull: TDC PPBR_AstraZeneca (2026-12-12)

Location: `cyp/data/tdc_ppbr_astrazeneca_2026-12-12/`. `SHA256SUMS` and `PROVENANCE.txt` are written (hashes in the supporting record); the directory is untracked.

- Source: Harvard Dataverse, dataset doi:10.7910/DVN/21LKWG, dataset version 501722 (the same version as the P-gp and substrate pulls), file id 6413140 (`ppbr_az.tab`). File SHA-256 `54c9520f4b6e04419b18bab7335583c3865d86fc53db40f74c2cff1577c8ec1b`; md5 `f3b700ea6b1f624fdbcf6a1c67937b00` equals the server ETag.
- The file is multi-species: 2,828 rows (human 1,614; rat 717; dog 244; mouse 162; guinea pig 91).
- Label: percent bound by equilibrium dialysis in whole human plasma at 37 C (ChEMBL assay CHEMBL3301365); experimental range 10% to 99.95% bound.

## 3. Human-row audit (2026-12-12)

- No unparseable SMILES, no duplicate full InChIKeys, no conflicts.
- 32 connectivity blocks hold 68 rows (log10 fu spread median 0.19, max 0.73).
- Percent bound 11.18 to 99.95, none outside the range; 4 rows at 99.95 and 30 at or above 99.9. ChEMBL carries no relation qualifiers, so censoring cannot be shown from the data.
- 8 TDC human IDs are not in the ChEMBL assay molecule list (not chased).
- Connectivity-block overlap of human rows with existing files: inhibition pool 66; TDI training 74; PXR TRAIN 48; PXR single-concentration 296; each substrate set about 139; CYP1A2 Ni train 130; P-gp Broccatelli 93; 15-drug panel 7 of 15. Zero with the challenge blinded 750, PXR TEST_BLINDED, htchem and semi-pure. Overlap is structure identity only and is not validation.

The rule package built on this audit (human-only rows, target log10 fu, the D055/D056 split, regression counterparts of arms A to D, primary metric mean validation MAE on log10 fu, reporting bins, one sealed test scoring) is frozen as D059 (section 5).

## 4. Decisions (2026-12-13)

D058 (Approved for three items; see `notes/Decisions.md`):
1. The reversible-CYP demo is unchanged. Ki approximately IC50/2 (Cheng-Prusoff, competitive, [S]/Km = 1) is a demo convention not verified for the OpenADMET assay; [I] = 1 uM is illustrative; the assay binding basis is unverified (not in the repository, the dataset card, or a web search), so unbound Cmax is not substituted into the GUI ratio. The PPB model and the lookup stay separate from that ratio. Carried to a later README update; the README is not edited.
2. Fu source order for the lookup: regulatory-label measured human plasma fu when it matches the analyte and exposure scenario; else the AZ measurement only if its human plasma basis is verified; predicted fu last, labeled. Differing measurements are retained with sources.
3. A reported mean ± SD is stored as two fields; a range without a mean stays a range.

Pending, each needing an explicit decision entry: the PK lookup contents beyond items 2 and 3, and wiring.

## 5. PPB rule package (D059, Approved and frozen, 2026-12-13)

D059 freezes the PPB regression head rules: human rows only (1,614 of 2,828); target log10 fu from the human plasma equilibrium-dialysis percent bound, with an out-of-range value stopping the run; D055 hygiene; ceiling rows kept and flagged with error also reported without them; overlaps kept and flagged; the D055/D056 scaffold split (75 members); regression arms A (ridge), B (LightGBM on ECFP4), C (LightGBM on the embedding) and D (head) on the frozen encoder; primary metric mean validation MAE on log10 fu with ties to the simpler arm; fu-scale reporting bins; one sealed test scoring as a 75-member ensemble mean. Decision text is in `notes/Decisions.md`.

Written under D059 (the owner reported the tests passed, 32 tests, output not seen): `cyp/scripts/ppb_data.py`, `cyp/scripts/ppb_head.py`, `cyp/scripts/ppb_run.py`, `cyp/tests/test_ppb_pipeline.py`, and the frozen config `cyp/artifacts/d059_ppb/ppb_config_v1.json`. Hashes are in `notes/Tripwire_CYP_016_supporting.md`. Existing D055 and TDI scripts are reused unchanged.

## 6. No-model PPB split run (2026-12-13)

Executed by the owner under the D059 package; output in `analysis/cyp_016_ppb_split_20261213/`. The assistant verified that the output hashes match the `SHA256SUMS` in that directory (hashes in the supporting record).

| Item | Result |
|---|---|
| Source rows | 2,828 over five species; 1,214 non-human dropped |
| Human structures kept | 1,614 structures, 1,578 compounds (connectivity blocks), 1,033 scaffold groups |
| Hygiene | 0 unparseable; 0 same-value duplicates; 0 different-value conflicts |
| Ceiling rows (99.95 percent bound) | 4 |
| Development | 1,288 structures / 1,260 compounds; all 4 ceiling rows; 50 structures in the inhibition pool |
| Sealed test | 326 structures / 318 compounds; 0 ceiling rows; 17 structures in the inhibition pool |
| Pool overlap by compound | development 48; test 16 |
| Development validation folds | 25 folds, n 250 to 265, none empty |

Observation (not a decision): the sealed test partition holds none of the four ceiling rows, so test error cannot speak to the ceiling.

## 7. Development race (2026-12-13)

Run by the owner under D059; output in `analysis/cyp_016_ppb_race_20261213/` (hashes in the supporting record). A one-member timing run preceded it: cell 0, 9.03 s per member, 677 s projected for 75 members; the reference gate max difference was 9.19e-07 (tolerance 1e-5).

Mean per-member validation MAE on log10 fu (training-mean baseline 0.5781; selection-biased):

| Arm | Mean validation MAE |
|---|---|
| C, LightGBM regression on the frozen embedding | 0.3947 (selected by the D059 metric) |
| A, ridge (l2 1000, not at the grid edge) | 0.4241 |
| D, regression head | 0.4345 |
| B, ECFP4 LightGBM | 0.4773 |

C beat A on 69 of 75 members. C: RMSE 0.505, R2 0.49, Spearman 0.70; MAE 0.3925 without ceiling rows and 0.3944 without pool-overlap rows. Arms A and D produced out-of-range predictions (fu above 1): A 112 of 19,320 with maximum predicted log10 fu +29; D 170 with maximum +5. B and C produced none. Nothing was clipped.

C fu-scale error by measured percent bound band:

| Band | Median fold error | Bias (log10) |
|---|---|---|
| <90 | 2.5x | -0.40 |
| 90 to <99 | 1.6x | +0.04 |
| 99 to <99.9 | 3.4x | +0.54 |
| >=99.9 | 10.9x | +1.03 |

The winner is not frozen and the sealed test is not scored.

## 8. Arm C development error analysis and label audit (read-only, 2026-12-13)

Aggregation: mean of the 15 held-out log10 fu predictions per structure, per the documented rules; 1,288 structures in 1,260 compounds; every prediction came from a holding-out member (verified). MAE 0.380; median fold error 2.03x; 90th percentile 6.3x; within 2x 634/1288 (49.2%); 10x or more off 63/1288 (4.9%); over/under-predicted 611/677; predicted-versus-measured slope 0.48. The >=99.9 band (26 structures): 0 of 26 within 2x, all overpredicted, median fold 10.4x. The low end (4 structures at or below 20% bound): all underpredicted, median 2.3x. No scaffold-driven pattern among misses.

Label audit of the 26 development structures at or above 99.9% bound (source: ChEMBL AZ deposit document CHEMBL3301361, human assay CHEMBL3301365, retrieved 2026-12-12): each has one record, percent units, with no relation, qualifier, comment or validity flag; none of the 1,614 human records carries any qualifier. The assay description documents an experimental range of 10% to 99.95% bound. No replicates, SDs or rounding notes in the source; values have two decimals. 4 rows sit at the documented limit 99.95 (whether the value is a bound or numeric is unknown); 22 rows at 99.90 to 99.94 (numeric as reported, unqualified, exactness not independently verified). All 26 are overpredicted: the 22 in-range rows have median fold error 10.2x (3.0 to 43.3x), 12 at 10x or more, 0 within 2x; the 4 at the limit have median 15.0x (6.3 to 25.3x), and their predictions are 6.3 to 25x above the 0.0005 fu bound, so they are not consistent with it as a bound either. The audit's conclusion was to stop and document; the owner chose instead to test a weighted arm C (section 9).

## 9. Band-weighted arm C (D060, Approved for writing the module and tests only, 2026-12-13)

D060 authorizes a comparison of inverse-band-frequency weighted arm C against unweighted arm C on paired held-out development predictions, under a preference rule fixed in advance. Design, rule, limitations and exclusions are in `notes/Decisions.md` (D060). The module `cyp/scripts/ppb_weighted.py` and tests `cyp/tests/test_ppb_weighted.py` are written and unexecuted (hashes in the supporting record); only a syntax check was run, and no test result exists. The frozen D059 files are unchanged (hashes verified). Any change of the D059 winner needs a separate decision.

**Result (2026-12-13).** Run by the owner under D060; output in `analysis/cyp_016_ppb_weighted_20261213/` (hashes in the supporting record). A one-member local timing run preceded it: cell 0, 4.93 s per member, 370 s projected; refit control difference 5.0e-9. The full 75-member run took 341 s of member time. `test_file_loaded` is false. The unweighted refit reproduced the saved race arm-C predictions to a maximum difference of 5.0e-9 (tolerance 1e-5). Mean effective sample size 271.

Paired difference, weighted minus unweighted, mean per-member validation MAE on log10 fu (negative means weighted better):

| Stratum | Difference | SD | Members weighted better |
|---|---|---|---|
| Overall | +0.00966 | 0.00964 | 12 of 75 |
| <90 band | +0.00702 | not reported | 24 of 75 |
| 90 to <99 band | +0.03359 | 0.0128 | 0 of 75 |
| 99 to <99.9 band | -0.04689 | 0.0230 | 74 of 75 |
| >=99.9 band | -0.05697 | 0.0650 | 57 of 72 (3 members had no held-out structure in the band) |

Means, unweighted versus weighted: overall MAE 0.3947 versus 0.4044; R2 0.486 versus 0.460; Spearman 0.696 versus 0.686; mean signed bias -0.001 versus -0.033. MAE without ceiling rows 0.3925 versus 0.4024. No weighted prediction had fu above 1.

Preference clauses: (a) overall lower: false; (b) both high bands lower: true; (c) 90 to <99 band no worse: false. Outcome under the approved D060 rule: weighted C is not preferred; unweighted C stays. This is a result of the approved rule, not a new decision.

Pooled member-structure fu-scale, unweighted to weighted:

| Band | MAE (log10) | Bias (log10) | Median fold error |
|---|---|---|---|
| 99 to <99.9 | 0.565 to 0.517 | +0.539 to +0.464 | 3.4x to 2.9x |
| >=99.9 | 1.031 to 0.974 | +1.031 to +0.974 | 10.9x to 9.4x |
| 90 to <99 | 0.284 to 0.318 | not reported | 1.7x to 1.8x |

Structure-level (mean of 15 held-out predictions): >=99.9 band (26 structures) within 2x 0 to 0, 10x or more off 15 to 12; 99 to <99.9 band (214) within 2x 55 to 68, 10x or more 25 to 18; 90 to <99 band (634) within 2x 418 to 388; <90 band (414) 10x or more 18 to 21; all 1,288 within 2x 634 to 633, 10x or more 63 to 58.

Observation (not a decision): a weight of about 14x on the >=99.9 band moved that band's bias by only about 0.06 log10 units, so the tail overprediction was not mainly a weighting effect in this test.

## 10. Linear calibration of unweighted arm C (D061, Approved for writing the module and tests only, 2026-12-13)

Provenance finding: the saved race predictions (`analysis/cyp_016_ppb_race_20261213/ppb_race_val_predictions.csv`, SHA-256 `e28f5a711157f2c06b4ff4825eefb11f6a295c60eb5088e163ac4348968e9f55`; 173,880 rows; arm C 19,320 = 75 cells x 250 to 265) are outer-validation predictions only. No inner held-out predictions inside any training partition exist (arm C has no inner split; the inner slice of arm D is for early stopping and was not saved). Pooling the existing outer predictions and leaving one scaffold out of a calibrator was therefore rejected, since the models that produced the other scores may have trained on that scaffold.

D061 authorizes a test of one positive-slope linear calibration on log10 fu of unweighted arm C, development data only. Per member: 5 inner scaffold-grouped folds (D055 assigner, one repetition) give out-of-fold predictions on the training partition; closed-form least squares fits y_cal = a + b*p (stop if b is not positive); (a, b) is applied to the saved outer C predictions; a full-partition refit must reproduce the saved outer C predictions within 1e-5. Judgment is paired per member with the same three clauses as D060. A pass is development evidence only; a failure means the recommendation is to freeze unweighted C with the high-binding limitation documented. Design, cautions (inner models train on about 820 rows against about 1,028; regression to the mean may limit the effect), outputs (`analysis/cyp_016_ppb_calibrated_20261213`) and exclusions are in `notes/Decisions.md` (D061). The module `cyp/scripts/ppb_calibrated.py` and tests `cyp/tests/test_ppb_calibrated.py` are written (hashes in the supporting record); the test file was edited once after writing to move two hand-checked values off a floating-point 10x boundary (a test error; module unchanged). The owner reported the 12 tests passed. A one-member local CPU timing on cell 0 gave 7.75 s per member (581 s projected for 75); refit control difference 5.0e-9; inner folds 205/204/209/207/203; slope 1.036, intercept 0.056.

**Result (2026-12-13).** Full 75-member run by the owner under D061; output in `analysis/cyp_016_ppb_calibrated_20261213/` (hashes in the supporting record); member time total 545 s. Inputs matched the frozen hashes; refit control maximum difference 5.0e-9 (tolerance 1e-5); `test_file_loaded` false. Fitted calibration across 75 members: slope mean 1.009 (SD 0.028, range 0.963 to 1.080), intercept mean 0.012 (SD 0.038); all slopes positive.

Paired difference, calibrated minus uncalibrated, mean per-member validation MAE on log10 fu (negative means calibrated better):

| Stratum | Difference | Members calibrated better |
|---|---|---|
| Overall | +0.00036 (SD 0.0015) | 34 of 75 |
| <90 band | -0.0013 | 44 of 75 |
| 90 to <99 band | +0.0024 | 27 of 75 |
| 99 to <99.9 band | -0.0016 | 46 of 75 |
| >=99.9 band | -0.0061 (SD 0.023) | 46 of 72 |

Clauses: (a) overall lower: false; (b) both high bands lower: true; (c) 90 to <99 band no worse: false. Outcome under the approved D061 rule: calibrated C is not preferred; unweighted C stays. This is a result of the approved rule, not a new decision (result note appended under D061 in `notes/Decisions.md`). Effects were negligible relative to member-to-member SDs (below one-fifth of an SD in every band except >=99.9, still about a quarter).

Pooled signed bias (predicted minus measured log10 fu), uncalibrated to calibrated: <90 -0.402 to -0.398; 90 to <99 +0.036 to +0.036; 99 to <99.9 +0.539 to +0.536; >=99.9 +1.031 to +1.024.

Structure level (mean of 15 held-out predictions, 1,288 structures): MAE 0.3797 to 0.3796; >=99.9 band (26): 10x or more off 15 to 13, within 2x 0 to 0, median fold error 10.4x to 10.1x; 99 to <99.9 (214): 10x or more 25 to 26, within 2x 55 to 56; 90 to <99 (634): within 2x 418 to 414; <90 (414): 10x or more 18 to 18. MAE without ceiling rows 0.3925 to 0.3929.

Observation (not a decision): a slope near 1 means the out-of-fold predictions were already close to calibrated on average, so the high-binding overprediction is conditional on the measured outcome (regression to the mean) and is not removed by a linear map on predictions. Recommendation (not a decision): freeze unweighted C with the high-binding limitation documented.

## 11. Feasibility check: arm C with ionization features and logD (read-only, 2026-12-13)

Question: whether unweighted arm C with pKa-derived ionization features and logD at pH 7.4 appended could be compared on development data (hypothesis: explicit ionization and partitioning information helps the high-binding tail). Nothing was fitted, no sealed file was opened, and no repository file was written; the raw fetch is held in the session scratchpad only and is not pinned in the repository. This is a result, not a decision.

**pKa.** The locked environment (`pyproject.toml`/`uv.lock`, RDKit 2026.3.6) has no pKa predictor or logD source; the repository holds no pKa or logD data. Crippen logP exists but is not a logD substitute and was not used. Open Babel 3.2.1 exists outside the lock (separate miniforge install); its pH 7.4 mode applies a fixed table of 38 generic functional-group rules (for example carboxylic acid 4.0): not measured, not trained, no PPB-label dependence, charge state only. Run on the development SMILES only, the rules changed the form of 646 of 1,288 structures, 7 of the 22 high-binding rows below the assay ceiling and 2 of the 4 at the ceiling. An unchanged form cannot distinguish neutral from no rule matched, so under the rule that a missing pKa is not neutral, about half of development, 15 of 22 and 2 of 4 would be missing. 51 development SMILES carry charges or multiple fragments, so a parent-form matching rule would be needed. Published predictors considered (MolGpKa, trained on ChEMBL molecules with ACD/Labs-predicted pKa labels; pkasolver, pretrained on Epik-calculated ChEMBL microstate pKa and fine-tuned on a small experimental set) give predicted, not measured, values, were not trained on PPB labels (ChEMBL structure overlap with PPB compounds is possible), and are new software components outside the lock. They were assessed from search results only, not from their repositories or weights; none was installed or run.

**Measured logD.** ChEMBL assay CHEMBL3301363 (document CHEMBL3301361, the same AstraZeneca deposit as the PPB assay), octan-1-ol/water pH 7.4 shake flask, documented range -1.5 to 4.5. Fetched 2026-12-13 from the ChEMBL web API (activity endpoint, 4 pages of up to 1,000 records plus the assay record, about 6 MB JSON) with the owner's permission; location at the time of the check was the session scratchpad (`az_logd_chembl`, not durable; hashes in the supporting record). Previously missing: the fetched JSON was later copied verbatim into the repository as the pin `cyp/data/az_logd_chembl3301363_2026-12-13/` (untracked; `PROVENANCE.txt` and `SHA256SUMS`; the file hashes equal the original fetch hashes); recovered 2026-12-14 from those files; the date of the copy is UNKNOWN. 4,200 records, all standard type LogD7.4, no units, no relation qualifiers, no validity comments, none null; all SMILES parsed; 4,103 distinct InChIKey connectivity blocks; 81 blocks hold more than one record, 3 with spread above 0.5 (a duplicate rule would be needed).

Coverage of measured logD on the 1,288 development structures, matched by connectivity block:

| Stratum | With measured logD |
|---|---|
| All development | 800 of 1,288 (62.1%); 488 missing |
| <90 band | 282 of 414 (68.1%) |
| 90 to <99 band | 404 of 634 (63.7%) |
| 99 to <99.9 band | 107 of 214 (50.0%) |
| 22 high-binding rows below the ceiling | 5 of 22 (22.7%) |
| 4 rows at the ceiling | 2 of 4 (50%) |
| Rows at or above 99.9% bound | 7 of 26 (27%) |

Development compounds with logD: 775 of 1,260. Coverage falls as binding rises, so missingness correlates with the outcome band; a missing-value flag would partly encode membership in the logD deposit, and only 5 tail rows would carry a value for the model to learn from.

Assessment: the tail coverage needed to test the stated hypothesis is not met for logD, and pKa has no verified, installed, in-lock source. The comparison was not run and no proxy was substituted. Pending, undecided: whether to close this line or continue (an explicit decision entry is required to continue).

## 12. Feasibility check: cpLogD v2.0 as one extra feature (2026-12-13)

Question: whether unchanged arm C versus arm C plus one predicted logD at pH 7.4 from cpLogD v2.0 (https://github.com/pharmbio/cplogd-v2.0) can be assessed. Order: stage the pinned image, offline smoke on one public molecule, then benchmark against measured logD. No PPB fitting, no sealed-set access, no GUI change; timing skipped for this pass. This is a result, not a decision.

**Staging.** Registry metadata was read before pulling. Package `ghcr.io/pharmbio/cplogd-v2.0` has tags `latest` and `latest-full` only (different builds; the cpLogD Dockerfile builds from the `latest-full` base). Pinned linux/amd64 manifest digest `sha256:281338b9b99dede22782bfdf72170680b6dcafc4669d1f508034bc93e0224a72`, inside the `latest-full` index `sha256:b4a88168...`; the manifest body hashes to the digest. Config digest (expected image ID) `sha256:5e7f1ae9...`; 14 layers, 626,024,352 bytes compressed; created 2024-02-05; source revision `03acd66d5519777170e0a896ff27f9f4afdb7d60`; entrypoint `./start-script.sh`, user jetty2, port 8080. Route: pulled by digest on epyc2 (Docker Engine 24.0.7, amd64), image ID checked, saved to `cplogd_v2_amd64_281338b9.tar`, archive hash recorded and verified after transfer (owner reported both checks as expected; the archive hash value and SIF size were not supplied), sent by scp via the CoreHPC bastion (transit only) to the login node, SIF built from the local archive with Apptainer 1.5.5 (no pull on CoreHPC). Destination `/mnt/fac/CX900004_DS117/tripwire-project/cplogd_v2/`. SIF SHA-256 `002e12094e068d38606df7bcf2b182dbb6e5aa02d00f911c1650a963aebd3232`. Model file in the image `/var/lib/jetty/model.jar`, 209,668,452 bytes, SHA-256 `476eb55b02a0399a0d5951169897f50f4cd1ef8e3c2da6bde595f1f738bd216e`; model name cpLogD_v2, version 1.0.0+2023-12-07T10:35:33.800795Z.

**Terms (none established for the model).** The cpLogD repository has no license (GitHub API license field null, LICENSE returns 404; last pushed 2024-02-05). The image label `org.opencontainers.image.licenses` reads GPL-3.0; it is self-declared, probably inherited from the server base, and is not a statement about the model. The server software `arosbio/cpsign_predict_services` is GPL-3.0. CPSign (embedded) is dual licensed (GPL with additional Aros Bio terms, or commercial); the additional terms were not read. Model and training data: no terms stated. The owner states use is non-commercial and internal; this does not establish cpLogD's terms. A repository README note that CPSign is open source for non-commercial use refers to CPSign, not cpLogD.

**Offline smoke (Slurm batch, cpu partition, offline compute node gcpu2-06; ethanol only, no development structures, nothing sent to a hosted API).** The server was started through the SIF runscript with `--pwd /home/jetty2/app` and a read-only bind of a one-line `http.ini` (`jetty.http.host=127.0.0.1`, port 8080; SHA-256 `f582012706664f78f8463ed62f6521ca1f0ef0dbad7f9ae718ad9c8d0cf6b06f`) over the image's stock `start.d/http.ini` (stock default host 0.0.0.0, commented). The pre-start `--list-config` check showed `jetty.http.host = 127.0.0.1`; the listener appeared as `::ffff:127.0.0.1:8080` (IPv4-mapped loopback). Final job 3612330 (`smoke2.sbatch` SHA-256 `9d30631caa93de7ec65e3a930cd4fd98db4145b6712446d6dd0d5d103234dde1`; COMPLETED 0:0, 26 s): offline probe unreachable; staged SIF hash equal; `/api/v2/health` 200; `/api/v2/modelInfo` 200 (cpLogD_v2, version above); `/api/openapi.json` 200; GET `/api/v2/predict?molecule=CCO&confidence=0.8` returned 200 with midpoint -0.31, lower -0.579, upper -0.042; confidence 0.9 returned midpoint -0.31, lower -0.699, upper 0.078; POST text/plain body CCO with confidence 0.8 returned a response identical to the GET. The midpoint was identical across both confidences and both routes. The server was stopped by process group, the port closed, and no stray process remained. Verdict PASS. Artifacts under `smoke/run_3612330` on CoreHPC (checksums in the supporting record).

Context only: two earlier attempts were corrected before the final job. One stopped itself because the loopback allowlist omitted the IPv4-mapped form (false negative, no request sent). The other passed health and modelInfo but the prediction returned 400, because this image requires the confidence parameter although its local spec marks it optional (the hosted spec's example without confidence is not valid on this image); its stop step also left the process to job end. Both were fixed in `smoke2.sbatch`. Local spec facts: GET and POST `/api/v2/predict`; response fields smiles, lower, upper, predictionMidpoint, confidence, modelName; confidence is a number from 0 to 1.

**Training data (read-only, from the repository).** The repository publishes `train_and_evaluate_model/training_set.csv.gz` (28,203,566 bytes) and `validation_set.csv.gz` (1,739,373 bytes), produced by `split_dataset.py` from `download_dataset/cx_logd.csv.gz` (30,594,530 bytes) with a fixed seed (random_state 898124; 100,000 validation records). The label is ChEMBL v33 `cx_logd` (ChemAxon CX LogD; a calculated property per background knowledge, which the repository page does not state) over about 2.2 million compounds. The README reports no MAE; the published RMSEP 0.315 is against these calculated labels, not assay measurements. An earlier statement that no split files are published was wrong. Whether `model.jar` was trained from exactly these files is not verified (the model build date 2023-12-07 precedes the repository's last push). The two published files were later obtained for the overlap audit (below; hashes and row counts in the supporting record).

**Offline inference on development structures.** CoreHPC job 3612379 (cpu node gcpu2-06, offline) ran `cplogd_infer.sbatch` on `dev_input.tsv`: the 1,288 frozen development structures (InChIKey and SMILES only, no labels, taken from `structures_dev.csv`). Verified inside the job: input hash, staged SIF hash, effective `jetty.http.host` 127.0.0.1 and a loopback-only listener. 1,288 of 1,288 POST requests returned HTTP 200 at confidence 0.8; requests took 12 s and the whole job 40 s (requested wall 40 min; timing was waived for this pass). The local copy of `predictions.tsv` in `analysis/cyp_016_cplogd_infer_3612379/` equals the job's SHA256SUMS. Enantiomer pairs receive identical predictions (the predictor is 2D and stereo-blind). Dev-only; no sealed file read; nothing fitted.

**Training-overlap audit.** `cplogd_bench.py audit-overlap` (output `analysis/cyp_016_cplogd_overlap_20261213/`) compared the development structures with the published `training_set.csv.gz` (2,211,523 rows, 11 unparsed) and `validation_set.csv.gz` (100,000 rows, 1 unparsed). Of 1,288 development structures: 1,230 (95.5%) exact InChIKey in training; 10 connectivity-block only; 5 parent-fragment only; 43 confirmed non-overlap; 45 exact matches in the validation file. The training labels are calculated ChemAxon logD, so no PPB labels are involved; the consequence is that a measured-logD benchmark is mostly on structures the model has seen. Caveat: the deployed `model.jar` is not proven to be trained from these exact published files.

**Benchmark against AstraZeneca measured logD** (ChEMBL CHEMBL3301363; `cplogd_bench.py score`; output `analysis/cyp_016_cplogd_benchmark_20261213/`). Prediction coverage is 1,288 of 1,288, including all 22 below-ceiling and 4 at-ceiling tail rows; measured logD covers only 7 of those 26. Matched on connectivity block with the median of duplicates: n = 800 (775 blocks), MAE 0.796, RMSE 1.006, bias (predicted minus measured) +0.010, R2 0.296, Spearman 0.696. MAE is 0.795 without the 1 conflict block, 0.797 without assay-limit values and 0.796 without both. Median absolute error 0.652; 261 of 800 have error above 1 log unit and 39 above 2. Largest misses are about 2.4 to 2.9 log units in both directions (for example CHEMBL1668935 -2.93, CHEMBL957 +2.85).

| Stratum | n | MAE | Bias |
|---|---|---|---|
| <90 band | 282 | 0.754 | -0.116 |
| 90 to <99 band | 404 | 0.827 | +0.001 |
| 99 to <99.9 band | 107 | 0.793 | +0.333 |
| >=99.9 below ceiling | 5 | 0.497 | +0.497 |
| At ceiling | 2 | 1.354 | +0.974 |
| Exact in training | 770 | 0.799 | not reported |
| Connectivity block only | 7 | 0.597 | not reported |
| Parent fragment only | 4 | 0.279 | not reported |
| Confirmed non-overlap | 19 | 0.835 | not reported |

No accuracy gap by overlap class is visible, so the error of about 0.8 against measurements reflects calculated-versus-measured logD and not memorization (small non-overlap strata). Tail rows with measured logD have errors +0.08, +0.71, +0.55, +1.09 and +0.05 (below ceiling) and -0.38 and +2.33 (CHEMBL787, at ceiling). Mean interval width at confidence 0.8 is about 0.48 log units in every band; observed errors against measurements are much larger, so the intervals describe agreement with calculated logD and not with assay values. The published RMSEP 0.315 is against calculated labels.

Descriptive signal check (not a gate): Spearman of predicted logD with log10 fu over all 1,288 development structures -0.453 (<90 band -0.266; 90 to <99 -0.168; 99 to <99.9 -0.098; >=99.9 below ceiling +0.241); measured logD on its 800 structures -0.313. Within the two high bands the single-column signal is weak.

Assessment: the image runs offline and predictions exist for all development structures, including the whole tail; benchmark complete; no PPB fitting done. The one matched development comparison (arm C versus arm C plus predicted logD) is proposed and not approved, and no decision has been made (an explicit decision entry is required to run it). Terms of use remain unestablished (above).

## 13. Feasibility check: pKa at pH 7.4 as a comparator feature (pkasolver-lite, 2026-12-13)

Request scope: add a pKa-at-pH-7.4 comparator (arms C, C+logD, C+pKa, C+logD+pKa) using pkasolver-lite at a pinned release, with an offline smoke test (known acid, known base, known unionizable molecule, genuine no-site versus failure), then development coverage including the 22 below-ceiling and 4 at-ceiling tail rows; no fits until coverage is seen; if pKa does not check out, the comparison stays logD-only. Feasibility only: no PPB fitting, no sealed file read, no frozen-development structure used for scoring. This is a result, not a decision.

**Pin.** github.com/mayrf/pkasolver tag v0.3 (2022-03-25), commit `3ce0304fcedba64eccaafc35e7df49b8bc9d3ece`, MIT. There is no separate lite package: pkasolver-lite is the model bundled in this package (experimental data only, no Epik transfer learning). No PyPI package named pkasolver exists (404), so the pin is the GitHub commit archive: 99,449,232 bytes, SHA-256 `0450ad0679ee267801a7e552baaa833606ef1a547cadfe0e16d7b48b2997bafe`, package-tree digest `a193ac6c57797f24b29e22e740eb69a1ea49b40cf2423e303bc60f2bdc1c28b0`. Four download attempts were needed (three were cut off). Pin record: `cyp/data/pkasolver_v0_3_pin_2026-12-13/` (`PROVENANCE.txt`, `SHA256SUMS`, freeze files). Published performance (Mayr et al., Front. Chem. 2022), lite model, monoprotic molecules only: Novartis test MAE 0.86 / RMSE 1.13; Literature test MAE 0.56 / RMSE 0.82. Stated limits: not necessarily suitable for polyprotic molecules, tautomers never changed, unusual charge states possible.

**Environment.** Isolated uv venv at `/Users/mileshuang/pkasolver_env_20261213/venv`, outside the project lock: CPython 3.12.14, torch 2.14.1, torch_geometric 2.8.1, rdkit 2026.03.6, numpy 2.5.5, pandas 3.1.2 (54 packages). Code differs from the paper's description: `QueryModel()` takes no arguments and loads 25 of the 50 shipped weight files; the protonation reference is a Dimorphite pH 7.0 state with no pH argument (a pH 7.4 value would have to be derived from per-site pKas); Dimorphite results pass through `./test.pkl` in the working directory via a Python subprocess; cairosvg (drawing only) is stubbed because native libcairo is absent.

**Smoke test** (`cyp/scripts/pka_smoke.py`, `cyp/tests/test_pka_smoke.py`; network blocked). Earlier attempts stopped on environment issues: a missing pandas import; shipped weights in the torch-geometric 2.0.1 layout (the repository's conda file pins 2.0.1) while 2.8.1 builds a different GIN, so a compatibility network was written, its layer names and shapes were verified equal to the checkpoint and a strict load succeeded; and a numpy 2.5 incompatibility in the pinned code (`float()` of a size-1 array in the 25-model averaging, reproduced with numpy alone), replaced on the harness side. Final attempt (report `analysis/cyp_016_pka_smoke_20261213_r2/pka_smoke_report.json`): the regression gate FAILED. The gate required reproducing the package's own nine regression values (five raw predictions plus piperidine, acetic acid anion and fumaric acid through the full pipeline) at numpy isclose tolerance (rtol 1e-5, atol 1e-8), with two forward variants of the rebuilt GIN declared in advance. Raw anchors, expected versus got:

| Anchor | Expected | No activation after last convolution | Activation after every convolution |
|---|---|---|---|
| 1 | 1.7956 | 23.78 | 4.6034 |
| 2 | 11.9061 | 35.98 | 9.7805 |
| 3 | 4.6185 | 5.0102 | 4.1945 |
| 4 | 5.2171 | 8.5229 | 4.9864 |
| 5 | 11.1422 | 35.9455 | 10.9841 |

Neither variant reproduces any anchor. No molecule (acid, base, no-site, failure check) was scored, no development coverage was computed and no PPB fit was done. Nothing was tuned after the miss.

**Old-stack attempt (x86_64 under Rosetta, 2026-12-13).** The old-stack route was chosen. A first resolve with rdkit 2026.3.6 failed because that RDKit has no macOS x86_64 wheel; a re-resolve with rdkit 2025.9.3 succeeded (36 pins), so RDKit differs from the project lock (2025.9.3 against 2026.3.6). uv offered no macOS x86_64 CPython, so micromamba 2.10.0 osx-64 (from micro.mamba.pm; archive hash not checked against a published value) created CPython 3.10.22, and the 36 pinned packages were pip-installed. Imports verified: torch 1.12.1, torch_geometric 2.0.1, torch_scatter 2.1.0, torch_sparse 0.6.15, rdkit 2025.09.3, numpy 1.26.4, GINConv. Environment `/Users/mileshuang/pkasolver_env_20261213_x86/`; hashes in the supporting record. The harness gained a `--native-stack` mode (`cyp/scripts/pka_smoke.py`): pinned code and its own GINpKa unmodified, no compatibility layer, no numpy patch, the same nine-anchor gate and tolerances (rtol 1e-5, atol 1e-8), one declared variant ("native"); default behavior unchanged. Tests: 18 passed, 2 skipped (assistant-run through `scripts/run_tests.sh`).

Result (run on the old stack, output pasted; network possible, not offline; gate 3.13 s; report `analysis/cyp_016_pka_smoke_20261213_native/pka_smoke_report.json`): the regression gate FAILED with the pinned code unmodified.

| Anchor (raw) | Expected | Got (native stack) |
|---|---|---|
| bis-quinolinium amine | 1.795648 | 4.603437 |
| bis-quinolinium amide | 11.906086 | 9.780464 |
| acetic acid | 4.618539 | 4.194462 |
| pyridine | 5.217109 | 4.986368 |
| piperidine | 11.142234 | 10.984098 |

No molecule was scored, no coverage was computed, nothing was tuned. Observation (inference, not a diagnosis): the native-stack values equal the earlier compatibility-layer "activation after every convolution" variant values (4.60, 9.78, 4.19, 4.99, 10.98), so the compatibility reconstruction was not the cause of the earlier failure; the pinned v0.3 code with the shipped weights does not reproduce the package's own regression values even on the old torch and PyG stack. Cause UNKNOWN; untested candidates: the weights or ensemble differ from what the test values were made with (for example 25 of 50 shipped models loaded), or the test values come from a different model state.

Assessment after the regression gate: no pKa value from either setup may be used on that evidence alone, and the gate FAIL stands as recorded (diagnostic only from D062 on). No PPB fit was done; no decision exists on arm C versus arm C plus logD.

**Novartis test-set check (D062, Approved as the criterion; full run performed, PASS).** The regression gate no longer judges the pKa feature check. pkasolver-lite is scored on the Novartis test set shipped with the pinned source (280 records, SHA-256 `c927b64f...a22019d6`) against the measured pKa, using the package's own pair-building and prediction path unmodified on the old native stack (x86_64 Rosetta, torch 1.12.1, PyG 2.0.1, rdkit 2025.9.3). Pass criterion fixed before the run: MAE over scored records at most 1.0 (published lite reference MAE 0.86, RMSE 1.13, monoprotic only; reference, not threshold). Unscored classes (no_pair, predict_failure) are reported, never dropped; ChemAxon marvin_pKa builds the pair only and is never a target; overlap with the cpLogD training file is report-only. A pass only allows pKa to be offered as a candidate for the later matched development comparison, which needs its own decision; no PPB fit is authorized. Driver `cyp/scripts/pka_novartis.py` and tests `cyp/tests/test_pka_novartis.py` (11 passed, assistant-run; `test_pka_smoke.py` unchanged, 18 passed, 2 skipped); hashes in the supporting record.

Timing check (user-run, `--limit 5`, cannot pass; `analysis/cyp_016_pka_novartis_timing_20261213/`): 5/5 scored, 0 no_pair, 0 predict_failure; setup 0.7 s, predict 0.7 s for 5 records (about 40 s for 280, an estimate). n=5 MAE 0.946, RMSE 1.042, bias +0.789 (all basic sites); ChemAxon MAE 0.872 and constant-mean MAE 1.096 on the same five. Too small to interpret; no verdict.

**Full run (user-run, output pasted; `analysis/cyp_016_pka_novartis_20261213/`, hashes in the supporting record).** Verdict PASS against the pre-fixed MAE <= 1.0. The script hash recorded in the report matches the reviewed script. 280 records in file; scored 280, no_pair 0, predict_failure 0. Setup 0.7 s, predict 30.6 s.

| Subset | n | MAE | RMSE | Bias |
|---|---|---|---|---|
| Overall | 280 | 0.854 | 1.104 | +0.154 |
| Acidic | 112 | 0.988 | 1.304 | +0.061 |
| Basic | 168 | 0.764 | 0.948 | +0.216 |

Overall: within 1 unit 0.654, R2 0.770. Published lite-model reference on this set (reference only): MAE 0.86, RMSE 1.13. Context: ChemAxon marvin_pKa MAE against measured 0.856; constant-mean MAE 2.067. Overlap with the shipped training file (stereo-stripped canonical SMILES): 2 of 280 test records among 5,832 unique training structures (report-only; the file name's no-training-data claim holds approximately, not exactly).

Interpretation (inference, not established fact): the MAE reproduces the published figure closely (0.854 against 0.86), which supports the shipped weights being sound and the package's hard-coded regression anchors (`test_query.py`, skipped on the project's CI) being stale or tied to different weights. This was not tested; the pinned tarball has no git history.

Limits: the check used the file's known reaction centre and its ChemAxon-calculated pKa to build each protonated/deprotonated pair, so it validates the model's pKa regression, not the full pipeline (Dimorphite enumeration, automatic site detection, polyprotic handling), which has never been exercised successfully here (the pipeline anchors were never reached). The set is monoprotic only per the paper.

Consequence under D062: pKa may be offered as a candidate feature for the later matched development comparison. Not approved: any pKa feature definition, the full 1,288-structure development coverage run (needs its own go), any PPB fit, the matched comparison.

**Full-pipeline coverage script and timing check (2026-12-13).** Written and tested (assistant-run through `scripts/run_tests.sh`, 11 passed): `cyp/scripts/pka_coverage.py` and `cyp/tests/test_pka_coverage.py` (hashes in the supporting record). Purpose: descriptive pKa coverage of the 1,288 frozen development structures through the full pkasolver pipeline (Dimorphite enumeration, site detection, 25-model ensemble). Inputs are hash-verified; labels are used only for band and ceiling grouping; no threshold, feature definition or fit. A smoke gate (benzoic acid, propranolol, toluene, an unparseable SMILES; ranges unchanged) runs first and blocks the structures if it fails.

Timing check (user-run, output pasted; native stack, 1 worker, `--limit 8`, network possible; `analysis/cyp_016_pka_coverage_timing_20261213/`):
- Full-pipeline smoke gate PASS: benzoic acid one acidic site 4.03 (accept 3.0 to 5.5); propranolol basic site 9.54 (accept 8.0 to 10.5); toluene no_site; unparseable SMILES reported as a failure distinct from no_site. This is the first successful run of the full pipeline on this stack.
- 8 evenly spaced development structures (7 in the 90 to <99 band, 1 below 90): 8 with sites, 0 no_site, 0 failure, 0 timeout. Seconds per structure: mean 2.7, median 2.3, max 4.1; wall 26 s. Extrapolated about 59 min for all 1,288 at 1 worker (estimate from 8 structures, not measured).
- 6 of 8 structures returned 3 or more sites (up to 8, for example 5 basic plus 2 acidic on one structure). A derived expected net charge at pH 7.4 (independent sites) ranged from -0.02 to 0.93 on these 8.

Observation (inference and open question, not a decision): coverage looks high, but the pipeline enumerates many microstate sites on drug-like molecules (several low-pKa aromatic basic sites, weakly acidic NH sites), and the independent-site charge sum may double count related microstates. Whether a definition from all sites or from only the most basic and most acidic pKa is more sensible is undecided and untested. Dimorphite printed "poorly formed SMILES" warnings for some enumerated states (benign as far as seen; not investigated).

**Full 1,288-structure coverage run (user-run with explicit approval, output pasted; `analysis/cyp_016_pka_coverage_20261213/`, hashes in the supporting record).** Verdict COMPLETE (descriptive; no threshold set). The script hash recorded in the report matches the reviewed script. Native stack, 4 workers, 300 s per-structure limit; the smoke gate passed again. 1,288 of 1,288 structures run; wall 1,044 s (17.4 min); per structure mean 3.2 s, median 2.5 s, max 85.3 s. Outcomes: sites 1,275, no_site 13, failure 0, timeout 0.

| Band | n | sites | no_site |
|---|---|---|---|
| <90 | 414 | 409 | 5 |
| 90 to <99 | 634 | 627 | 7 |
| 99 to <99.9 | 214 | 214 | 0 |
| >=99.9 below ceiling | 22 | 21 | 1 |
| >=99.9 at ceiling | 4 | 4 | 0 |

- Site counts: 0 sites 13, 1 site 110, 2 sites 148, 3 or more 1,017 (79 percent of structures); up to 22 sites on one structure (5 structures at 22). Flags: charged input 51 (49 with sites, 2 no_site); multi-fragment 0; sites outside pH 0.5 to 13.5: 0. Per-site ensemble SD median 0.55, max 1.72.
- Descriptive counts from the rows: of 1,275 structures with sites, 1,219 have at least one basic site and 1,081 at least one acidic site; 426 have a most-basic pKa >= 7.4; 294 have a most-acidic pKa <= 7.4.
- Derived expected net charge at pH 7.4 (independent-site Henderson-Hasselbalch sum) ranges -5.5 to +3.19 overall; band medians are near 0, but the absolute value exceeds 0.5 for 224 of 414 (<90), 305 of 634 (90 to <99), 98 of 214 (99 to <99.9), 10 of 22 (>=99.9 below ceiling) and 4 of 4 (at ceiling).
- Tail rows (listed individually in the rows jsonl): all 22 below-ceiling and 4 at-ceiling structures returned sites except one below-ceiling structure with no_site (an enone, plausibly non-ionizable).
- The 13 no_site structures include plausibly non-ionizable ones (chalcone, steroid lactones, coumarin, a pyridone, a sulfonyl benzoxaborine pair) and two quaternary ammonium compounds (permanently charged), but also two likely misses by chemistry: a tertiary-amine tricyclic (`CC(CN(C)C)CN1c2ccccc2CCc2ccccc21`, a basic amine) and a benzothiophene amidine (`N=C(N)c1cc2c(-c3ccccc3)cccc2s1`, a strongly basic amidine). These are observations from reading the rows, not validated against measured pKa; the project data (`structures_dev.csv`, the TDC PPBR file, the AstraZeneca logD pin) contain no measured pKa for the development compounds.

Inference (not a decision): site coverage is about 99 percent, but the all-sites independent charge sum is not credible as a feature (79 percent of structures with 3 or more sites, charges to -5.5 and +3.2, apparent double counting of related microstates, weak NH acids at pKa about 9 to 10, aromatic nitrogens at pKa 3 to 6). Coverage therefore does not establish that a pKa feature is usable. Two restricted definitions (most basic and most acidic pKa) were only counted, not evaluated.

**Candidate definitions and audit from saved outputs (D063, 2026-12-13).** The summed net-charge feature is dropped. Two candidates remain: the lowest acidic pKa and the highest basic pKa per structure, taken from the saved development outputs; candidates only, audit-first, report only (scope and exclusions in D063). Audit read of `analysis/cyp_016_pka_coverage_20261213/pka_coverage_rows.jsonl` (SHA-256 in the supporting record; assistant-run read, no model run):

- Saved detail is limited. Each site keeps kind (acid or base), pKa, ensemble SD and the reaction-centre atom index. The protonated/deprotonated pair that produced the site is not saved, and the index frame (input SMILES or the pipeline's protonated molecule) is not saved. In the input SMILES the centre index lands on N for 4,959 of 5,456 sites, O for 486, C for 9 and S for 2 (all indices within atom count), so the frame is probably but not provably the input numbering. Functional-group and pair plausibility cannot be traced from the saved outputs; tracing it would need a rerun that also saves the pair (not approved, not done). Tail rows (26) were therefore not audited at site level on the first run's output. (Historical status: the pair-saving rerun and site-level audit below resolve this.)
- Definedness: the lowest-acidic-pKa column is defined for 1,081 of 1,288 structures and the highest-basic-pKa column for 1,219 of 1,288. Acid-kind sites by centre element: N 1,444, O 484, C 6, S 1; base-kind sites: N 3,515, C 3, O 2, S 1.
- Lowest acidic pKa deciles (1,081 values): 4.7, 6.4, 7.7, 8.1, 8.5, 8.7, 9.0, 9.2, 9.6; 294 are <= 7.4 and 317 are >= 9. Highest basic pKa deciles (1,219 values): 4.1, 4.8, 5.3, 5.7, 6.2, 7.0, 7.6, 8.0, 8.6; 426 are >= 7.4, 71 are >= 9 and 298 are < 5. Inference, not verified site by site: most selected acidic values are weak N-H acids around pKa 8 to 10 and most selected basic values are low-pKa aromatic-type nitrogens, so both columns are likely dominated by weak or doubtful sites.

| Band | n | acid column defined | base column defined | no_site |
|---|---|---|---|---|
| <90 | 414 | 322 | 402 | 5 |
| 90 to <99 | 634 | 550 | 595 | 7 |
| 99 to <99.9 | 214 | 185 | 199 | 0 |
| >=99.9 below ceiling | 22 | 20 | 20 | 1 |
| >=99.9 at ceiling | 4 | 4 | 3 | 0 |

- The 13 no_site calls reviewed from structure only (assistant chemistry judgement, no measured pKa; no_site does not mean neutral, and none becomes pKa 0): no applicable site (9): chalcone (the one below-ceiling tail row), two quaternary ammonium esters (permanently charged), two steroid lactones, a methoxsalen-type furocoumarin, an N-substituted pyridone, a rofecoxib-type lactone and an N,N-disubstituted uracil. Likely missed site (2): a trimipramine-like tertiary aliphatic amine and a benzothiophene amidine. Unknown (2): the two benzodiazaborine B-OH compounds. This refines the earlier no_site reading above (the benzoxaborine pair is now read as benzodiazaborine B-OH compounds, unknown, and the furocoumarin, uracil and lactone calls are added).

**Pair-saving rerun (user-run with explicit approval, output pasted; `analysis/cyp_016_pka_coverage_pairs_20261213/`, hashes in the supporting record).** `pka_coverage.py` gained a `pair_record` that saves each site's protonated/deprotonated pair (tests 12 passed, assistant-run). Wall 1,032 s, 4 workers. Outcomes unchanged: 1,275 sites, 13 no_site, 0 failure, 0 timeout. Assistant comparison with the first run: same 1,288 structures, identical outcomes and site counts, and all 5,456 sites identical in kind, centre and pKa (maximum absolute pKa difference 0.0). The rerun therefore reproduces the first run exactly and adds the pair. no_site rows carry no pair.

**Site-plausibility audit from the saved rows (report only, 2026-12-13).** `cyp/scripts/pka_site_audit.py` (tests 21 passed, assistant-run) reads the saved rows only: no model run, no fit, no sealed access. Selection follows D063 (lowest acidic pKa and highest basic pKa per structure). For each selected site it records the value, the centre atom index in the pipeline's own molecule, element, a rule-based functional group, a pair integrity check (same graph and atom maps, centre differs by one H and one charge, label agrees with the protonated centre charge) and a status from screening pKa windows per group. The windows and group rules are coarse heuristics written in the script before the results were read; they are not fitted and not measured pKa. Doubtful sites are flagged, never replaced by the next value. Outputs in `analysis/cyp_016_pka_site_audit_20261213/` (`selected_sites.csv`, `site_audit_summary.json`, `tail_26_selected_sites.md`). A first version of the integrity check wrongly compared aromatic bond types; it was corrected to connectivity before the reported run.

- Pair integrity ok for all selected sites. Selected sites whose centre element sequence does not match the input SMILES: 5 (index frame not guaranteed for those).
- Acid column (defined for 1,081; 194 have sites but no acidic site; 13 no_site): supported 306, doubtful_group 719, doubtful_value 56. Groups of the selected acid site: amide/urea/carbamate NH 400, carboxylic acid 181, aryl amine NH 161, aliphatic alcohol OH 129, sulfonamide NH 69, phenol OH 57, azole NH 29, imide NH 21, acylsulfonamide NH 20, hydroxamic/N-OH 10, tetrazole NH 4.
- Base column (defined for 1,219; 56 have sites but no basic site; 13 no_site): supported 763, doubtful_group 346, doubtful_value 110. Groups of the selected base site: aliphatic amine 474, amide N 311, anilinic/heteroaryl-amine N 213, pyridine-type N 113, azole N 37, amidine/guanidine 36, other N 35.

Status by band (supported / doubtful_group / doubtful_value):

| Band (fu-based) | Acid | Base |
|---|---|---|
| <90 | 56 / 250 / 16 | 265 / 108 / 29 |
| 90 to <99 | 169 / 358 / 23 | 362 / 175 / 58 |
| 99 to <99.9 | 72 / 99 / 14 | 120 / 58 / 21 |
| >=99.9 below ceiling | 6 / 11 / 3 (2 missing) | 15 / 4 / 1 (2 missing) |
| >=99.9 at ceiling | 3 / 1 / 0 | 1 / 1 / 1 (1 missing) |

Tail (26 structures, listed per site with value, atom index, element, group, status and pair in `tail_26_selected_sites.md`; below-ceiling and at-ceiling kept separate). At ceiling, acids: three supported (a thiazolidinedione-type imide NH 6.89; two carboxylic acids 5.16 and 5.28) and one doubtful aryl-amine NH 9.11. At ceiling, bases: an oxazole-type N 3.85 supported (the label "pyridine-type N" is coarse), a quinoline-type N 7.00 flagged doubtful_value at the window edge, an NH2+ sulfonamide-type N 7.22 doubtful_group, and one structure with no basic site.

Missed-site screen from input SMILES: 187 structures contain a carboxylic acid, 6 of them with no carboxylic-acid site among the returned sites; 487 contain an aliphatic amine, 9 of them with no aliphatic-amine site. The 13 no_site classifications (9 no applicable site, 2 likely missed, 2 unknown) are unchanged.

Inference (not established): the acid column is mostly a weak N-H or alcohol value on structures without a real acid (about two thirds of selected acid sites are in groups not normally acidic in water), whereas real acids (carboxylic, sulfonamide, phenol, acylsulfonamide, imide, tetrazole) are mostly captured when present; the base column is cleaner (about 63 percent supported) but 311 selected base sites are amide-type N. Limits: screening windows and group rules are coarse heuristics; no measured pKa; this is plausibility only, not accuracy and not PPB benefit.

Recommendation given (not a decision): keep the comparison logD-only unless a group-gated definition (count only sites in non-doubtful groups, missing otherwise) is explicitly approved. If any pKa column is ever tested, the missing-value rule would be NaN, with no rows dropped and nothing set to 0.

Outcome (D064, Approved, 2026-12-13; wording corrected 2026-12-13): the pKa candidates (lowest acidic pKa, highest basic pKa, from pkasolver-lite v0.3 site outputs) are rejected in this form before any fitting and are not carried into the PPB comparison, which stays logD-only. This is not a failed PPB experiment: no pKa feature was fitted, scored against PPB or compared on the development folds, so there is no PPB result for or against pKa, and nothing is claimed about whether pKa carries PPB information or about pkasolver accuracy (the Novartis check under D062 passed on its own terms). Any other pKa source or construction would need its own decision. The PPB comparison decision rule (D060/D061) is unchanged and the sealed test set stays closed. Basis: 719 of 1,081 selected acid sites flagged doubtful_group (plus 56 doubtful_value) and 456 of 1,219 selected base sites flagged doubtful_group or doubtful_value (about 37 percent), mostly amide-type NH or N. The group-gated variant was not approved. This rejects the pKa line for Addition 3 in this form; the pKa scripts, pins, environments and outputs are preserved unchanged. Not started or approved: the matched development comparison, any PPB fit, the unweighted-C freeze, the sealed-test scoring, human PK lookup, exposure or GUI work, README changes, merge.

## 14. Matched development comparison: arm C versus arm C plus predicted logD (D065, Approved; timing check and full run performed 2026-12-14)

Decision: D065 (decision date 2026-12-13; the first attempt to record it, on 2026-12-14, failed on an API error before any text was written, so it is recorded 2026-12-14; this is the original approval date plus the recording date). Approved: the decision entry, the script, its tests, a single-cell timing check and, after the timing was seen, the full 75-member run (explicitly approved). Both runs were done on the local CPU (1 LightGBM thread), no CoreHPC job.

Design (full text in D065): `cyp/scripts/ppb_logd.py` reuses the frozen ppb_data, ppb_head, ppb_run and ppb_weighted code unchanged; the same 75 members, folds, target log10 fu, frozen updated-T121 encoder and every LightGBM parameter; the only difference is the cpLogD v2.0 predictionMidpoint (`analysis/cyp_016_cplogd_infer_3612379/predictions.tsv`, section 12) appended as the last column. The run stops on any hash mismatch, duplicate, missing, non-200 or non-finite logD record; the unweighted C refit must reproduce the saved race predictions within 1e-5. Judgment: the D060/D061 three-clause rule, paired per member, with signed error and 10-fold-miss counts by band reported descriptively.

Module and tests: assistant-run tests via `scripts/run_tests.sh`: `test_ppb_logd.py` 16 passed, `test_ppb_weighted.py` 11 passed. Hashes and run outputs are in the supporting record.

Timing check (`analysis/cyp_016_ppb_logd_timing_20261214`): 6.18 s for cell 0, 464 s extrapolated for 75 members (a straight multiple, not a guarantee). The control passed: the unweighted C refit reproduced the saved race predictions to a maximum absolute difference of 5.0e-9 (tolerance 1e-5); 1,288 logD values joined; all input hashes matched; test_file_loaded false.

Full run (`analysis/cyp_016_ppb_logd_20261214`, `ppb_logd_summary.json` SHA-256 `ba93ff87...4329`; remaining hashes in the supporting record): the script hash recorded in the summary matches the reviewed script; control maximum absolute refit difference 4.9996714546196586e-09; member seconds total 359.8; test_file_loaded false; no sealed file read.

Result (development only, selection-biased, folds overlap; 75 members, paired per member on identical held-out rows, C plus logD minus unweighted C refit, validation MAE on log10 fu; negative means C plus logD is better):

- Overall: mean paired difference -0.00594 (SD 0.00589), 61 of 75 members better. Mean overall MAE 0.3888 (C plus logD) versus 0.3947 (C), a 1.5 percent relative reduction. The paired difference is negative in all 15 (repetition, seed) groups (range -0.0017 to -0.0095).

| Band (fu bound) | Mean paired difference | SD | Members better |
|---|---|---|---|
| <90 | -0.00844 | 0.01165 | 55/75 |
| 90 to <99 | -0.00165 | 0.00879 | 41/75 |
| 99 to <99.9 | -0.00923 | 0.02031 | 54/75 |
| >=99.9 | -0.03968 | 0.06084 | 56/72 |

Three members have no held-out >=99.9 structure and are left out of that band's mean.

- D060/D061 three-clause rule as fixed in D065: (a) lower overall, met; (b) lower in both the 99 to <99.9 and >=99.9 bands, met; (c) 90 to <99 no worse, met. The rule therefore prefers C plus logD over unweighted C. The 90 to <99 difference is within noise (41 of 75 members better).

Descriptive, pooled over members, C plus logD versus C:

| Band | MAE (log10 fu) | Signed error (predicted minus measured, log10 fu) | 10-fold misses (abs error >= 1) |
|---|---|---|---|
| <90 | 0.4275 vs 0.4361 | -0.391 vs -0.402 | 315 vs 336 (all fu underpredicted) |
| 90 to <99 | 0.2826 vs 0.2843 | +0.029 vs +0.036 | 83 vs 88 |
| 99 to <99.9 | 0.5559 vs 0.5652 | +0.526 vs +0.539 | 392 vs 420 (all overpredicted) |
| >=99.9 | 0.9904 vs 1.0310 | +0.990 vs +1.031 | 190 vs 210 (all overpredicted) |

Totals: 980 versus 1,054 ten-fold misses of 19,320 pooled predictions (7 percent fewer). fu is still overpredicted about 10-fold in the top band for both arms (median fold error 9.76 versus 10.87).

Interpretation (not a decision): the pre-fixed rule is met, but the gain is small and development-only. Caveats: (i) 95.5 percent of development structures are in the cpLogD training set, so the development logD values are close to the predictor's own training labels and the gain could shrink on sealed structures whose overlap is unknown; the earlier benchmark against measured logD (section 12) showed no accuracy change by overlap class, but with only 19 non-overlap structures; (ii) the >=99.9 band rests on 26 structures; (iii) a systematic overprediction of fu at high binding (about 3-fold at 99 to <99.9 and about 10-fold at >=99.9) remains for both arms; (iv) using C plus logD would add a runtime dependency on the cpLogD predictor (Apptainer image on CoreHPC, non-commercial licence use) for every new compound, and sealed scoring would need a cpLogD run on the 326 sealed structures first, which needs its own go. This does not freeze anything and does not change the D059 winner.

Expectation and limits (written before the run): little gain is expected (weak earlier within-band Spearman of predicted logD with log10 fu); whether logD adds anything beyond the embedding is untested; 95.5 percent of development structures are in the cpLogD training set (calculated labels, not PPB). Not authorized: any pKa feature, freezing arm C plus logD, sealed scoring (a cpLogD run on the sealed structures would first need its own go), GUI, README, merge, human PK lookup, TDI labels.

## 15. Claim boundary

Established: the file pin and its hashes, the multi-species composition, the human audit counts, the split counts, the development race figures and the read-only error and label audit above (as reported by the owner and read-only analysis; sources named). Not established: the human plasma basis of the AZ file beyond the ChEMBL assay description; the assay binding basis of the OpenADMET data; whether 99.9 to 99.95 values are exact; any sealed-test performance. The weighted-C comparison is development-only, paired on the same held-out predictions, and selection-biased; the module's test outcome is not recorded here (the run reproduced the saved race predictions to 5.0e-9). The race numbers are development-only and selection-biased. The D061 calibration comparison is development-only, paired on the same held-out predictions and selection-biased; its effects are negligible and it does not remove the high-binding overprediction, which remains a documented limitation. The module tests were reported as passed by the owner (output not seen). The section 11 feasibility check is read-only and fitted nothing: the logD coverage and Open Babel figures are counts on development structures only; the logD data are unpinned (scratchpad, not durable); the pKa predictors were assessed from search results only and not installed or run; no statement is made about whether ionization or logD features would help. The section 12 work is development-only, fitted nothing and read no sealed file: the pinned cpLogD image runs offline and predicts all 1,288 development structures; against measured logD (800 matched) MAE is 0.796, and 95.5% of development structures are exact InChIKey matches to the published training file; its terms are not established, whether the model was trained on the published files is not verified, the published RMSEP is against calculated labels, the predictor is stereo-blind, and the archive hash value and SIF size were reported by the owner as checked but not supplied. No statement is made about whether predicted logD helps PPB prediction. The section 13 pKa check is feasibility only: the pinned pkasolver v0.3 package did not pass its regression gate either in the current environment (compatibility network, both declared variants) or on a native old stack (torch 1.12.1, PyG 2.0.1, x86_64 under Rosetta, RDKit 2025.9.3 differing from the project lock; pinned code unmodified; cause of the mismatch UNKNOWN); D062 replaces that gate with the Novartis test-set criterion, on which the full run passed (MAE 0.854 against the 1.0 limit); that validates the model's pKa regression given a known reaction centre and ChemAxon-derived pair, not the full pipeline, and the reason for the regression-anchor mismatch remains untested. Development coverage over the 1,288 structures was computed through the full pipeline (descriptive: 1,275 with sites, 13 no_site, no failures or timeouts; two no_site structures look like chemistry misses; the all-sites charge sum is not credible as a feature; no measured pKa exists to validate against), so coverage does not establish usability; the summed-charge feature is dropped (D063) and two candidates (lowest acidic pKa, highest basic pKa) were audited from saved outputs only, which do not preserve the protonated/deprotonated pair or the index frame; a pair-saving rerun reproduced the first run exactly and a rule-based site audit followed (coarse heuristic windows and groups, not measured pKa; plausibility only): about two thirds of selected acid sites are in groups not normally acidic in water and about 63 percent of selected base sites are supported (inference); the index frame is not guaranteed for 5 selected sites; no feature was tested, so no statement on usefulness, and nothing was fitted. Section 14 (D065): the comparison was run on development data only (75 members, paired, selection-biased, overlapping folds); the pre-fixed rule prefers C plus logD by a small margin; the control reproduced the race predictions to 5.0e-9; no sealed file was read; the gain may not carry to sealed structures (95.5 percent training-set overlap on development, sealed overlap unknown); the fu overprediction at high binding remains for both arms; pKa remains rejected in this form (D064). Section 16 (D066, 2026-12-14): unweighted arm C is frozen as the PPB head winner (`cyp/artifacts/d059_ppb/ppb_winners_v1.json`; hash in the supporting record; written by the assistant, loads through `ppb_run.load_winners`, assistant-checked; no run executed). Section 17 (2026-12-14): the single sealed-test scoring of the frozen winner was run once (326 sealed structures, 75 members, all passed the reference gate); it is a one-time unbiased estimate, not a tuning signal, and nothing was changed or rerun after it. Established there: test metrics, band-wise errors and the pool-overlap sensitivity. Not established: the human plasma basis of the sealed labels beyond section 2; the 99.9 and higher band (n=4) is descriptive only. Nothing is wired or merged; the documented high-binding fu overprediction carries forward uncorrected.

## 16. Freeze of unweighted arm C (D066, Approved and frozen, 2026-12-14)

Decision: D066 freezes unweighted arm C (LightGBM regression on the 600-dimension frozen updated-T121 embedding, embedding only, target log10 fu, 75-member ensemble mean) as the PPB regression head winner. Basis: the D059 race (arm C mean validation MAE 0.3947 on log10 fu; A 0.4241, D 0.4345, B 0.4773, train-mean baseline 0.5781; selection-biased) and the three later paired development comparisons (sections 9, 10, 14). Weighted C (D060) and single-linear-calibrated C (D061) failed the three-clause rule. C plus predicted cpLogD logD (D065) met the rule by a small margin on development data (mean paired overall MAE difference -0.0059, about 1.5 percent relative; 61 of 75 members better) and is not adopted, by explicit decision on grounds outside the three-clause rule: the small development-only gain; 95.5 percent training-set overlap of development structures with the cpLogD predictor, so the gain may not carry to sealed structures; the top band still overpredicted about 10-fold in fu; and the added runtime dependency on the cpLogD predictor plus a cpLogD run on the sealed structures before any sealed scoring. This is not a failed comparison. pKa stays rejected in this form (D064). Documented limitation carried forward, not corrected: predicted fu is typically about 3-fold too high at 99 to <99.9 percent bound and about 10-fold too high at >=99.9 percent bound in development.

Frozen artifact: `cyp/artifacts/d059_ppb/ppb_winners_v1.json` (hash in the supporting record), written by the assistant under D066; it loads through `ppb_run.load_winners` (assistant-checked); no run was executed. Scope: the winning arm and its parameters only. Not authorized: the single sealed-test scoring, any further PPB fitting, any change to the D059 rule package, the human PK lookup, exposure and GUI wiring, README changes, merge into main, TDI labels, changes to D052 to D065.

## 17. Single sealed-test scoring of frozen unweighted arm C (D066 winner, 2026-12-14)

Run: one execution of `ppb_run.py test` (explicit go; `--authorize-inference` and `--authorize-test-scoring`; CPU, one LightGBM and one torch thread), output `analysis/cyp_016_ppb_test_20261214`. Frozen winners file `cyp/artifacts/d059_ppb/ppb_winners_v1.json`; script identical to the race script; 75 members, every member passed the reference gate (tolerance 1e-5). Hashes in the supporting record. No change to the frozen winner or rules; no rerun.

Result (326 sealed structures, 75-member ensemble mean, log10 fu):

| Metric | Value |
|---|---|
| MAE | 0.3554 |
| RMSE | 0.4567 |
| R2 | 0.582 |
| Spearman | 0.779 |
| Bias | -0.047 |
| fu-scale MAE | 0.0793 |
| Median fold error | 1.90 |
| Geometric mean fold error | 2.27 |
| Max fold error | 20.4 |
| Dev-mean baseline MAE | 0.5869 (test MAE 39 percent lower) |

Sensitivity: excluding the 17 pool-overlap rows (n=309), MAE 0.3564 and Spearman 0.778. No ceiling rows in the test set (excluding them changes nothing). Member spread: member MAE mean 0.3724, SD 0.0077; member Spearman mean 0.749, SD 0.011.

By measured percent bound:

| Band | n | MAE log10 fu | Signed bias | Median fold error |
|---|---|---|---|---|
| <90 | 120 | 0.382 | -0.365 | 2.09 |
| 90 to <99 | 147 | 0.252 | -0.018 | 1.62 |
| 99 to <99.9 | 55 | 0.530 | +0.498 | 3.68 |
| >=99.9 | 4 | 0.933 | +0.933 | 6.70 |

The >=99.9 band has n=4 and is descriptive only. Comparison only: development member-mean MAE 0.3947 (selection-biased) against test ensemble MAE 0.3554; these differ in kind (ensemble of 75 against the mean of single members). The pattern of signed error by band reproduces in test (fu underpredicted at low binding, overpredicted at high binding), and the documented limitation carries forward uncorrected: about 3-fold fu overprediction at 99 to <99.9 percent bound and large overprediction at >=99.9 percent (only 4 test structures).

Not authorized by this scoring: any further PPB fitting or rerun, the human PK lookup, exposure and GUI wiring, README changes, merge into main, cpLogD on the sealed structures, TDI labels.

## 18. Stopping point

Session closed (2026-12-14). Final state: unweighted arm C is frozen (D066) and was scored once on the sealed test (section 17); the D065 variant (C plus predicted logD) is not adopted; pKa is rejected in this form (D064); the GUI is untouched and nothing is merged. Part 2 (the human PK lookup) is on hold by decision. Next steps, each needing its own explicit go: the human PK lookup; the exposure and GUI wiring. No further PPB fitting, run or Slurm submission is authorized. Earlier development steps are in sections 7 to 14.

Historical status lines in sections 11 to 14 (for example the ionization and logD line pending, the D065 comparison not yet run, no winner freeze, no sealed test) describe what was true at the time. They are resolved: the ionization and logD line proceeded as D065 (section 14), the pKa line was rejected under D064 (section 13), the winner was frozen under D066 (section 16) and the sealed scoring is complete (section 17).
