# TDI head report (D038, Tripwire-CYP-013), 2026-12-10

A time-dependent-inhibition (TDI) head on the frozen updated-T121 encoders (150 members, trial 121), CYP arm only. The direct-inhibition output is untouched (encoder state hash `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, identical before and after every run). Labels are single 30-minute preincubation endpoints, paired compounds only. One-arm rows that default to TDI-negative are never labels and are excluded from all supervision and metrics.

## Final heads (frozen config `cyp/artifacts/d038_tdi/tdi_head_config_v3.json`, SHA-256 `0c78ac90e3e614cddfa8df8abbf942e8cbfd99ca497fca6960c4f834920b71b3`)

- CYP2D6: L2 logistic regression on frozen embeddings, l2 = 100, no class weights.
- CYP3A4: LightGBM on frozen embeddings (300 trees, learning rate 0.03, 15 leaves, depth 4, no early stopping), one frozen config, seeded by each member's training seed.
- Chosen on the development matrix only (head race, `analysis/cyp_013_tdi_race_20261210/`). The PXR purge applies to head training rows only; the pinned splits are unchanged.

## Split sizes, positives and dropped rows (training TDI file, 6,145 rows; 513 held-out PXR structures purged from training only)

| | CYP2D6 | CYP3A4 |
|---|---|---|
| Paired labels | 1,493 (324 positive) | 2,334 (764 positive) |
| PXR purge, training only (exact SMILES; InChIKey added 0) | 0 | 512 (156 positive) |
| Remaining after purge | 1,493 (324 positive) | 1,822 (608 positive) |
| Pinned folds (50): training after purge | 1,123 to 1,157 (236 to 253 positive) | 1,400 to 1,444 (458 to 485 positive) |
| Pinned folds (50): validation | 112 to 146 (18 to 35 positive) | 171 to 220 (50 to 82 positive) |
| Paired labels in no pinned fold (never used) | 224 | 349 |
| Dropped: no label | 4,648 | 2,561 |
| Dropped: one arm, direct pIC50 missing | 4 | 1,249 |
| Dropped: one arm, TDI pIC50 missing | 0 | 1 |

All dropped rows have zero labelled positives; none is a label.

Released test file (750 rows), scored once: CYP2D6 741 paired (44 positive), dropped 7 (one arm, TDI pIC50 missing) and 2 (no label); CYP3A4 747 paired (232 positive), dropped 1 (one arm, TDI pIC50 missing) and 2 (one arm, direct pIC50 missing). Dropped test rows have no positives.

## Development matrix (150 members; selection-biased)

Mean validation AUPRC (SD) / AUROC, best of the race candidates per isoform, after a best-of-six l2 choice earlier:

| | AUPRC | AUROC | Validation prevalence |
|---|---|---|---|
| CYP2D6 | 0.342 (0.066) | 0.631 | 0.213 |
| CYP3A4 | 0.582 (0.062) | 0.752 | 0.328 |

Race candidates (mean AUPRC, CYP2D6 / CYP3A4): incumbent logistic l2 = 100 0.342 / 0.561; balanced logistic 0.341 / 0.560; LightGBM on embeddings 0.339 / 0.582; LightGBM on ECFP4 0.314 / 0.490. For CYP2D6 the first three are within 0.003 of each other.

## Released test file, scored once (ensemble mean probability over 150 members; the unbiased figures)

| | n | Positives | Prevalence | AUPRC | AUROC | Member mean AUPRC (SD) | Member mean AUROC (SD) |
|---|---|---|---|---|---|---|---|
| CYP3A4 | 747 | 232 | 0.311 | 0.667 | 0.831 | 0.635 (0.020) | 0.810 (0.012) |
| CYP2D6 | 741 | 44 | 0.059 | 0.086 | 0.569 | 0.087 (0.014) | 0.566 (0.023) |

- **CYP3A4:** test AUPRC is 2.1 times prevalence and at least as high as the development figure at a similar prevalence.
- **CYP2D6:** ensemble AUPRC is 1.4 times prevalence and AUROC is near 0.57, close to chance. The test file has only 44 positives and the positive rate moves from 21.7% in training to 5.9% in test, so these numbers are noisy and descriptive. No claim of 2D6 skill is supported.

## Notes

- Test labels were kept sealed (D039); the test file was never loaded by any fit, tune or race run, and was scored once.
- The scoring summary's `members_not_converged: 150` for CYP3A4 is a reporting artifact: LightGBM heads carry no convergence flag, and the summary counts a missing flag as not converged. All CYP2D6 logistic heads converged.
- Sources: `analysis/cyp_013_tdi_prep_20261210/` (counts), `analysis/cyp_013_tdi_race_20261210/` (race), `analysis/cyp_013_tdi_test_20261210/tdi_fit_manifest.json` (SHA-256 `959ffbc380c96921fe06188b214ccf383f1cd1287ea588990f130b5b75de5a3a`) and `tdi_member_metrics.csv` (`e7282dd60529e3e648f8af6d33220b2e805d0e6097815c69ce2cfdee3238d4f2`).
