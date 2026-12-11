# PXR-005 training report (D037)

PXR induction arm: one model predicting pEC50 (EC50 derived as 10^(9 − pEC50) nM) and Emax (log2FC vs baseline) per structure. Source run: CoreHPC job 3562168 (COMPLETED, exit 0, 13 min 56 s), staged package v2, copied to `pxr/artifacts/pxr005_run_20261210/` and re-verified against its SHA256SUMS.

## What was trained on

- **Data:** OpenADMET PXR release TRAIN, `pxr-challenge_TRAIN.csv` (sha256 `fdc2252b…bc43d8c5bc223`), 4,139 molecules; targets `pEC50` and `Emax_estimate (log2FC vs. baseline)`.
- **Excluded rows: none.** All 4,139 have finite pEC50 and Emax and a parseable SMILES. `OADMET-0003727` (excluded in PXR-002 for descriptor ineligibility) is kept: pEC50 2.54, Emax 1.78. The "4,138" figure is TRAIN minus that molecule.
- **Selection stage:** D014 train 2,897 / validation 621 (frozen split, sha256 `c6028f1b…ece46`). The 621-molecule consumed D014 holdout partition was not used for selection or evaluation.
- **Final models:** three seeds (20261210-12) refit on all 4,139 rows for 21 epochs (rounded median of best epoch + 1 over the select runs: best epochs 2, 20, 58 zero-based). They have no held-out score.
- **Model:** released CheMeleon encoder (sha256 `c376624d…c183651`), fully fine-tuned, fresh two-head FFN (pEC50, Emax); PXR-004 direct-arm settings (batch 64, LR 1e-4 → 1e-3 → 1e-4, patience 20, 100-epoch schedule). Selection metric: mean over heads of validation MAE ÷ training SD.
- **Never used:** the 513 TEST_BLINDED labels, and the unblinded label folder (the code refuses that path).
- **CYP overlap (measured):** 1,370 unique structures shared with the direct CYP train table (`cyp/data/cyp-challenge-TRAIN_inhibition.csv`); no action taken.

## Validation-stage performance (621 D014 validation molecules; descriptive, the only internal estimate)

| Head | Seed MAE range | Seed-mean ensemble MAE / RMSE / Spearman | Training-mean floor MAE |
|---|---|---|---|
| pEC50 | 0.5245–0.5339 | 0.5173 / 0.7153 / 0.7422 | 0.9218 |
| Emax (log2FC) | 0.4239–0.4351 | 0.4220 / 0.5663 / 0.4898 | 0.5246 |

pEC50 is learned well (ensemble MAE 44% below the floor). Emax is much weaker (20% below the floor, Spearman about 0.49). No threshold or statistical test applies.

## Predictions

`predictions_test513.csv` (sha256 `76612f4f58ff1f149e569addf863967d8fbb5112ae06c583a306950c1d3e831e`): 513 rows in TEST_BLINDED order, mean of the three final models; columns pEC50, EC50 (nM), Emax, and the across-model SD of each head. Ranges: pEC50 2.81–6.40 (mean 5.12), Emax 1.80–3.93 (mean 2.51); mean across-model SD 0.085 (pEC50) and 0.067 (Emax). Not scored: scoring against the firewalled labels needs a separate decision.

## Limits and open observations

- The best epoch varies widely across seeds (2 to 58), so the validation curve is flat or noisy; the refit length of 21 is the rule's output, not a tuned value. Not investigated.
- Validation numbers come from models trained on 2,897 molecules; the refit models saw 1,242 more and are unscored.
- Train and predict ran in one job (before the phase split of D037 Amendment 3, which applies to future runs only).
