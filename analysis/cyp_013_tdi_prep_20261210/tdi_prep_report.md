# TDI head preparation report (D038, Tripwire-CYP-013)

Train TDI file rows: 6145. Held-out PXR structures: 513 (full-InChIKey failures: 0).

Labels are single 30-minute preincubation endpoints, paired compounds only.

## CYP2D6

- paired labels: 1493 (324 positive)
- PXR purge (training only): exact SMILES 0 (0 positive); additional by InChIKey 0 (0 positive); remaining 1493 (324 positive)
- rows dropped (never labels):
  - no_label: 4648 rows (0 labelled positive)
  - one_arm_missing_direct_pic50: 4 rows (0 labelled positive)
- pinned folds (50): training after purge 1123 to 1157 (positives 236 to 253); validation 112 to 146 (positives 18 to 35)
- paired labels in no pinned fold (never used): 224

## CYP3A4

- paired labels: 2334 (764 positive)
- PXR purge (training only): exact SMILES 512 (156 positive); additional by InChIKey 0 (0 positive); remaining 1822 (608 positive)
- rows dropped (never labels):
  - no_label: 2561 rows (0 labelled positive)
  - one_arm_missing_direct_pic50: 1249 rows (0 labelled positive)
  - one_arm_missing_tdi_pic50: 1 rows (0 labelled positive)
- pinned folds (50): training after purge 1400 to 1444 (positives 458 to 485); validation 171 to 220 (positives 50 to 82)
- paired labels in no pinned fold (never used): 349

The PXR purge was applied to TDI head training rows only. Validation and test rows are not purged; each validation prediction row carries a purged flag so metrics can be recomputed without PXR-matched compounds.

The released CYP2D6 TDI test file has only 44 positive compounds, so CYP2D6 test metrics are noisy. CYP2D6 positive prevalence differs between train (21.7%) and test (5.9%).
