# PXR-005 training-data report (D037)

- TRAIN file sha256 `fdc2252bb5763ab5742e78cb1ba692bebe131a972cf83aa1bd45e43d8c5bc223`; 4139 rows, 4139 kept.
- Excluded rows: 0 (none: every row has finite pEC50 and Emax and a parseable SMILES).
- Reported explicitly: `OADMET-0003727` present=True, kept=True, pEC50=2.54, Emax_log2FC=1.78. descriptor-ineligible in PXR-002 (excluded there); kept here (descriptor-free inputs, D020/D037).
- Selection stage: D014 train 2897 / validation 621; the consumed D014 holdout partition (621 rows) is not used for selection or evaluation.
- Final refit: 4139 labelled TRAIN rows (all, including the holdout partition and validation).
- Prediction only: 513 TEST_BLINDED structures; test labels read: False.

| target | mean | SD | min | max |
|---|---|---|---|---|
| pEC50 | 4.3211 | 1.1215 | 1.6100 | 7.5486 |
| Emax_log2FC | 2.6001 | 0.6387 | 1.5900 | 5.7400 |
