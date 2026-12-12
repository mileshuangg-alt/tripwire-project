# CYP substrate split report (D055, Tripwire-CYP-014)

Union: 2753 structures, 2521 compounds (InChIKey connectivity), 1622 groups; test 506 compounds, development 2015.

## CYP1A2
- source rows: 2341; kept structures: 2264 (534 positive)
  - conflicting_label_same_inchikey: 2 rows (1 positive)
  - duplicate_same_label_collapsed: 14 rows (11 positive)
  - unparseable_smiles: 61 rows (0 positive)
- dev: 1807 labeled (460 positive)
- test: 457 labeled (74 positive)
- development validation folds (25): n 332 to 445; positives 65 to 141 (median 88.0)

## CYP2C9
- source rows: 669; kept structures: 666 (141 positive)
  - duplicate_same_label_collapsed: 3 rows (0 positive)
- dev: 535 labeled (115 positive)
- test: 131 labeled (26 positive)
- development validation folds (25): n 85 to 145; positives 15 to 31 (median 23.0)

## CYP2D6
- source rows: 667; kept structures: 663 (190 positive)
  - conflicting_label_same_inchikey: 2 rows (1 positive)
  - duplicate_same_label_collapsed: 2 rows (0 positive)
- dev: 530 labeled (154 positive)
- test: 133 labeled (36 positive)
- development validation folds (25): n 85 to 144; positives 17 to 48 (median 31.0)

## CYP3A4
- source rows: 670; kept structures: 667 (354 positive)
  - duplicate_same_label_collapsed: 3 rows (1 positive)
- dev: 534 labeled (277 positive)
- test: 133 labeled (77 positive)
- development validation folds (25): n 85 to 142; positives 36 to 76 (median 54.0)

Inhibition-pool overlap (compounds, by connectivity block): development 149, test 26.

No label-based stratification or balancing was used.
