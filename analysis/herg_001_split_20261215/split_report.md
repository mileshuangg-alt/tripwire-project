# hERG split report (D068, Tripwire-hERG-001)

Training block: structures 12443, compounds 10305 (InChIKey connectivity), groups 5158; holdout 2061 compounds, development 8244.

- training rows: 12620; kept structures: 12443 (6552 positive)
  - duplicate_same_label_collapsed: 177 rows (91 positive)
- dev: 9914 labeled (5194 positive)
- holdout: 2529 labeled (1358 positive)
- development validation folds (25): n 1918 to 2044; positives 947 to 1155 (median 1040.0)

External test sets (sealed, not split):
- external_test_I: 43 structures (30 positive) from 44 rows; 6 share a connectivity block with the training block; 0 share a full InChIKey with it; 4 in the inhibition pool
- external_test_II: 41 structures (11 positive) from 41 rows; 2 share a connectivity block with the training block; 0 share a full InChIKey with it; 2 in the inhibition pool
- external_test_III: 740 structures (34 positive) from 740 rows; 0 share a connectivity block with the training block; 0 share a full InChIKey with it; 15 in the inhibition pool

Slices (report-only), development / holdout structures (positives):
- electrophysiology: development 1503 (921), holdout 418 (256)
- binding: development 1802 (1327), holdout 404 (298)
- both: development 68 (45), holdout 15 (6)
- unknown: development 6541 (2901), holdout 1692 (798)

Inhibition-pool overlap (compounds, by connectivity block): development 59, holdout 22.

No label-based stratification or balancing was used.
