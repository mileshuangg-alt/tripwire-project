# P-gp substrate split report (D072, Tripwire-CYP-017)

Structures 1033, compounds 1028 (InChIKey connectivity), groups 669; holdout 206 compounds, development 822.

- deposited rows: 1115; ER check consistent: True
- cleaned structures before the purge: 1088 (703 substrates, 385 non-substrates); after the purge: 1033 (670 substrates, 363 non-substrates)
  - conflicting_label_same_inchikey: 2 rows (1 substrates)
  - duplicate_same_label_collapsed: 25 rows (16 substrates)
- reconciliation with expected counts: all match
- dev: 824 structures (543 substrates, 281 non-substrates)
- holdout: 209 structures (127 substrates, 82 non-substrates)

Purge before the split (connectivity blocks; protected, panel and reserved references):
- before 1088 rows (703 substrates, 385 non-substrates); union 55 unique blocks, 55 rows removed (33 substrates, 22 non-substrates); after 1033 rows (670 substrates, 363 non-substrates); blocks shared between sources counted once: 5
  - cyp_substrate_014.sealed [protected_sealed]: 2 blocks, 2 rows (1 substrates, 1 non-substrates)
  - pgp_inhibition_015_v1.sealed [protected_sealed]: 15 blocks, 15 rows (14 substrates, 1 non-substrates)
  - ppb_016.sealed [protected_sealed]: 4 blocks, 4 rows (2 substrates, 2 non-substrates)
  - herg_001_training_block.sealed [protected_sealed]: 27 blocks, 27 rows (12 substrates, 15 non-substrates)
  - cyp_tdi_test_challenge_structures [protected_sealed]: 0 blocks, 0 rows (0 substrates, 0 non-substrates)
  - pxr_test_blinded_structures [protected_sealed]: 0 blocks, 0 rows (0 substrates, 0 non-substrates)
  - pgp_reference_panel_36 [reference_panel]: 7 blocks, 7 rows (4 substrates, 3 non-substrates)
  - headline_candidate_positives [reserved_reference]: 5 blocks, 5 rows (4 substrates, 1 non-substrates)

- development folds (25): validation n 162 to 172; substrates 95 to 122; non-substrates 45 to 72; groups per fold 89 to 127

Overlap (connectivity blocks; report only):
- cyp_inhibition_train_pool [training_pool]: 9 new compounds (dev 9, holdout 0)
- cyp_tdi_train_release [training_pool]: 10 new compounds (dev 10, holdout 0)
- pxr_train [training_pool]: 7 new compounds (dev 6, holdout 1)
- pxr_counter_assay_train [training_pool]: 7 new compounds (dev 6, holdout 1)
- pxr_single_concentration_train [training_pool]: 17 new compounds (dev 16, holdout 1)
- pxr_htchem_libraries_train [training_pool]: 0 new compounds (dev 0, holdout 0)
- pxr_96_compound_train [training_pool]: 0 new compounds (dev 0, holdout 0)
- qhts_pretrain_v2 [training_pool]: 15 new compounds (dev 13, holdout 2)
- cyp_substrate_014.development [manifest_development]: 26 new compounds (dev 24, holdout 2)
- cyp_substrate_014.sealed [protected_sealed]: 0 new compounds (dev 0, holdout 0)
- pgp_inhibition_015_v1.development [manifest_development]: 32 new compounds (dev 27, holdout 5)
- pgp_inhibition_015_v1.sealed [protected_sealed]: 0 new compounds (dev 0, holdout 0)
- ppb_016.development [manifest_development]: 17 new compounds (dev 14, holdout 3)
- ppb_016.sealed [protected_sealed]: 0 new compounds (dev 0, holdout 0)
- herg_001_training_block.development [manifest_development]: 87 new compounds (dev 56, holdout 31)
- herg_001_training_block.sealed [protected_sealed]: 0 new compounds (dev 0, holdout 0)
- cyp_tdi_test_challenge_structures [protected_sealed]: 0 new compounds (dev 0, holdout 0)
- pxr_test_blinded_structures [protected_sealed]: 0 new compounds (dev 0, holdout 0)
- herg_external_external_test_I [other_test_structures]: 1 new compounds (dev 1, holdout 0)
- herg_external_external_test_I.map_inchikey_blocks [other_test_structures]: 1 new compounds (dev 1, holdout 0)
- herg_external_external_test_II [other_test_structures]: 0 new compounds (dev 0, holdout 0)
- herg_external_external_test_II.map_inchikey_blocks [other_test_structures]: 0 new compounds (dev 0, holdout 0)
- herg_external_external_test_III [other_test_structures]: 7 new compounds (dev 6, holdout 1)
- herg_external_external_test_III.map_inchikey_blocks [other_test_structures]: 7 new compounds (dev 6, holdout 1)
- pgp_reference_panel_36 [reference_panel]: 0 new compounds (dev 0, holdout 0)
- headline_candidate_positives [reserved_reference]: 0 new compounds (dev 0, holdout 0)

Remaining overlap with purged sources (must be zero): {'cyp_substrate_014.sealed': 0, 'pgp_inhibition_015_v1.sealed': 0, 'ppb_016.sealed': 0, 'herg_001_training_block.sealed': 0, 'cyp_tdi_test_challenge_structures': 0, 'pxr_test_blinded_structures': 0, 'pgp_reference_panel_36': 0, 'headline_candidate_positives': 0}.
Decision required for overlap: none.
Audit complete: False. Not checked: []. Proxy checks only: ['TDI test: zero overlap with cyp-challenge-TEST-BLINDED.csv is a proxy only. No recorded split provenance or structure-only manifest shows the TDI test is the same set as the 750 blinded challenge structures (equal row counts do not prove it); the sealed TDI file is not opened.']. Out of scope: ['ActFound ChEMBL32 pretraining corpus (out of scope by instruction; not pulled from CoreHPC)', 'PXR dose-response-curve parquet: the in-scope checkpoints (updated-T121 members) were trained on the CYP screening file (enzymes CYP1A2, CYP2C9, CYP2D6, CYP3A4 only) and curated CYP pIC50 labels; no recorded step trains them on PXR data, so the file is not audited']

No label-based stratification or balancing was used.
