# P-gp substrate split report (D072, Tripwire-CYP-017)

Structures 1088, compounds 1083 (InChIKey connectivity), groups 712; holdout 217 compounds, development 866.

- deposited rows: 1115; ER check consistent: True
- kept structures: 1088 (703 substrates, 385 non-substrates)
  - conflicting_label_same_inchikey: 2 rows (1 substrates)
  - duplicate_same_label_collapsed: 25 rows (16 substrates)
- reconciliation with expected counts: all match
- dev: 870 structures (579 substrates, 291 non-substrates)
- holdout: 218 structures (124 substrates, 94 non-substrates)
- development folds (25): validation n 169 to 184; substrates 100 to 134; non-substrates 39 to 73; groups per fold 95 to 128

Overlap (connectivity blocks; report only):
- cyp_inhibition_train_pool [training_pool]: 11 new compounds (dev 9, holdout 2)
- cyp_tdi_train_release [training_pool]: 12 new compounds (dev 10, holdout 2)
- cyp_substrate_014.development [manifest_development]: 36 new compounds (dev 29, holdout 7)
- cyp_substrate_014.sealed [protected_sealed]: 2 new compounds (dev 1, holdout 1)
- pgp_inhibition_015_v1.development [manifest_development]: 37 new compounds (dev 28, holdout 9)
- pgp_inhibition_015_v1.sealed [protected_sealed]: 15 new compounds (dev 13, holdout 2)
- ppb_016.development [manifest_development]: 23 new compounds (dev 17, holdout 6)
- ppb_016.sealed [protected_sealed]: 4 new compounds (dev 3, holdout 1)
- herg_001_training_block.development [manifest_development]: 93 new compounds (dev 72, holdout 21)
- herg_001_training_block.sealed [protected_sealed]: 27 new compounds (dev 22, holdout 5)
- pgp_reference_panel_36 [reference_panel]: 7 new compounds (dev 6, holdout 1)

Decision required for overlap: {'cyp_substrate_014.sealed': 2, 'pgp_inhibition_015_v1.sealed': 15, 'ppb_016.sealed': 4, 'herg_001_training_block.sealed': 27, 'pgp_reference_panel_36': 7}.

No label-based stratification or balancing was used.
