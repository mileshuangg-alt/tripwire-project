# Tripwire-CYP-015 Session Log

**Date:** 2026-12-11 (opened)  
**Branch:** tripwire-extension (exploratory branch; nothing goes to main; no merge into main before Stanford finishes grading)  
**Archive:** none.  
**Supporting record:** `notes/Tripwire_CYP_015_supporting.md`.  
**Status:** Open. The plan is approved and recorded as D056 (Approved, 2026-12-11). The data pull is complete and pinned (section 4). The structure-only cross-check is complete (section 5). Code, config and tests are written and the tests pass (section 6; uncommitted). The split run is complete (section 7). One-member local timing is complete and fits the reference wall time (section 8). The 75-member development race is complete; by the pre-set rule the winner is arm C (LightGBM on embeddings), and the fine-tune trigger did not fire (section 9). The threshold is computed under the D056 section 6 rule and recorded as a dated note in D056 (detail in section 10 below). The frozen winners config is written and its read-back is complete with no deviation (section 11). A user-requested reference-panel cross-check is complete: structure overlap was read and a label-free scoring input written (section 12), and the 19 surviving panel drugs were scored with the frozen winner at the frozen threshold (section 13; 12 of 12 labeled inhibitors flagged, 3 of 7 labeled clean drugs also flagged). The threshold stays frozen regardless of the panel. The dated D056 note for the panel read is written. D057 (Approved, 2026-12-11; section 14) is recorded: a development-side substrate-negative supplement with a re-run of the race, threshold and winner, to be completed before the sealed test scoring and the flag line. Stage 1 of D057 (build, race, threshold, freeze) is complete and the v2 winners config is frozen (section 15); its read-back is complete. Stage 2 of D057 is complete and reported (section 16): the sealed test was scored once at the frozen v2 threshold, and the panel was re-read at v2 (16 scored, 10 flagged). After the reports were read, the P-gp addition was reverted to v1 as the shipping model (section 17; v2 does not ship). The sealed partition was scored a second and final time with the v1 winner at 0.4013 (precision 0.8333, recall 0.920, AUPRC 0.9570, AUROC 0.9458; section 17). The flag line is written (9 of 15 saved panel drugs flagged; section 17) and the dated D056 note covering the arc is written. The D056 and restored-pin read-back is pending, then commit and close. No Slurm submission is authorized.

## 1. Purpose and starting state

Work: add a P-glycoprotein (P-gp) inhibition head, perpetrator side only, to the model. At opening the highest decision is D055 and the highest prior session log is `notes/Tripwire_CYP_014.md`. The TDI test labels remain sealed (D039); only the TDI training file's structures are relevant to the cross-check below.

## 2. Scope (Addition 2; governed by D056, Approved)

The scope is fixed by D056, which carries the full text; the summary below is for orientation only. Refinements at approval: the fine-tune trigger is the frozen-encoder arms A, C and D losing to the ECFP4 baseline B on development; the threshold rule is the lowest score threshold with pooled development precision at least 0.85 (stop and escalate if recall is below 0.20); the flag line uses conditional wording ("Possibly raises ... if it is a P-gp substrate") as the one D051 exception.

- Data: TDC Pgp_Broccatelli (1,212 compounds, binary P-gp inhibition), pinned and hashed, and cross-checked structure-wise against the existing training files (potency, TDI training, PXR, the four substrate sources) and the 15-drug panel.
- Split, mirroring D055: 20 percent scaffold-grouped sealed test holdout, fold support check, 5 x 5 grouped development matrix x 3 seeds.
- Four-arm race: logistic regression with class weights on updated-T121 embeddings; LightGBM on embeddings; LightGBM on ECFP4 (radius 2, 2048 bits); Chemprop head on the frozen encoder. AUPRC is primary, with prevalence reported beside it; ties go to the simpler model.
- Winners config frozen with the arm-to-model mapping inside, hashed, bookkeeper read-back, then exactly one sealed test scoring; local timing before any production run.
- Encoder frozen. A fine-tune branch would open only if the frozen head loses to the ECFP4 baseline on development.
- A precision-favoring threshold chosen on development only.
- One new mechanism line, "P-glycoprotein inhibition", in the frozen flag template.
- Out of scope: BCRP; any change to the gut term or declared-concentration conventions; victim-side P-gp substrate labels (deferred and named as such); any merge into main before Stanford finishes grading.

## 3. Repo findings at opening (2026-12-11, read-only)

No files other than the notes were opened for editing.
- D055 is the highest decision. The CYP-014 pipeline (`cyp/scripts/sub_data.py`, `cyp/scripts/sub_head.py`, `cyp/scripts/sub_run.py`; frozen config `cyp/artifacts/d055_substrate/substrate_config_v1.json`) is the precedent.
- The GUI flag sentence is built in `gui_backend/verdict.py`. D051 lists changing any flag sentence structure as not authorized, so the flag change needs its own decision.

## 4. Data pull: TDC Pgp_Broccatelli (completed under D056, 2026-12-11)

Location: `cyp/data/tdc_pgp_broccatelli_2026-12-11/` (`pgp_broccatelli.tab`, `.headers`, `.dv_file.json`, `PROVENANCE.txt`, `SHA256SUMS`; hashes in the supporting record).

- Source: Harvard Dataverse, file id 4259597, dataset doi:10.7910/DVN/21LKWG, dataset version id 501722 (the same dataset version as the CYP-014 substrate pull), file version 1, Last-Modified 2026-02-15T20:09:12Z. PyTDC is not installed in the project environment, so the file id was located with a read-only Dataverse search API metadata query.
- Integrity: the served-file md5 (`6915ccf0...`) equals the server ETag. The md5 recorded in `dv_file.json` (`7aa092ee...`) is that of the original CSV, not of the served tab file.
- Composition: 1,219 rows (651 label 1, 568 label 0); 1,212 unique canonical SMILES and 1,212 unique full InChIKeys; 1,197 unique names. All SMILES parse in RDKit. There are 0 label conflicts among identical full InChIKeys, so the 7 surplus rows are same-label duplicates to be collapsed. The 1,212 compounds stated in D056 is the unique-structure count; the file has 1,219 rows.

## 5. Structure-only cross-check (completed under D056, 2026-12-11)

Method: the 1,219 raw P-gp rows (the 7 same-label duplicates not yet collapsed) were matched against each reference file at four levels: exact SMILES string, canonical SMILES, full InChIKey, and connectivity block (first 14 InChIKey characters). Only SMILES columns were read. No TDI test label file was opened (D039); the TDI file used is the TDI training file. The script (`scratchpad/pgp_xcheck.py`, run with the project .venv and RDKit) is not in the repository; its hash, the summary file and the full per-reference table are in the supporting record. Counts below are connectivity-block matches, with positive P-gp rows in parentheses.

- Zero overlap at every level: the 750 blinded challenge structures, the 513 PXR TEST_BLINDED structures, PXR htchem (456) and PXR 96 semi-pure (96).
- Substantial overlap with the inhibition pool (82; 36 positive), TDI training (91; 37), PXR TRAIN (54; 25), PXR counter-assay (44; 23) and PXR single-concentration (200; 50).
- Largest overlap with the substrate sources: CYP2C9 185 (70), CYP2D6 182 (67), CYP3A4 185 (70), CYP1A2 Ni train 164 (56), CYP1A2 Ni test 21 (8).
- 15-drug panel: 6 connectivity-block matches (3 at canonical SMILES and full InChIKey, 0 exact). With the P-gp label: fluvoxamine 0, fluoxetine 1, verapamil 1, fluconazole 0, carbamazepine 0, phenytoin 0. Not found: paroxetine, mirabegron, clarithromycin, itraconazole, erythromycin, rifampin, ritonavir, levetiracetam, pregabalin. Per D056 these are training overlap, not validation.

Observations (not decisions): the overlap with the inhibition pool, TDI training, PXR training and the substrate sets is tens to roughly 200 compounds by connectivity block, so the with/without-overlap diagnostic of D055 should be carried over with the pool reference. Whether other reference sets are also flagged for that diagnostic is not decided.

## 6. Code, config and tests (written under D056, 2026-12-11; uncommitted)

New files: `cyp/scripts/pgp_data.py`, `cyp/scripts/pgp_head.py`, `cyp/scripts/pgp_run.py`, `cyp/tests/test_pgp_pipeline.py`, and the config `cyp/artifacts/d056_pgp/pgp_config_v1.json`. The D055 files `sub_data.py`, `sub_head.py` and `sub_run.py` are reused unchanged (`sub_run.py` has the hash recorded as the script hash in the CYP-014 winners file). Hashes are in the supporting record.

Design as written:
- `pgp_run.py` has modes split, race, threshold and test. Encoder build, reference gate, embedding and member selection are `sub_run.py`'s, unchanged.
- Challenger arm D is the D055 head with one live output and three permanently masked outputs, so `sub_head.py` stays unchanged. Arm A uses balanced class weights.
- Threshold mode uses, for the winning arm, the mean over the 15 members that held each development structure out, and takes the lowest observed threshold with pooled precision at least 0.85, with recall reported. It escalates without a threshold if recall is below 0.20 or the target is unreachable.
- The race also reports, without acting on it, the fine-tune trigger (arms A, C and D all below arm B).
- The winners config must carry the winner label, an arm-to-model mapping for arms A to D, a frozen threshold with status ok, and the race block.
- Seeds are the D055 dates: test 20261211; folds 20261212 plus the repetition index.

Result: the user ran `sh scripts/run_tests.sh cyp/tests/test_pgp_pipeline.py` and all tests passed. Not covered by the tests: encoder load, embedding and the reference gate, which the one-member timing run is to cover. At the time of writing the timing and race had not been run (the split is section 7, the timing section 8, the race section 9).

Observation (not a decision): the threshold comes from 15-member out-of-fold means while the test uses a 75-member mean, so test precision and recall at the threshold are measured, not assumed.

## 7. Split run (2026-12-11)

Run: `pgp_run.py split` with `cyp/artifacts/d056_pgp/pgp_config_v1.json` (config SHA-256 `62f9b049...6e10e1`), run by the user. Output: `analysis/cyp_015_pgp_split_20261211/` (untracked). The printed summary was pasted in chat; no log file was kept. The output files were re-hashed on disk and `shasum -c SHA256SUMS` reports OK for all four listed files. Hashes are in the supporting record.

- Collapse: 1,219 source rows; 7 same-label duplicates collapsed (4 positive); no label conflicts; 1,212 structures kept (647 positive; prevalence 0.534). The 1,212 structures fall in 1,173 compounds (connectivity block) and 700 scaffold groups.
- Sealed test: 235 compounds / 244 structures (125 positive; prevalence 0.512).
- Development: 938 compounds / 968 structures (522 positive; prevalence 0.539).
- Development validation folds (25): n 181 to 233; positives 58 to 140 (median 105). The fold-support stop condition did not fire; every fold carries both classes.
- Inhibition-pool overlap by connectivity block: 67 development compounds and 12 test compounds. Feeds the with/without-overlap diagnostic.
- The sealed test table was written by the split and has not been read by any model step.

## 8. One-member local timing (2026-12-11)

Run: `pgp_run.py race --timing-only-cell 0`, run by the user on CPU, interactive, local; no Slurm. Settings: batch size 256, reference tolerance 1e-5, one LightGBM thread, one torch thread, LightGBM 4.7.0. Requested wall time for comparison: 7,200 s, the CYP-014/D038 reference value. Output was pasted in chat; evidence file `analysis/cyp_015_pgp_race_timing_20261211/pgp_timing_cell_000.json` (untracked; hash in the supporting record).

| Step (cell 0, one member) | Seconds |
|---|---|
| Build | 1.43 |
| Reference gate | 0.39 |
| Embed (968 development structures, 600 dims) | 0.90 |
| Heads (all four arms) | 4.62 |
| Member total | 7.38 |

- Extrapolation to 75 members (a straight multiple, not a guarantee): 553.1 s (9.2 min), 7.7 percent of the 7,200 s reference. It fits.
- Reference gate: 560 comparisons, maximum absolute difference 9.19e-07, within the 1e-5 tolerance. This covers the encoder load, embedding and reference gate that the tests did not cover (section 6).
- The encoder state hash (`912a7085...0c30`) equals that of the CYP-014 timing run for the same cell. The input hashes recorded in the file equal the logged values (config, development structures, fold assignments, dataset, original split). `test_file_loaded` is false.
- The full race is reported in section 9.

## 9. 75-member development race (2026-12-11)

Run: `pgp_run.py race`, run by the user on CPU, local, one LightGBM thread, one torch thread, LightGBM 4.7.0; no Slurm. The printed selection was pasted in chat. Evidence on disk: `analysis/cyp_015_pgp_race_20261211/` (untracked), read and hashed from disk; hashes in the supporting record.

- Members: 75 (5 x 5 grouped development matrix x 3 seeds). Member time total 610.1 s, against 553.1 s extrapolated from the one-member timing (section 8); well inside the 7,200 s reference.
- `test_file_loaded` false. Reference gate within 1e-5 for all 75 members (maximum absolute difference 1.20e-06).
- Input and script hashes in the summary equal the logged values (config, development structures, fold assignments, dataset, original split, `pgp_run.py`, `pgp_data.py`, `pgp_head.py`, `sub_head.py`, `sub_run.py`, `tdi_arms`).
- Metrics file: 675 data rows (75 members x 9 arm labels). Validation predictions file: 130,680 rows (968 structures x 15 holdouts x 9 labels).

Results. Mean per-member validation AUPRC (selection-biased; development mean prevalence 0.540 for every arm), SD across members, mean AUROC, AUPRC minus prevalence, and AUPRC excluding inhibition-pool-overlap compounds (diagnostic only):

| Arm | Model | Mean AUPRC (SD) | AUROC | AUPRC minus prevalence | AUPRC excl. pool overlap |
|---|---|---|---|---|---|
| A | Logistic, balanced weights, selected l2 100 | 0.9130 (0.045) | 0.911 | +0.373 | 0.920 |
| B | LightGBM on ECFP4 | 0.9136 (0.046) | 0.897 | +0.374 | 0.922 |
| C | LightGBM on embedding | 0.9357 (0.035) | 0.922 | +0.396 | 0.942 |
| D | Single-output head | 0.9023 (0.047) | 0.892 | +0.362 | 0.910 |

- Arm A l2 selection: 100 is not at the grid edge. Mean AUPRC by l2: 0.1 0.880, 1 0.894, 10 0.9129, 100 0.9130, 1000 0.897, 10000 0.872.
- Winner by the pre-set rule: arm C (highest mean; no tie).
- Paired AUPRC difference versus arm A, mean (members better of 75): B +0.0006 (40), C +0.0227 (66), D -0.0107 (21).
- Fine-tune trigger (D056 section 4): not triggered. Arm C is above arm B; arms A and D are below B, but the trigger needs all of A, C and D below B.

Observations (not decisions): arms A and B differ by 0.0006, and challenger D is below arm A. Hypothesis, not tested: the very high AUPRC (about 0.94 at prevalence 0.54) may reflect congeneric analog series that scaffold grouping does not fully separate; the sealed test score is the unbiased figure. This entry makes no new decision; the race and its winner follow the pre-set rule under D056.

## 10. Threshold step (2026-12-11)

The D056 section 6 rule was applied unchanged to the development out-of-fold scores of the winner, arm C (LightGBM on the 600-dimensional embedding): score is the mean over the 15 members that held a structure out; 968 development structures (522 positive; prevalence 0.539); target precision 0.85; recall floor 0.20. Evidence: `analysis/cyp_015_pgp_threshold_20261211/pgp_threshold_report.json` (untracked; hashes in the supporting record). `test_file_loaded` is false.

- Result: status ok, no escalation. Threshold 0.4012973786666666 (flag an inhibitor at or above it). Pooled development precision 0.8501, recall 0.8582, 527 structures flagged, 448 true positives.
- The threshold is recorded as a dated note at the end of D056 in `notes/Decisions.md`, as section 6 requires before the sealed test. It is carried into the winners config in section 11.

Observation (not a decision): the rule returns the lowest qualifying threshold, so the result sits at the boundary of the target. On the same development scores, higher thresholds trade recall for precision:

| Threshold | Precision | Recall | Flagged |
|---|---|---|---|
| 0.4013 (rule) | 0.8501 | 0.8582 | 527 |
| 0.5 | 0.881 | 0.807 | 478 |
| 0.6 | 0.918 | 0.772 | 439 |
| 0.7 | 0.950 | 0.728 | 400 |
| 0.8 | 0.966 | 0.661 | 357 |

No change to the target has been made; any change would need an explicit decision. The earlier observation (section 6) still applies: test precision and recall at the threshold come from a 75-member mean and are measured, not assumed.

## 11. Frozen winners config and read-back (2026-12-11)

File: `cyp/artifacts/d056_pgp/pgp_winners_v1.json`, SHA-256 `5e5dabad...aa78` (as supplied; the bookkeeper cannot hash, so the hash is recorded as supplied and not re-computed). The file was written 2026-12-11 by the assistant after the user's reference to it. Its own status line states that it authorizes no run and no test scoring. The sealed test has not been scored.

Read-back (D056 section 5), file read from disk and compared with the supplied facts. Result: no deviation.
- Winner C. The arm-to-model mapping is A logistic regression (L2, balanced class weights, selected l2 100) on the 600-dimensional frozen updated-T121 embedding; B LightGBM on ECFP4, radius 2, 2048 bits; C LightGBM on the 600-dimensional frozen embedding (TDI arm 2 parameters, 300 trees); D single-output head (one live output, three masked) on the frozen embedding. The file also carries the LightGBM parameters for arm C.
- Threshold 0.4012973786666666, status ok, target precision 0.85, recall floor 0.2, development precision 0.8500948766603416 (0.8501), recall 0.8582375478927203 (0.8582), 527 flagged (448 true positives of 968 structures, 522 positive); report path `analysis/cyp_015_pgp_threshold_20261211/pgp_threshold_report.json`, SHA-256 `7bd05ec8...febdf`.
- Race block: directory `analysis/cyp_015_pgp_race_20261211`; summary SHA-256 `9a7ddb2f...a7a`, validation predictions `431d5dd5...100c1`, member metrics `7030af02...28172`, config `62f9b049...6e10e1`, `pgp_run.py` `894459f5...a0a2`; 75 members; mean AUPRC A 0.9130, B 0.9136, C 0.9357, D 0.9023 (selection-biased); fine-tune trigger false. The file states the test partition was never loaded.

Full hashes are in the supporting record.

## 12. P-gp reference-panel cross-check (2026-12-11; user-requested validation read; preparation)

Panel: user file `~/Downloads/pgp_reference_panel.csv` (SHA-256 `7847a5be...8b6`; 36 drugs, 20 labeled inhibitors and 16 labeled clean; the contents are the user's data). Method: RDKit InChIKey connectivity block (first 14 characters, stereo-insensitive) matched against `analysis/cyp_015_pgp_split_20261211/compounds.csv`, whose compound_id is the connectivity block and which has no label column, so only structure identity was read. The script is a scratchpad file outside the repository. All 36 SMILES parse.

- Overlap with the Pgp_Broccatelli compounds: 17 of 36.
- Inhibitors overlapping (8): verapamil, ketoconazole, quinidine, amiodarone, carvedilol, propafenone (development partition); diltiazem, saquinavir (sealed test partition).
- Clean drugs overlapping (9): loperamide, midazolam, atenolol, furosemide, caffeine, acetaminophen, warfarin, pravastatin (development); fexofenadine (sealed test partition).
- Overlaps are removed from the validation read, not from the training file. Of the three contested rows, ritonavir survives; carvedilol (development) and diltiazem (sealed test) overlap and are out.
- Surviving rows (19). Inhibitors (12): ritonavir, cyclosporine, itraconazole, lapatinib, dronedarone, ranolazine, clarithromycin, erythromycin, cobicistat, lopinavir, rolapitant, tucatinib. Clean (7): digoxin, dabigatran etexilate, edoxaban, metformin, losartan, ibuprofen, cimetidine.
- Label-free scoring input (columns name, smiles; 19 rows): `analysis/cyp_015_pgp_panel_input_20261211/panel_scored_rows.csv`, SHA-256 `8ff51438...048c`.
- New uncommitted files: `cyp/scripts/pgp_panel.py` and `cyp/tests/test_pgp_panel.py`. `pgp_run.py` is byte-identical to the race version. The `test_pgp_panel.py` tests passed before the panel scoring.

Observation (not a decision): the surviving panel is small (12 inhibitors, 7 clean); the clean set contains three P-gp substrates (digoxin, dabigatran etexilate, edoxaban) and no lipophilic non-inhibitor of similar size; the surviving inhibitors are mostly large peptidomimetics, macrolides and kinase inhibitors. This is a weak face-validity read. The panel read is outside the D056 sealed-test sequence; a dated D056 note for it is pending an explicit go and is not written.

## 13. Reference-panel face-validity read: scoring (2026-12-11)

Run: `pgp_panel.py`, run by the user on CPU with one LightGBM thread and one torch thread; the printed summary was pasted in chat (19 scored, 15 flagged, threshold 0.4012973786666666, winner C). The outputs in `analysis/cyp_015_pgp_panel_20261211/` (untracked) were read and hashed from disk. The scoring input has only name and smiles; panel labels were joined afterwards from the user's panel file. Hashes are in the supporting record.

- Members 75; `test_file_loaded` false; `labels_read` false. Reference gate within 1e-5 for all 75 members (maximum absolute difference 1.20e-06). Input hashes equal the logged values (config, winners config, structures_dev, fold assignments, dataset, original split, panel input). `pgp_run.py` unchanged.
- Scores are the 75-member ensemble mean of arm C (member SD in brackets); flag is a score at or above the frozen threshold 0.4013.

| Panel label | Drug | Score (SD) | Flag |
|---|---|---|---|
| Inhibitor | lapatinib | 0.957 (0.026) | yes |
| Inhibitor | dronedarone | 0.956 (0.021) | yes |
| Inhibitor | itraconazole | 0.943 (0.029) | yes |
| Inhibitor | lopinavir | 0.926 (0.040) | yes |
| Inhibitor | ritonavir (contested row) | 0.922 (0.039) | yes |
| Inhibitor | cobicistat | 0.902 (0.050) | yes |
| Inhibitor | rolapitant | 0.808 (0.110) | yes |
| Inhibitor | cyclosporine | 0.707 (0.111) | yes |
| Inhibitor | tucatinib | 0.682 (0.192) | yes |
| Inhibitor | clarithromycin | 0.600 (0.126) | yes |
| Inhibitor | ranolazine | 0.586 (0.204) | yes |
| Inhibitor | erythromycin | 0.506 (0.136) | yes |
| Clean | dabigatran etexilate | 0.916 (0.057) | yes (fires) |
| Clean | losartan | 0.897 (0.065) | yes (fires) |
| Clean | digoxin | 0.554 (0.126) | yes (fires) |
| Clean | edoxaban | 0.399 (0.151) | no (0.0021 below threshold) |
| Clean | cimetidine | 0.087 (0.050) | no |
| Clean | ibuprofen | 0.017 (0.008) | no |
| Clean | metformin | 0.011 (0.003) | no |

- Inhibitors: 12 of 12 flagged, no misses. Clean: 3 of 7 fire, 4 of 7 pass. Overall 15 of 19 flagged; precision on the surviving panel 12/15 = 0.80.
- The clean fires include three drugs the panel lists as P-gp substrates or non-inhibitors: digoxin and dabigatran etexilate (substrates) and losartan (P-gp-clean). Carvedilol and diltiazem were removed for overlap with the P-gp data (section 12) and were not scored.

Observations (not decisions): all large lipophilic drugs score high, including the clean substrates, so the model may be partly tracking size and lipophilicity (hypothesis, untested). The four passes are the smallest or most polar clean drugs plus edoxaban. Member SDs are large for erythromycin, ranolazine, tucatinib, digoxin and edoxaban, so their flags are less stable. The panel is small (12 and 7) and weak as face validity. This entry makes no decision: the threshold stays frozen at 0.4012973786666666 regardless of the panel result, and the panel read is outside the D056 sealed-test sequence. The dated D056 note for it is written (2026-12-11).

## 14. D057 substrate-negative supplement (2026-12-11; Approved)

Motivation ("substrate blur"): the v1 winner flags P-gp substrates the panel lists as clean (section 13), and its score tracks lipophilicity (Spearman 0.89 with Crippen logP on the 19 scored drugs; descriptive, untested). D057 (Approved, 2026-12-11) adds a user-supplied list of 38 explicit substrate negatives to the development side only, then re-runs the race, threshold and winner, with the 10-step sequence and gates stated there. It must exist before any training and is now recorded. The decision text is in `notes/Decisions.md`; this section holds the dry-run evidence only.

Dry-run cross-check (read-only classification by the assistant, 2026-12-11; the build has not run). Supplement file `~/Downloads/pgp_substrate_negatives.csv` (SHA-256 in the supporting record), matched by InChIKey connectivity block to the pinned P-gp compounds:

- 38 supplement drugs: 32 added; 3 already negative in the development data (etoposide, domperidone, prazosin); 2 in the sealed holdout and excluded without a label read (fexofenadine, talinolol); 1 label conflict (loperamide, labeled an inhibitor in the P-gp data); 0 scaffold-group exclusions.
- Added (32): digoxin, dabigatran etexilate, edoxaban, apixaban, rivaroxaban, betrixaban, aliskiren, colchicine, celiprolol, topotecan, paclitaxel, docetaxel, ondansetron, sitagliptin, saxagliptin, linagliptin, maraviroc, dolutegravir, naloxegol, naldemedine, ezetimibe, sirolimus, everolimus, sofosbuvir, tenofovir disoproxil fumarate, tenofovir alafenamide, adefovir dipivoxil, oseltamivir, ubrogepant, rimegepant, atogepant, niraparib.
- Development set would go from 968 structures (522 positive; prevalence 0.539) to 1,000 (522 positive; prevalence 0.522).
- Observation (not a decision): colchicine and prazosin, named in the plan as panel drugs, are not in the 36-drug reference panel. Fexofenadine and loperamide were already out of the panel read as overlaps with the P-gp data, so the supplement drugs that were also among the 19 scored panel survivors are digoxin, dabigatran etexilate and edoxaban.

Caveat (observation): v2 development numbers and the new threshold are not comparable to v1 (lower prevalence; negatives chosen after the panel read). Only the sealed test score is unbiased. Whether the blur closes is judged on the remaining panel clean drugs (about four: losartan, ibuprofen, metformin, cimetidine), a weak test.

## 15. D057 stage 1: v2 build, race, threshold and freeze (2026-12-11)

Run: assistant-run on CPU, one LightGBM thread, one torch thread, no Slurm; log `analysis/cyp_015_pgp_v2_stage1.log`. New uncommitted files: `cyp/scripts/pgp_supp.py` (modes build, freeze, panel-input), `cyp/tests/test_pgp_supp.py` (6 tests, passed), `cyp/scripts/pgp_v2_stage1.sh` and `cyp/scripts/pgp_v2_stage2.sh`. `pgp_run.py` and `pgp_panel.py` are unchanged; the config is unchanged. Hashes are in the supporting record.

Build (`analysis/cyp_015_pgp_v2_split_20261211/`). Supplement classification is by InChIKey connectivity block; a label is read only for development matches, and sealed-holdout matches are excluded without a label read. Result equals the dry run (section 14): 38 supplement drugs; 32 added; 3 already negative in development (etoposide, domperidone, prazosin); 2 in the sealed holdout (fexofenadine, talinolol); 1 label conflict (loperamide, labeled an inhibitor in the P-gp data); 0 scaffold-group exclusions. Development 968 to 1,000 structures; 522 positives; prevalence 0.522. Fold support: validation n 188 to 235, positives 58 to 140; no class missing. The sealed holdout `structures_test.csv` is a byte-identical copy (hash equal to v1). Provenance (original pin hashes, supplement file hash, P-gp source hash) is inside `supplement_report.json`.

Race (`analysis/cyp_015_pgp_v2_race_20261211/`): 75 members, unchanged config, no new timing run (the v1 one-member timing, 7.38 s per member and 553 s extrapolated, was reused; actual member time total 521.6 s against the 7,200 s reference). `test_file_loaded` false; reference gate within 1e-5 for all 75 members (maximum absolute difference 1.20e-06). Mean per-member validation AUPRC (selection-biased), prevalence 0.5224:

| Arm | v2 mean AUPRC | v1 mean AUPRC (different development data; not comparable) |
|---|---|---|
| A | 0.8854 | 0.9130 |
| B | 0.9091 | 0.9136 |
| C | 0.9251 | 0.9357 |
| D | 0.8894 | 0.9023 |

Winner by the pre-set rule: arm C. Fine-tune trigger not triggered (arm B 0.9091 against encoder arms 0.8854, 0.9251, 0.8894; arm C is above B). Arm A selected l2 is 10 (v1: 100).

Threshold (`analysis/cyp_015_pgp_v2_threshold_20261211/pgp_threshold_report.json`), arm C, status ok: threshold 0.44998781933333326; pooled development precision 0.8511; recall 0.8103; 497 flagged of 1,000; 423 true positives; 522 positives. Recall is far above the 0.20 floor. v1 was 0.4013 / 0.8501 / 0.8582 / 527 flagged (different data).

Freeze: `cyp/artifacts/d056_pgp/pgp_winners_v2.json`, written by `pgp_supp.py freeze`; it authorizes no run and no test scoring. The v1 files are unchanged. Read-back against D057 steps 3 to 6 and against `pgp_winners_v1.json`: the file carries winner C, the arm-to-model mapping, the LightGBM parameters (identical to v1), the threshold block, the race block and the provenance hashes. Differences from v1: added `decision` D057, `development_data` (directory and four SHA-256), `supplement` (file hash, report path and hash) and `race.freeze_script_sha256`; keys are sorted alphabetically rather than in v1 insertion order; arm A text and `arm_a_l2_selected_not_a_winner` read 10; status text names the supplement. No deviation from D057 found.

The read-back was complete before stage 2 ran (section 16).

## 16. D057 stage 2: sealed test scoring and panel re-read at v2 (2026-12-11)

Run: assistant-run on CPU, one LightGBM thread, one torch thread, no Slurm; log `analysis/cyp_015_pgp_v2_stage2.log`, exit 0. The winners v2 file (SHA-256 `6a8bee4c...69ad`) was read back and found unchanged on disk before the run. The panel tests (4) passed. Hashes are in the supporting record.

Sealed test (`analysis/cyp_015_pgp_v2_test_20261211/`). Scored once by the 75-member arm C ensemble at the frozen v2 threshold 0.44998781933333326; no second scoring. 244 structures, 125 positives, prevalence 0.5123.

| Measure | All test structures (n 244) | Excluding 12 pool-overlap structures (n 232, 121 positive) |
|---|---|---|
| Flagged / true positives | 128 / 112 | 124 / 108 |
| Precision at threshold | 0.875 | 0.8710 |
| Recall at threshold | 0.896 | 0.8926 |
| AUPRC | 0.9545 | 0.9543 |
| AUROC | 0.9437 | 0.9417 |

Member mean AUPRC 0.9470 (SD 0.0050), member mean AUROC 0.9362. For comparison, development out-of-fold precision and recall at this threshold were 0.8511 and 0.8103 (15-member means); the test figure is the unbiased one.

Panel re-read at v2 (`analysis/cyp_015_pgp_v2_panel_20261211/`; input `analysis/cyp_015_pgp_v2_panel_input_20261211.csv`, made by `pgp_supp.py panel-input` from the 19-row v1 panel input). Removed because they entered the supplement: digoxin, dabigatran etexilate, edoxaban. Of the drugs named in the plan, fexofenadine and loperamide were already out of the panel read as overlaps with the P-gp data (section 12), and colchicine and prazosin are not in the 36-drug panel. 16 scored, 10 flagged at 0.4500. Counts below were recounted from `pgp_panel_scores.csv` on disk: 9 of 12 inhibitors flagged (3 missed) plus 1 of 4 clean drugs flagged gives 10 flagged; precision on the re-read panel 9/10 = 0.90. Score is the 75-member ensemble mean of arm C; the v1 score (section 13) is shown for comparison.

| Panel label | Drug | v2 score (member SD) | v2 flag | v1 score |
|---|---|---|---|---|
| Inhibitor | lapatinib | 0.952 (0.031) | yes | 0.957 |
| Inhibitor | dronedarone | 0.924 (0.046) | yes | 0.956 |
| Inhibitor | itraconazole | 0.882 (0.066) | yes | 0.943 |
| Inhibitor | cobicistat | 0.769 (0.084) | yes | 0.902 |
| Inhibitor | lopinavir | 0.758 (0.106) | yes | 0.926 |
| Inhibitor | ritonavir (contested row) | 0.753 (0.088) | yes | 0.922 |
| Inhibitor | rolapitant | 0.703 (0.150) | yes | 0.808 |
| Inhibitor | tucatinib | 0.573 (0.198) | yes | 0.682 |
| Inhibitor | ranolazine | 0.562 (0.207) | yes | 0.586 |
| Inhibitor | cyclosporine | 0.376 (0.143) | no | 0.707 |
| Inhibitor | clarithromycin | 0.347 (0.122) | no | 0.600 |
| Inhibitor | erythromycin | 0.287 (0.106) | no | 0.506 |
| Clean | losartan | 0.839 (0.094) | yes (fires) | 0.897 |
| Clean | cimetidine | 0.071 (0.041) | no | 0.087 |
| Clean | ibuprofen | 0.023 (0.011) | no | 0.017 |
| Clean | metformin | 0.012 (0.004) | no | 0.011 |

Member SDs are large for cyclosporine, tucatinib, ranolazine, clarithromycin and losartan.

Observations (not decisions): the v1 clean fires digoxin, dabigatran etexilate and edoxaban were removed from the read, not re-scored, so whether they now pass is not measured here. The one remaining clean fire is losartan, still above the threshold (0.839). Three inhibitors that v1 flagged (cyclosporine, clarithromycin, erythromycin) now sit below the threshold; the supplement includes large macrocyclic and substrate drugs (for example sirolimus, everolimus, paclitaxel, docetaxel) as negatives and the threshold rose from 0.4013 to 0.4500. That explanation of the change is an untested hypothesis. The panel is small and a weak read. No claim is recorded here on whether the substrate blur closed; that is for reading the reports and the D056 note, and nothing is decided.

## 17. Decision: revert to v1 and score the sealed partition a second time (2026-12-11; decision recorded before the second scoring)

Decision (made 2026-12-11, after the section 16 reports were read and before any second sealed scoring): the P-gp addition reverts to v1. The shipping model is v1, `cyp/artifacts/d056_pgp/pgp_winners_v1.json` (SHA-256 `5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78`), arm C at the frozen threshold 0.4012973786666666. v2 (the D057 supplement; `pgp_winners_v2.json`, `6a8bee4c...69ad`) does not ship. The v1 files are unchanged, so nothing is reconstructed. The development data pin reverts to the original Broccatelli pin (`cyp/data/tdc_pgp_broccatelli_2026-12-11`, source SHA-256 `4fddc785a4f7109a92c60781fad9070a3917309cac5a78ac8e37bba17c54c9c0`; v1 split `analysis/cyp_015_pgp_split_20261211`). The supplement and all v2 outputs stay in the repository as artifacts, out of the training path, and are not deleted.

Reason: the choice of v1 rests on panel evidence, not on sealed-test numbers. The v2 panel re-read (section 16) showed the supplement failed on its own terms: losartan still fires (0.839; v1 0.897), and three inhibitors that v1 flags (cyclosporine, clarithromycin, erythromycin) fell below the v2 threshold (0.376, 0.347 and 0.287 against 0.4500). The substrate blur found in the v1 panel read (digoxin, dabigatran etexilate and losartan flagged; section 13) is kept as a documented caveat. The macrolide and cyclosporine blind spot is closed by the revert. The substrate-as-perpetrator edge is the accepted residual.

Second sealed scoring (run once; result below). The sealed test partition (`structures_test.csv`, SHA-256 `76e00acc46b3302db632cf5a18bcd6a48a0951f97440bf92741d3b6e1f5d5c2b`; the same bytes in the v1 and v2 split directories) was scored once already, with the v2 winner at 0.4500 (section 16; `analysis/cyp_015_pgp_v2_test_20261211`: precision 0.875, recall 0.896, AUPRC 0.9545, AUROC 0.9437). It was scored exactly once more, with the v1 winner at 0.4013, as the shipping read. This is a second look at the sealed partition, authorized by the user. The v2 sealed numbers were seen before it. The v1 choice was made before the v1 sealed numbers were seen and is not changed by them. Both sealed scorings are now complete; there is no third scoring.

Run: assistant-run on CPU, one LightGBM thread, one torch thread, no Slurm; script `cyp/scripts/pgp_v1_sealed.sh` (hash in the supporting record), log `analysis/cyp_015_pgp_v1_sealed.log`, exit 0. Inputs: `pgp_winners_v1.json` (`5e5dabad...aa78`), frozen threshold 0.4012973786666666, v1 split directory, `structures_test.csv` (`76e00acc...2b`). Output: `analysis/cyp_015_pgp_v1_test_20261211/` (hashes in the supporting record). 244 structures, 125 positives, prevalence 0.5123.

| Measure | v1 at 0.4013, all (n 244) | v1, excluding 12 pool-overlap structures (n 232, 121 positive) | v2 at 0.4500, all (comparison only; section 16) |
|---|---|---|---|
| Flagged / true positives | 138 / 115 | 132 / 111 | 128 / 112 |
| Precision at threshold | 0.8333 | 0.8409 | 0.875 |
| Recall at threshold | 0.920 | 0.9174 | 0.896 |
| AUPRC | 0.9570 | 0.9572 | 0.9545 |
| AUROC | 0.9458 | 0.9442 | 0.9437 |

Member mean AUPRC 0.9490 (SD 0.0047), member mean AUROC 0.9379 (SD 0.0049).

Observation (not a decision): test precision 0.833 is below the 0.85 development target (development 0.8501 on 15-member out-of-fold means; the 75-member test mean was already noted as measured, not assumed), and recall 0.920 is above development 0.858. The shipping choice is not changed by these numbers.

Restored v1 pin, verified on disk by the assistant (`shasum -c`): `cyp/data/tdc_pgp_broccatelli_2026-12-11` (all four files OK against `SHA256SUMS`; tab `4fddc785...`); `analysis/cyp_015_pgp_split_20261211` (`structures_dev`, `structures_test`, `dev_fold_assignments`, `compounds` all OK); `pgp_winners_v1.json` `5e5dabad...` and `pgp_config_v1.json` `62f9b049...` unchanged. `git status` shows these as uncommitted-new and never modified after creation.

Supplement filed as an artifact only, out of the training path: `cyp/data/pgp_substrate_negatives_supplement_2026-12-11/` (`pgp_substrate_negatives.csv`, an unmodified copy; `PROVENANCE.txt`; `SHA256SUMS`; hashes in the supporting record). The v2 outputs and `pgp_winners_v2.json` stay as superseded artifacts.

Flag line (written, 2026-12-11). Code: `gui_backend/panel_pgp.py`, `config.PANEL_PGP`, the P-gp line in `verdict.py`, `server.py` wiring, `gui/index.html` rendering, `cyp/scripts/pgp_panel_gui.py`, `cyp/scripts/pgp_gui_panel_run.sh`, tests in `gui_backend/tests/test_verdict.py`. The line is built from the v1 model with the approved wording, a fixed qualifier, no exposure multiple, outside the direction logic and composite verdict, with the timing sentence of the CYP inhibition flags. The GUI shows it in the flag, and the GUI meta carries a limitation sentence about substrates. Saved panel scores (`analysis/gui_panel_pgp_20261211/panel_pgp.csv`, 15 drugs; itraconazole is the equal-weight mean of its four cis isomers): 9 of 15 flagged at 0.4013 (verapamil 0.881, itraconazole 0.940, ritonavir 0.912, rifampin 0.837, paroxetine 0.765, mirabegron 0.761, fluoxetine 0.735, clarithromycin 0.557, erythromycin 0.465); not flagged: fluvoxamine 0.132, fluconazole 0.099, carbamazepine 0.067, phenytoin 0.041, levetiracetam 0.038, pregabalin 0.015. Caveat: panel drugs with a structure match in the Broccatelli training data are scored in-sample (fluoxetine and verapamil matched in the earlier six-drug cross-check; the other panel drugs were not cross-checked); rifampin is flagged, consistent with the substrate blur. Tests: the new GUI P-gp tests and the P-gp pipeline, panel and supplement tests passed; the full run was 929 passed with one collection error in the tracked, unmodified `cyp/tests/test_t121_training_weights.py` (source `cyp002_model.py` unchanged), pre-existing and unrelated. Hashes are in the supporting record.

Dated D056 note written in `notes/Decisions.md` (directly after D056's existing dated notes, before D057), covering the arc. Still pending: read-back of D056 and the restored v1 pin, then commit and close.

Not authorized by this decision: any change to the v1 threshold or winners file, any further sealed scoring beyond the one stated, deletion of the supplement or v2 outputs, any Slurm submission.

## 18. Claim boundary

Established: the approved plan (D056), the repo findings above, the pinned data file and its composition, the structure-only cross-check results (the script is outside the repository and its output summary is in the scratchpad), that the new pipeline's tests passed, the split outputs, the one-member timing and reference gate result, the 75-member development race results (development validation only, selection-biased), the development threshold, the frozen winners config and its clean read-back (the config authorizes no run and no test scoring), the panel structure-overlap read (structure identity only), and the panel scores (19 surviving drugs; a small, weak face-validity read, not validation; not a basis for changing the threshold). The panel tests passed. The v2 development build, race, threshold and winners freeze (section 15) are development-side only and selection-biased; v2 numbers are not comparable to v1. The sealed test was scored exactly once at the frozen v2 threshold (section 16), so a test-set result for the P-gp head now exists: precision 0.875, recall 0.896, AUPRC 0.9545 (prevalence 0.5123). The v2 panel re-read is a small, weak face-validity read (16 drugs, 4 clean), not validation, and is not a basis for changing the threshold. The shipping model is v1 (section 17). Its sealed test result, from a second and final scoring of the sealed partition: precision 0.8333 (below the 0.85 development target), recall 0.920, AUPRC 0.9570, AUROC 0.9458 (prevalence 0.5123). The v2 sealed numbers describe a model that does not ship and are comparison only. The flag line is written (section 17); its saved panel scores are a small read, partly in-sample, and not validation.

## 19. Stopping point

The decision to ship v1 is recorded and both sealed scorings are complete (section 17). The flag line is written and the dated D056 note is written. Next, in order: the read-back of D056 and the restored v1 pin (pending), then commit and close. The v1 and v2 frozen files stand unchanged. No Slurm submission is authorized.
