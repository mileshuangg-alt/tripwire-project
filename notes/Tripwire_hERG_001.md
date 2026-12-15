# Tripwire-hERG-001 Session Log

**Date:** 2026-12-15 (opened; planning and source review)  
**Branch:** tripwire-extension (exploratory branch; nothing goes to main; no merge into main before Stanford finishes grading)  
**Archive:** none.  
**Supporting record:** `notes/Tripwire_hERG_001_supporting.md` (file hashes, partition recovery, overlap tables).  
**Status:** Closed on declaration, 2026-12-16 (chat not archived). Done: release, ChEMBL and BindingDB pulls pinned; D068 race and split; D069 challenger study; D070 floor, count and cutoff; frozen rung 3 head config; single sealed scoring run once; D071 ships the rung 3 head as the hERG head for v1. Pending, each needing an explicit decision entry: flag wording and limitation line (deferred until the backend is wired to the front end; the wording must account for the prevalence dependence of precision, section 8), flag integration (follows that wiring), and the README rationale. All work in this session is uncommitted; nothing was committed. Historical status at earlier points follows. Planning and audit stage. Release chosen and pinned in the repository (uncommitted; D067 dated notes, 2026-12-15). Assay-type lookups against ChEMBL and BindingDB done and pinned (section 5); overlap with the 36-drug P-gp reference panel done (section 4). D068 code, config and tests written 2026-12-15 (uncommitted); tests passed, slice table built and development split run (section 8). D069 challenger code and config written, one-member timing done and the full 75-member challenger run completed 2026-12-16 and summarized the same day (section 8; development-only result: the challenger meets the D069 win rule on development; no adoption, freeze, cutoff or flag change). A read-only rung 3 development threshold check followed on 2026-12-16 (section 8; proposals at floors 0.80, 0.85, 0.90 shown for review). D070 (2026-12-16) then set floor 0.85, minimum flagged count 500 and development cutoff 0.616494325213164 for the rung 3 head and chose it as the head for the sealed scoring; nothing is frozen by D070 itself. Code for the rung 3 test path and a frozen-head config file were then written under the D070 stage plan (2026-12-16, uncommitted; section 8); the dev-only timing rehearsal of the `test` mode was run later on 2026-12-16 (section 8), and the single sealed scoring of the rung 3 head was then run once on 2026-12-16 (section 8: holdout and external sets I, II, III scored separately at the frozen cutoff; the dev operating point carried over on the holdout; the precision floor does not transfer to the low-prevalence external test III). D071 (2026-12-16) then decided that the rung 3 head ships as the hERG head for v1; the flag wording, flag integration and README rationale remain pending. No PK lookup, GUI edit or README edit has occurred. D067 (planning scope and audit-stage data steps) and D068 (race contract, approved for writing code, config, tests and split artifacts only) govern.

## 1. Purpose and starting state

Work: a hERG liability annotation on the existing exposure-shift flag, as a new thread outside the CYP inhibition and PXR induction threads. At opening the highest decision is D066 and the latest CYP session log is `notes/Tripwire_CYP_016.md`. The TDI test labels remain sealed (D039).

## 2. Proposal under review

When the report flags a possible exposure shift and the affected molecule (the victim) has predicted hERG liability, the same flag is annotated. Binary assay label: IC50 below 10 uM is a blocker. Outputs: a continuous blocker score from the head and a yes/no flag at a cutoff fixed on development data. The exposure estimate, verdict and composite line are unchanged; absence of the annotation does not mean safe.

Percent hERG block stays out of v1. Rationale for a later README: the 15-drug demo has frozen baseline unbound Cmax estimates, not verified unbound peaks under the interactions; some pairs have total Cmax data that might support a pair-specific estimate if the regimen matches and fraction unbound is assumed unchanged; an AUC-only change cannot stand in for a Cmax change; IC50 alone does not give percent block; the annotation is kept separate from the flag. No PK work has started.

## 3. Source review (2026-12-15; web reads, no files downloaded)

Karim et al., J Cheminform 13:60 (2021), PMC8365955:
- IC50 below 10 uM is a blocker, 10 uM or above a non-blocker.
- Training set 12,620 (6,643 blockers, 5,977 non-blockers) after removal of inconsistently labelled compounds.
- Three external test sets, Table 1 sizes 44 (30 blockers/14), 41 (11/30) and 740 (30/710).
- Unresolved discrepancies in the paper: the text gives test III as 53/786, and test I Tanimoto mean as 0.126 against 0.136 in Table 1.
- Duplicate removal across sets and across assay types is not stated. No 40 uM mention.
- Data statement points to GitHub Abdulk084/CardioTox (training archive and three external-test CSVs); no dataset DOI or licence is stated there.

Candidate releases:
- Harvard Dataverse doi:10.7910/DVN/VPZUHM, version 2.0, published 2022-11-24, CC0 1.0. One file, `herg_karim_drugid.tab`, file ID 6749376, MD5 `9331d149a4a62ed0f7e799ba0218f38f`; original upload `herg_karim_drugid.csv`, 858,182 bytes. The metadata gives no row count, columns or partition labels.
- TDC hERG_Karim: Dataverse file ID 6822246 (a different object, saved as `herg_karim.tab`); 13,445 molecules per a third-party PyTDC mirror page that states CC BY 4.0; no hashes available; no recommended split; the official TDC licence statement was not seen.
- Inference, not source-stated: 12,620 + 44 + 41 + 740 = 13,445, so both files are probably the training set plus the three external sets merged, with partition membership undocumented. The two releases are not assumed to match.

The release was chosen conditionally (see section 4) and is resolved: Dataverse VPZUHM. The statements above about the TDC licence, hashes and the merged-file inference are superseded by the audit in section 4.

## 4. Data audit and release choice (2026-12-15)

Decision: the release was decided conditionally; if provenance is the only differentiator between the Dataverse deposit and TDC hERG_Karim, the Dataverse release is used. The audit found provenance and hosting to be the only differentiator. Pinned release: Harvard Dataverse doi:10.7910/DVN/VPZUHM, version 2.0, file herg_karim_drugid (file ID 6749376). Recorded as a dated note in D067; scope remains planning and audit stage.

Evidence location: the audit ran on files downloaded locally on 2026-12-15 into transient scratchpad directories, with scratchpad scripts outside the repository run with the repo .venv (RDKit 2026.03.6, pandas 3.0.6). The release is now pinned in the repository (see Durable pin below). Hashes and tables are in the supporting record.

Durable pin (written 2026-12-15, uncommitted): `cyp/data/herg_karim_dataverse_vpzuhm_2026-12-15/` holds the raw tab and csv, the HTTP headers and Dataverse metadata, `partition_assignment.csv` (Drug_ID, partition, inchikey; training 12,620; external test I 44; II 41; III 740), its build script, `PROVENANCE.txt` and `SHA256SUMS` (all nine listed files verified). The build asserted InChIKey-set equality and label agreement for each external block before writing. The three GitHub CardioTox CSVs (no licence stated) were used for membership mapping only and are not stored; their hashes are in `PROVENANCE.txt`. Loader path: read the raw file in order, take partitions from `partition_assignment.csv`, never use TDC get_split.

Findings:
- The TDC hERG_Karim file (file ID 6822246, dataset DVN/21LKWG version 105, CC0 1.0 per Dataverse) is byte-identical to the VPZUHM ingested tab (885,072 bytes, SHA-256 `b47cbff0d65bbb5c6ade5ecd4c5bab20158c6cbf631a68f355efbe7e5fafc099`). The original VPZUHM csv (858,182 bytes, MD5 `9331d149...` matching the deposit metadata) has identical content. The earlier CC BY 4.0 statement came from a third-party PyTDC mirror; both Dataverse records state CC0 1.0.
- Content: 13,445 rows (Drug_ID, Drug, Y), no nulls, all SMILES parse and unique; 6,718 blockers, 6,727 non-blockers (prevalence 0.4997); no partition column. 13,267 unique full InChIKeys, 176 keys repeated (177 duplicate rows, all in the training block), 0 label conflicts on full InChIKey; 11,120 connectivity blocks, 83 with conflicting labels (stereoisomer or form variants, to be reported per the D055 hygiene rule at the data-pin step).
- Partitions are encoded by row order (verified against the GitHub CardioTox external files, used for membership mapping only): training rows 0 to 12,619 (6,643/5,977, matching the paper); test I 44 (30/14); test II 41 (11/30); test III 740 (34/706). InChIKey sets and labels match the GitHub files exactly. Test III is 34/706, which differs from the paper's Table 1 (30/710) and text (53/786); recorded, not resolved. Any use must read the raw file in order; TDC get_split does not preserve the partitions.
- Cross-partition overlap: no full InChIKey is shared between training and any external set or among external sets. Connectivity-block overlap: training with test I 6, test II 2, test III 0; none among external sets.
- Overlap with Tripwire tables (connectivity block only; no label columns read; no sealed or TDI label files opened): substrate union 288 of 2,521 blocks (70 of 506 substrate holdout blocks); P-gp 125 of 1,173 (27 of 235 holdout); PPB 376 of 1,578 (83 of 318 holdout); CYP inhibition training 102 of 4,901.
- Demo panel: 9 of 15 drugs share a connectivity block with the hERG file (fluvoxamine in test I; fluoxetine, paroxetine, itraconazole, verapamil, fluconazole, carbamazepine, phenytoin and ritonavir in the training block). Panel drugs in the training block are not independent of a hERG head for face-validity reads.
- Observation, not a finding: the dataset labels paroxetine and itraconazole 0, at odds with literature potency, consistent with label noise from merged sources; not investigated.

36-drug P-gp reference panel (user file, SHA-256 `7847a5be...`, matching the hash recorded in `notes/Tripwire_CYP_015.md`; only the drug_name and smiles columns read; all 36 parse; 36 unique connectivity blocks): 21 of 36 panel drugs have their connectivity block in the pinned hERG file (training block 19; external test I 1, carvedilol; external test III 1, dabigatran etexilate). Stereo-exact (full InChIKey) matches: 13 (verapamil, itraconazole, ketoconazole, diltiazem, dronedarone, ranolazine, propafenone, lopinavir, dabigatran etexilate, midazolam, losartan, acetaminophen, cimetidine). Block-only matches: 8 (ritonavir, quinidine, amiodarone, carvedilol, saquinavir, fexofenadine, atenolol, ibuprofen). Fifteen panel drugs are absent. Reads of a hERG head against this panel are therefore not independent for 21 drugs. Nothing was scored.

Not done: overlap with the TDI training file and the unblinded OpenADMET files (deliberately not opened). The assay-type audit is reported in section 5; the data audit is not closed.

## 5. Assay-type audit: ChEMBL and BindingDB lookups (2026-12-15)

Method: public read-only APIs queried by target; no Tripwire or user data sent. Pulls were downloaded 2026-12-15 and are now pinned in the repository (uncommitted): `cyp/data/chembl37_herg_chembl240_ic50_2026-12-15/` (36 MB; 20 page files, 19,130 IC50 activities, ChEMBL_37 released 2026-05-01, the pull script, the derived clean csv, PROVENANCE.txt, SHA256SUMS; all listed files verified) and `cyp/data/bindingdb_herg_q12809_2026-12-15/` (5.7 MB; `q12809_cutoff1e8.json` 18,767 affinities, response headers, PROVENANCE.txt, SHA256SUMS verified; live query with no release identifier). The derived csv was built by a scratchpad script that is not stored in the pin. Scripts are otherwise outside the repository (hashes in the supporting record). Caveat: ChEMBL is release 37 (2026-05-01), far newer than the data the dataset's authors used, and BindingDB was queried live, so overlap and agreement are indicative, not a reconstruction of the authors' inputs. Assay classes come from a heuristic keyword classification of assay descriptions; ChEMBL's own assay_type field (B 16,198, T 2,649, F 237, A 46 of 19,130) labels most electrophysiology as B or T and does not separate assay methods.

ChEMBL (CHEMBL240, KCNH2 human, IC50): 19,130 activities; heuristic classes electrophysiology 8,555, binding 5,660, other/unspecified 4,037, flux/fluorescence 878. 378 carry a data-validity comment (not excluded in this pass). Cleaned to nM, non-duplicate rows.

| Measure | Result |
|---|---|
| Pinned-file compounds with at least one ChEMBL hERG IC50 (full InChIKey) | 8,011 of 13,445 (59.6 percent): training 7,981 of 12,620; test I 13 of 44; II 1 of 41; III 16 of 740 |
| Same, connectivity block | 9,526 (70.9 percent) |
| Label agreement, "=" medians vs 10 uM (5,793 compounds) | agrees 5,780; disagrees 13 (train 5, test III 5, test I 2, test II 1) |
| Compounds straddling 10 uM across measurements | 23 by full InChIKey; 146 by connectivity block |

The external test sets mostly come from outside ChEMBL.

Blocker fraction by assay class (compounds whose "=" values come from one class only; descriptive, not adjusted for chemical series):

| Class | Compounds | Blocker fraction |
|---|---|---|
| Binding | 2,285 | 0.741 |
| Electrophysiology | 1,938 | 0.611 |
| Flux/fluorescence | 144 | 0.569 |
| Other/unspecified | 1,257 | 0.598 |
| Mixed | 169 | 0.645 |

Median log10 IC50 (nM): 3.54 binding, 3.79 electrophysiology. The file pools binding and functional IC50 values under one 10 uM threshold, and the blocker fraction differs by assay class.

15-drug panel against ChEMBL "=" IC50 medians: fluvoxamine 3,100 nM (label 1); fluoxetine 1,514 nM (1); paroxetine 7,915 nM from 2 values (file label 0, disagreeing under the 10 uM rule; one of the 13); verapamil 419 nM (1); carbamazepine 104,713 nM (0); phenytoin 170,000 nM (0); itraconazole, fluconazole and ritonavir have no "=" ChEMBL hERG IC50 in the pull (labels 0, 0, 1).

BindingDB (getLigandsByUniprots, Q12809, cutoff 1e8): 18,767 affinities, IC50 15,761 (all with a DOI, 12,514 with a PMID); no assay description, so no assay-type information. 7,116 file compounds match on full InChIKey; "=" medians agree with the file label for 5,275 and disagree for 11 (train 6, test III 3, test I 1, test II 1).

Meaning: the file's labels are consistent with current public records for matchable compounds; assay-type mix is the main open limitation; the external sets are mostly not traceable to ChEMBL. The assay-type audit is partial: the file has no assay columns, BindingDB gives none, and ChEMBL gives descriptions for about 60 percent of compounds. Not done: any model work.

## 6. Verification of existing assets (2026-12-15; read-only, code and config text only; CoreHPC cell manifests not checked)

- `cyp/artifacts/d056_pgp/pgp_config_v1.json` SHA-256 `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1`.
- `cyp/artifacts/d055_substrate/substrate_config_v1.json` SHA-256 `49da5abdf48ee2d9ac994d13ba17a5afeae620cf6891533d71e4d3d279d7410c`.
- `sub_run.select_members` keeps the 150 updated-T121 cells with repetition at most 5 and fold at most 5 (75 members), seed from each `cell_plan.json`, with `verify_cell`, the reference gate and the encoder-hash checks as in D038 and D055.

## 7. Race contract (D068, approved 2026-12-15 for writing code, config, tests and split artifacts only)

D068 fixes the contract (text in `notes/Decisions.md`; not repeated here). Summary of what it sets and the feasibility figures behind it:

- Data and hygiene: pinned tab read in row order with `partition_assignment.csv`, both hashes frozen in config and checked at load; D056 hygiene. Training block 12,620 rows, 12,443 unique full InChIKeys, 177 collapsed, 0 conflicts; 83 connectivity blocks hold rows with conflicting labels (kept as separate rows in one group and reported). Whether the encoder sees stereochemistry was not verified.
- Split: training block only, D055/D056 method verbatim. Illustrative feasibility (scratchpad, not frozen): 12,443 compounds in 5,137 groups; 287 groups of at least 8 hold 32.8 percent of compounds; [Superseded by the Correction (2026-12-15, same day) below: 20 percent of small groups is about 1,672 compounds, about 13.4 percent of the training block (D055 rule kept; larger fraction not adopted); development about 10,770 compounds, about 2,150 per validation fold.] Prevalence of development about 0.53. External sets I, II and III stay sealed and separate. 75 members; stop if a validation fold lacks a class.
- Arms A to D as D056 with settings from `pgp_config_v1.json`; no fine-tuning; member-to-checkpoint rule as D055 section 4, confirmed from code and config text only, not against the CoreHPC cell manifests. Pooled race, one winner; primary mean per-member validation AUPRC with prevalence and AUPRC minus prevalence beside it; ties A, B, C, D.
- Report-only slices (four buckets, none affects selection, cutoff or freeze): electrophysiology, binding, both, unknown. Illustrative counts (scratchpad `slices.py`, not frozen), whole file / training block: electrophysiology 1,938 / 1,932; binding 2,285 / 2,285; both 87 / 84; unknown 9,135 / 8,319. "Both" holds 12 compounds with a third class and is small (about 17 per validation fold), so its per-member values are noisy. Blocker fraction: binding 0.741, electrophysiology 0.611, both 0.609, unknown 0.415. Keyword rules and a slice-table hash are frozen before the race.
- Cutoff: lowest cutoff maximizing pooled development recall subject to a precision floor and minimum flagged count, on scores averaged over the 15 members that held each compound out; research-only if none qualifies. Report-only prevalence-adjusted precision at 0.20, 0.10 and 0.05 (illustrative). External test III has a measured prevalence of 4.6 percent (34 of 740).
- Later single sealed scoring (separate explicit step): internal holdout and externals I, II, III once each, 75-member ensemble mean, no retuning; I and II descriptive only; diagnostics with and without the connectivity blocks shared with the externals (6 and 2) and with the CYP inhibition pool (102).
- Code authorized to be written: `herg_data.py`, `herg_run.py`, `herg_config_v1.json`, a slice-table builder and `test_herg_pipeline.py`, adapted from P-gp; frozen P-gp files unchanged. Checks before any run: hashes at load, fold-support check, encoder reference gate, smoke test, one-member interactive CPU timing extrapolated to 75 members against the requested wall time (never through Slurm); hash verification before any Slurm submission. Execution commands are prepared for the owner to run.

The code written under this contract is described in section 8.

Correction (2026-12-15, same day): the holdout-size estimate above (about 13 percent of the training block; 1,672 compounds; "larger fraction not adopted") misread the D055 rule and is superseded. `sub_data.assign_test` takes whole small groups (under 8 compounds) in seeded random order until the holdout reaches test_fraction times the number of compounds, so the holdout is about 20 percent of compounds, drawn only from small groups; the P-gp holdout (235 of 1,173) is consistent with this. The decision (keep the D055 rule verbatim) is unchanged. Corrected expectation, not a result: holdout about 20 percent of the training-block compounds, development about 80 percent, validation folds about 1,990 structures each on the structure count of 12,443. Exact numbers come from the split run, counted in compounds and structures. Source: coordinator reading of the code; not verified by the bookkeeper.

## 8. Code, config and tests under D068 (written 2026-12-15, uncommitted)

Status: written and syntax-checked (py_compile passed on all four Python files); the test file, slice build and split have since been run by the owner (results below). No sealed partition was scored. File hashes are in the supporting record. The frozen P-gp and D055 files were not edited.

- `cyp/artifacts/d068_herg/herg_config_v1.json`: generated from `d056_pgp/pgp_config_v1.json` for arms A to D, shared head, members, seeds, selection and the fine-tune trigger. Adds the pinned Dataverse source with file and partition-table hashes and partition sizes 12,620 / 44 / 41 / 740; the ChEMBL pin SHA256SUMS hash (`139e87bd97c0557ba08b6153e6465c65c7768a84b2b6863004f2e8a508125fd8`) for slices; four report-only slices with keyword rules; adjusted-precision priors 0.2, 0.1, 0.05; a threshold block with precision_floor and min_flagged null, to be set by a separate decision entry; and a sealed-partition test block.
- `cyp/scripts/herg_data.py`: reader aligned to the partition table; D055 hygiene and grouping reused from `sub_data`; slice rules; out-of-fold scores; adjusted precision; threshold table. Cutoff rule: highest pooled recall subject to the precision floor and minimum flagged count, ties to the lowest cutoff, research-only if none qualifies, never relaxed.
- `cyp/scripts/herg_slices.py`: builds `slice_table.csv` from the pinned ChEMBL pages (nM, exact "=", non-duplicate values) and verifies the pin hashes.
- `cyp/scripts/herg_run.py`: modes split, race, threshold, test. Split handles the training block only and hygiene-checks the three external sets, which stay sealed. Race is pooled, with report-only per-slice AUPRC and per-member columns. Threshold writes the full table and applies the rule only when floor, count and a decision reference are all given. Test scores the holdout and each external set once, separately, behind `--authorize-inference` and `--authorize-sealed-scoring`. Reuses `pgp_head` and `sub_run` machinery unchanged.
- `cyp/tests/test_herg_pipeline.py`: written; passed (see below).

Test result: `cyp/tests/test_herg_pipeline.py` passed against the code hashes recorded above.

Slice build (2026-12-15; `herg_slices.py` with config SHA-256 `3be312d9...b814`, on the pinned ChEMBL directory): 10,751 activities kept, 2 activities without InChIKey, 9,802 ChEMBL compounds. Slice counts over all ChEMBL compounds (not restricted to the hERG file): electrophysiology 4,158; binding 2,974; both 146; unknown 2,524. Output `analysis/herg_001_slices_20261215/slice_table.csv`. File-level slice counts come from the split report; hERG-file compounds with no ChEMBL value are assigned unknown at the split step.

Split (2026-12-15; `herg_run.py split`, output `analysis/herg_001_split_20261215`, using the slice table above; training block only; external sets hygiene-checked and not scored):

| Item | Result |
|---|---|
| Training block source rows | 12,620; 177 duplicate rows collapsed (same label; 91 positive) |
| Kept compounds | 12,443 (6,552 positive) |
| Development | 9,914 compounds, 5,194 positive (52.4 percent) |
| Internal holdout | 2,529 compounds, 1,358 positive (53.7 percent); 20.3 percent of compounds |
| Validation fold support | 1,918 to 2,044 compounds per fold; positives 947 to 1,155, median 1,040 |

The holdout fraction of 20.3 percent agrees with the corrected D055 behaviour recorded in the D068 correction note and replaces the section 7 expectation of about 20 percent; the superseded 13 percent figure stays superseded. Report-only slice counts in the split, structures (positives); no label-based stratification or balancing was used:

| Slice | Development | Holdout |
|---|---|---|
| electrophysiology | 1,503 (921) | 418 (256) |
| binding | 1,802 (1,327) | 404 (298) |
| both | 68 (45) | 15 (6) |
| unknown | 6,541 (2,901) | 1,692 (798) |

Development sums to 9,914 and holdout to 2,529. Overlap with the CYP inhibition pool by connectivity block: development 59, holdout 22. Output hashes, including the split's SHA256SUMS, report json and fold-support csv, are in the supporting record. Previously missing (the SHA256SUMS hash and per-slice counts): recovered 2026-12-15 from `split_report.md` and shasum on the disk files in `analysis/herg_001_split_20261215`. No model was run and no sealed label was scored.

One-member timing (2026-12-15; `herg_run.py race --timing-only-cell 0`; local interactive CPU run, no Slurm; host Miless-MacBook-Pro-10.local; batch size 256; reference tolerance 1e-5; one LightGBM thread, one torch thread; LightGBM 4.7.0; source: printed JSON from the run). Output `analysis/herg_001_race_timing_20261215` (file hash not yet recorded).

| Item | Result |
|---|---|
| Member time | 66.41 s (build 1.17, gate 0.44, embed 9.28 for 9,914 development structures, head 55.47) |
| Extrapolated 75 members | 4,980 s, 69.2 percent of the 7,200 s requested wall (the CYP-014/D038 reference value); fits_requested_wall true |
| Reference gate | 560 comparisons, max absolute difference 9.19e-07, within 1e-5 |
| Encoder state SHA-256 | `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, identical to the CYP-014 and CYP-015 timing runs for the same cell |
| Embedding dimension | 600 |
| sealed_file_loaded | false |

The extrapolation is a straight multiple of one cell, not a guarantee. Input hashes in the output equal the logged values (config, structures_dev, dev_fold_assignments; the dataset and original-split hashes are in the supporting record). The `herg_run.py` hash on disk at the run was not recorded. No race has been run.

Development race (2026-12-15; user-run, local CPU, no Slurm; 75 members, 4 arms; one LightGBM thread, one torch thread; LightGBM 4.7.0; output `analysis/herg_001_race_20261215`; sources: printed selection and the summary read and hashed from disk; log `analysis/herg_001_race_20261215.log`, hash not recorded). Total member time 5,540 s (about 92 min), against the one-member extrapolation of 4,980 s: the straight-multiple extrapolation understated the total by about 11 percent but stayed under the 7,200 s reference. The 75-member reference gate result was not re-read from the summary (not yet read). sealed_file_loaded false; slices not used for selection; input hashes in the summary equal the logged values.

Mean development validation AUPRC (selection-biased: best l2 of the grid for arm A, best of four arms), mean prevalence 0.5240:

| Arm | AUPRC | SD across members (descriptive; folds overlap) | AUROC |
|---|---|---|---|
| A, L2 logistic (l2 = 100, grid interior) | 0.8062 (minus prevalence 0.282) | 0.0259 | 0.8009 |
| B, ECFP4 LightGBM | 0.8029 | 0.0251 | 0.7809 |
| C, LightGBM on frozen embeddings | 0.8462 | 0.0239 | 0.8296 |
| D, Chemprop head | 0.8318 | 0.0265 | 0.8192 |

Winner by the pre-set rule: C. Paired against A: C better in 75 of 75 members (mean +0.0399); D better in 69 of 75 (+0.0256); B better in 27 of 75 (-0.0033). Fine-tune trigger not triggered (arm B 0.8029 against encoder arms 0.8062, 0.8462, 0.8318). The winner is not frozen and no cutoff is set.

Report-only slice AUPRC (mean over members; slice prevalence for A: binding 0.735, both 0.635, electrophysiology 0.614, unknown 0.444; mean validation slice sizes about 360, 14, 301 and 1,308):

| Arm | Binding | Both | Electrophysiology | Unknown |
|---|---|---|---|---|
| A | 0.9056 | 0.9370 | 0.8408 | 0.7548 |
| B | 0.8958 | 0.9030 | 0.8252 | 0.7498 |
| C | 0.9164 | 0.9272 | 0.8696 | 0.8088 |
| D | 0.9111 | 0.9163 | 0.8596 | 0.7908 |

The both slice is too small to read. Hashes are in the supporting record.

Threshold table (2026-12-15; user-run `herg_run.py threshold`, arm C; no floor, count or decision reference given, so the rule printed a null result as expected; no model run; sealed file not loaded; output `analysis/herg_001_threshold_20261215`, read and hashed from disk). Basis: 9,914 development structures, 5,194 positive (prevalence 0.5239); score is the out-of-fold mean over the 15 members that held each structure out. The sealed scoring will use a 75-member mean, so sealed precision and recall are measured, not assumed. The table has 9,911 cutoffs.

Illustration only (derived from the table by the coordinator, not by the script; development data, selection-biased; highest recall with precision at or above the floor; minimum flagged count 50 for this illustration; adjusted precision shown at the priors given):

| Floor | Cutoff | Flagged | Recall | FPR | Adjusted precision |
|---|---|---|---|---|---|
| 0.70 | 0.377 | 6,584 | 0.887 | 0.418 | 0.191 at 0.1 |
| 0.75 | 0.467 | 5,513 | 0.796 | not given | 0.233 at 0.1 |
| 0.80 | 0.552 | 4,536 | 0.699 | 0.192 | 0.288 at 0.1; 0.161 at 0.05 |
| 0.85 | 0.634 | 3,663 | 0.600 | 0.116 | 0.563 at 0.2; 0.364 at 0.1; 0.213 at 0.05 |
| 0.90 | 0.732 | 2,700 | 0.468 | 0.057 | 0.476 at 0.1; 0.301 at 0.05 |
| 0.95 | 0.843 | 1,489 | 0.272 | 0.016 | 0.659 at 0.1; 0.478 at 0.05 |

Observation: at every floor from 0.6 to 0.95 the flagged count is at least 1,489 on development, so a minimum flagged count of a few hundred does not bind and the floor sets the cutoff. No floor or count is set; hashes are in the supporting record.

Arm C error audit (2026-12-16; read-only, development data only; no relabeling, cutoff change, fit, scoring, repo edit, download, reference-panel, holdout or external access; no decision made). Scratchpad scripts outside the repository (hashes in the supporting record); inputs: threshold table, arm C validation predictions (mean over the 15 members that held each structure out), `structures_dev.csv`, and the pinned ChEMBL_37 derived csv matched on full InChIKey. BindingDB not used (no assay descriptions).

Cutoff used: the full-precision table row 0.6335750873333333 (floor-0.85 illustration row; 3,663 flagged, precision 0.85012, recall 0.59954). Reproduced: 3,114 catches of 5,194 labeled blockers, 2,080 misses (40.0 percent); 549 false positives; 4,171 true negatives.

Limits: the Dataverse file has no per-compound source for the label, and ChEMBL_37 values are a newer release, kept distinct from the label source. Six development blockers have ChEMBL documents only from 2021 or later. Assay class is a keyword reading of ChEMBL descriptions, not of the source papers; ChEMBL assay_type is not informative. Strict functional evidence excludes 108 ChEMBL rows whose description names both patch clamp and binding or displacement.

Miss rate by evidence class (labeled blockers):

| Class | Blockers | Misses | Miss rate |
|---|---|---|---|
| Functional current, exact | 871 | 397 | 0.456 |
| Binding-only, exact | 1,327 | 452 | 0.341 |
| Mixed functional and binding | 45 | 12 | 0.267 |
| Mixed other | 52 | 16 | 0.308 |
| Ambiguous (flux, unspecified, binding-worded) | 702 | 347 | 0.494 |
| Bounds only | 87 | 59 | 0.678 |
| No ChEMBL match | 2,110 | 797 | 0.378 |

Proximity to 10 uM (strict functional, median functional IC50): at most 1 uM, 231 blockers, 39 misses (0.17); 1 to 3.3 uM, 297, 129 (0.43); 3.3 to 10 uM, 342, 229 (0.67); at or above 10 uM, 1, 0. All exact-evidence blockers show the same gradient (0.21, 0.38, 0.59). Within a band, functional blockers are missed somewhat more than binding at 3.3 to 10 uM (68 vs 50 percent) and somewhat less at 1 uM or below (17.5 vs 21.7 percent).

Label consistency: 3 blockers have exact values on both sides of 10 uM (drug_ids 9965, 5162, 2325), all caught; only 9965 shows cross-class disagreement. Labeled blockers with an exact ChEMBL reference at or above 10 uM: 3 of about 3,000 (9965 caught; 614 at 82,600 nM missed; 8718 at 13,000 nM caught). Bounds were never treated as exact: 100 blockers carry a bound; resolving toward blocker 35 (6 misses), toward non-blocker 2 (1 miss, drug_id 12117), unresolved 63 (52 misses; all ">" with values 10 to 8,900 nM, median 1,000 nM). Miss rate by earliest ChEMBL document year: 0.28 for 2006 to 2010, 0.52 for 2011 to 2015 (association only).

Clear functional blockers (all exact functional values at or below 1 uM): 251 blockers, 205 catches, 46 misses (18.3 percent). Catches and misses cluster by scaffold (concordant-pair statistic 360 vs permutation mean 256, sd 19; 0 of 5,000 permutations reached it); 17 percent of misses are in scaffolds with at least two clear blockers against 64 percent of catches; 16 of 17 scaffolds with at least three clear blockers are fully caught. Misses vs catches: basic amine (rough SMARTS) 65 vs 97 percent; median cLogP 3.5 vs 4.6; median TPSA 82 vs 59; median nearest-neighbour Tanimoto (ECFP4, 2,048 bits) to compounds outside the own scaffold 0.65 vs 0.71, below 0.4 in 13 vs 3 percent; median scaffold group size 2 vs 4. Non-basic clear blockers: 22, of which 16 missed (73 percent); basic: 229, 30 missed (13 percent). These are associations only, and scaffold-grouped folds make some clustering expected. The nearest-neighbour measure used all development compounds outside the own scaffold, not the specific training folds.

Representative drug_ids (drug_id is the key; compound_id repeats across stereoisomers): clear functional misses 875, 5543, 10498, 7460, 9516, 9882, 7777; clear catches 2171, 7830, 8913; near-line misses 2891, 312, 6373; unresolved-bound misses 6360, 6421, 11438, 8084. Per-compound scores and values are in the scratchpad table (supporting record).

Reported conclusion (a recommendation, not a decision): the evidence does not by itself justify a functional-only development comparison; chemical coverage should be investigated first, because miss rate tracks nearness to 10 uM in every evidence class, misses among clear blockers associate with non-basic, lower-logP, higher-TPSA structures in small or singleton scaffolds, ChEMBL rarely contradicts the labels, and a functional-only subset (about 1,400 development structures, 871 blockers) would drop the 63 percent of blockers without strict functional evidence. The fold-specific nearest-neighbour check followed and is reported next.

Fold-specific nearest-neighbour check (2026-12-16; dev-only, read-only diagnostic; no fit, inference, scoring, label, split, model or cutoff change; no holdout, external, reference-panel or sealed access; no decision made). Arm C cutoff as in the audit above (0.6335750873333333; 3,663 flagged).

Method: for each of the 9,914 development structures and each of the 5 repetitions, the training pool is every development compound outside its validation fold (`dev_fold_assignments.csv`, keyed by compound_id, the connectivity block; the file has no seed column, so the 3 seeds share one training set per repetition). Similarity is Tanimoto on ECFP4 (radius 2, 2,048 bits). Per structure and repetition: nearest-neighbour similarity, mean of the top 5, and the labels of the top 5 (blocker share); each is averaged over the 5 repetitions (nn1_mean, top-5 mean, knn5 blocker-share mean). This is fingerprint-space coverage, not coverage in the frozen embedding space. Frozen-embedding neighbours were not computed: the race and timing outputs do not save embedding matrices, the encoder differs per cell so there is no single embedding space, and the saved TDI reference-check embeddings are for other compounds and were not opened. Scripts are in the scratchpad, outside the repository (hashes in the supporting record).

Coverage and misses, labeled development blockers (5,194; 3,114 catches, 2,080 misses). Coverage barely separates misses from catches: median nn1_mean 0.656 (misses) vs 0.680 (catches); miss rate by coverage tercile (edges 0.591 and 0.727): low 767/1,732 = 0.443, mid 672/1,731 = 0.388, high 641/1,731 = 0.370; 311/620 = 0.502 when nn1_mean is below 0.4. Neighbour labels separate them: median top-5 blocker share 0.56 (misses) vs 0.88 (catches).

Potency by coverage, exact-evidence blockers (misses/total):

| Potency band | Low coverage | Mid coverage | High coverage |
|---|---|---|---|
| at most 1 uM | 88/299 | 58/306 | 41/290 |
| 1 to 3.3 uM | 134/337 | 117/312 | 118/313 |
| 3.3 to 10 uM | 197/362 | 229/380 | 241/395 |

Median arm C score by potency band is flat across coverage at 1 to 3.3 uM (0.710, 0.720, 0.722) and at 3.3 to 10 uM (0.574, 0.573, 0.571), and rises with coverage only at or below 1 uM (0.781, 0.805, 0.892).

Close-neighbour buckets (nn1_mean at least 0.7; by top-5 blocker share; misses/total). Direct-comparison version (saved floating-point means compared directly; the version quoted in chat): share below 40 percent 279/349 (miss rate 0.799); 40 percent to below 80 percent 375/682 (0.550); 80 percent or above 173/1,171 (0.148); all three 827/2,202. Shares of the 827 misses: 33.7, 45.3 and 20.9 percent. Boundary note: the blocker-share means are multiples of 0.04, and 90 blockers sit exactly at 0.4, 117 at 0.8, plus a few nn1_mean values at exactly 0.7 stored just below 0.7. With 6-decimal rounding on both variables, which applies the stated thresholds exactly, the same table is: below 40 percent 276/344; 40 to below 80 percent 380/691; 80 percent or above 173/1,172; total 829/2,207. The 80-percent-or-above bucket is essentially unchanged; the other two shift by about 3 to 9 compounds. The middle bucket holds the most misses; the below-40-percent bucket does not account for most of them. This corrects an earlier overstatement in discussion that most high-coverage misses sit where nearby training compounds are mostly non-blockers: 279 of 827 (33.7 percent) are in that bucket. Within the 1,171 blockers in the highest bucket, non-basic 41/129 missed (0.318, rounded version) vs basic 132/1,043 (0.127).

Non-basic gap (rough SMARTS basic-amine flag; proxy only): it persists in the highest-coverage third. All labeled blockers, non-basic vs basic miss rates by coverage tercile: low 420/544 (0.772) vs 347/1,188 (0.292); mid 273/378 (0.722) vs 399/1,353 (0.295); high 178/265 (0.672) vs 463/1,466 (0.316); coverage-standardized difference 0.435. Exact-evidence blockers: low 218/251 (0.869) vs 201/747 (0.269); mid 144/184 (0.783) vs 260/814 (0.319); high 101/144 (0.701) vs 299/854 (0.350); standardized 0.494; 0.462 when standardized for potency band by coverage together; 0.476 at reference potency below 3.3 uM. The gap narrows with coverage (about 0.60 to 0.35 in exact-evidence blockers) but does not close. Clear functional blockers (251) by tercile: non-basic 7/10, 6/9, 3/3 vs basic 16/74, 6/74, 8/81; too small to read. Caveats: the basicity rule is a rough proxy; ECFP4 coverage is not embedding-space coverage; associations only.

Arm B inside this diagnostic (B rank-matched to the same 3,663 flags, B cutoff 0.580149896): B catches 24.8 percent of C's misses; C catches 31.5 percent of B's misses. Among the 173 C misses with close blocker neighbours (nn1_mean at least 0.7 and top-5 blocker share at least 0.8) B flags 36.4 percent; among the 279 misses with mostly non-blocker neighbours B flags 7.5 percent. Example drug_ids (repetition 1 neighbours): 4052, 11692, 6550, 4957, 9112, 9884, 5348, 11293. A separate comparison of clear functional blockers that B flags and C misses against the reverse follows.

Arm B versus arm C, clear functional blockers (2026-12-16; dev-only, read-only diagnostic; no fit, inference, scoring, label, split, model or cutoff change; no holdout, external, reference-panel or sealed access; no decision made). Arm C at its exact cutoff 0.6335750873333333 (3,663 flagged); arm B rank-matched to the same 3,663 flags (B cutoff 0.580149896), with B score the mean over the 15 members that held each structure out (from `herg_race_val_predictions.csv`). Clear functional blockers: strict functional-current evidence with all exact functional values at or below 1 uM (251 blockers). Basicity is the rough SMARTS proxy; coverage is nn1_mean from the neighbour check above. Scripts are scratchpad files outside the repository (hashes in the supporting record); one inline check of the bucket boundaries (recorded in the neighbour-check entry) and a small inline calculation of Spearman correlation and distance to cutoff were unsaved.

Agreement, 251 blockers (total; basic / non-basic): both flag 173 (170 / 3); C flags and B misses 32 (29 / 3); B flags and C misses 13 (10 / 3); neither 33 (20 / 13). Of the 16 non-basic blockers that C misses, 13 are also missed by B. Spearman correlation of C and B scores on these 251: 0.80.

Medians by group (potency nM / nn1_mean / top-5 mean / top-5 blocker share / cLogP / TPSA / C score / B score): B-only 700 / 0.557 / 0.449 / 0.80 / 3.14 / 73.1 / 0.579 / 0.639; C-only 419 / 0.641 / 0.581 / 0.68 / 4.39 / 63.9 / 0.732 / 0.501; both 398 / 0.695 / 0.613 / 1.00 / 4.59 / 58.6 / 0.908 / 0.808; neither 540 / 0.649 / 0.507 / 0.60 / 3.71 / 83.8 / 0.488 / 0.454. Distance to cutoff: B-only cases have median C score 0.054 below C's cutoff, 8 of 13 within 0.1; C-only cases have median B score 0.079 below B's cutoff, 19 of 32 within 0.1.

Counts by potency band and coverage half (coverage split at the nn1_mean median 0.672; B-only | C-only | both | neither): at most 300 nM, higher coverage 0 | 3 | 40 | 3, lower coverage 3 | 8 | 31 | 5; 300 nM to 1 uM, higher coverage 2 | 10 | 59 | 9, lower coverage 8 | 11 | 43 | 16. C-only outnumbers B-only in every cell.

Extension (any exact evidence, reference IC50 at most 1 uM, 956 blockers; not the clear functional set): B-only 73 (43 basic / 30 non-basic); C-only 117 (102 / 15); both 634 (592 / 42); neither 132 (80 / 52). By coverage half: higher coverage B-only 15, C-only 57; lower coverage B-only 58, C-only 60. Within 0.1 of the other model's cutoff: B-only 42 of 73 (for C), C-only 71 of 117 (for B).

Representative cases (drug_id; scores C/B; exact electrophysiology value; repetition 1 neighbours). B flags and C misses: 3242 (0.619/0.840; 233 nM, CHEMBL1110017/CHEMBL1157885, 2010; nearest neighbour 6105 at similarity 0.64, 82 percent of query atoms in the common core, blocker at 492 nM, C 0.88; 2-ethoxyethyl in place of 4-methoxybenzyl on the same benzimidazole-pyrrolidine core; cLogP 2.2); 7861 (0.562/0.706; 8 nM, CHEMBL827807, 2004; neighbours 954 and 7524 at 0.46, blockers with C near 0.5, no exact ChEMBL value for them); 11869 (0.582/0.704; 1,000 nM, same 2004 document; methanesulfonanilide, TPSA 103); 2994 (0.579/0.680; 980 nM, CHEMBL2176358/CHEMBL2169882, 2012; azetidine analogues at 0.64 to 0.67 are blockers at 830 and 2,200 nM, C 0.57 to 0.77); 4739 (non-basic, 0.583/0.736; 380 nM; nn1_mean 0.37). C flags and B misses: 6699 and 21 (0.897/0.501 and 0.850/0.502; 420 and 60 nM, CHEMBL2406366, 2013; nn1_mean 0.32 for both; non-basic neighbours at similarity 0.32); 4134 (0.920/0.560; 850 nM, CHEMBL3635896/CHEMBL3632483, 2015; neighbour 5795 at 0.63, maximum common substructure 71 percent, blocker at 3,760 nM); 1217 and 7491 (0.848/0.558 and 0.833/0.533; blocker neighbours at 0.62 to 0.66; 920 nM for 1217 and its neighbour 10015). All representative values are exact electrophysiology values from single documents; several neighbours have no exact ChEMBL value.

Readings as reported (associations, not causes). Toward a representation gap: close-analogue misses by small margins (3242), the methanesulfonanilide chemotype scored low by C (7861, 11869), C catching low-coverage lipophilic basic compounds that fingerprint neighbours cannot support (6699, 21), and most non-basic misses shared by both models (13 of 16). Toward potency or assay differences: the B-only cases are weaker (median 700 nM against 419 nM) and sit near C's cutoff; some neighbours differ in potency (the 4134 neighbour is about 4 times weaker); no straddles exist by construction in this set and no assay disagreement was found in the representative cases. Unclear: embedding-space neighbours were not computed (the race and timing runs do not save embeddings); the groups are small (13 B-only, 32 C-only, 3 and 3 non-basic); many neighbours have no exact ChEMBL value; roughly half of the discordant cases are within 0.1 of one model's cutoff; scores are 15-member development out-of-fold.

D069 challenger code, config and one-member timing (2026-12-16; uncommitted; development-only; hashes in the supporting record). Written under D069: `cyp/scripts/herg_challenger.py`, `cyp/tests/test_herg_challenger.py` and `cyp/artifacts/d068_herg/herg_challenger_config_v1.json`. The config holds the three rungs (num_leaves / max_depth / min_child_samples 15/4/20, 15/6/20, 31/6/20), the fixed arm C settings and the win-rule thresholds as approved, plus choices the plan did not fix: 2,000 bootstrap replicates, seed 20261216, a rung-1 reproduction stop tolerance of 1e-4, and learning-curve checkpoints at rounds 50, 100, 200 and 300. Frozen files are unchanged.

One-member timing, cell 0 (user-run, interactive local CPU, no Slurm; host Miless-MacBook-Pro-10.local; one LightGBM thread, one torch thread; batch 256; LightGBM 4.7.0; source: printed JSON; output directory `analysis/herg_001_challenger_timing_20261216`, file hash not recorded):

| Item | Result |
|---|---|
| Member time | 52.86 s (build 1.10, gate 0.40, embed 10.0, head 41.34) |
| Rung 1, inner / outer seconds | 8.41 / 2.42 |
| Rung 2, inner / outer seconds | 10.53 / 2.96 |
| Rung 3, inner / outer seconds | 13.26 / 3.74 |
| Extrapolated 75 members | 3,964.5 s, 55.1 percent of the 7,200 s reference wall (straight multiple, not a guarantee) |
| Reference gate | 560 comparisons, max absolute difference 9.19e-07, within 1e-5 |
| Encoder state SHA-256 | `912a7085bed8ab6de90d02de4d2165c3fa6562977e4f01aeec9c6ed7c09b0c30`, same as the earlier timing runs |
| Rung-1 reproduction | outer predictions match the saved race arm C predictions for this member, max absolute difference 5.0e-09 (tolerance 1e-4) |
| Inner pooled AUPRC, this member (sklearn) | rung 1 0.8460, rung 2 0.8485, rung 3 0.8557 |
| sealed_file_loaded | false |

Rung 3 would be selected for this one member; this is a single-member value, not a result. Input hashes in the output equal the logged values. Harmless LightGBM deprecation warnings about eval_set were printed. The D069 timing requirement before the full run is met.

Full challenger run (2026-12-16; user-run, interactive local CPU, no Slurm; host Miless-MacBook-Pro-10.local; one LightGBM thread, one torch thread; batch 256; LightGBM 4.7.0; reference tolerance 1e-5; source: printed run manifest JSON, confirmed against the directory on disk). Output `analysis/herg_001_challenger_run_20261216` (`members/` with 75 cell directories, `embeddings/` with 75 saved .npy files, `smiles_order.txt`, `run_state.json`, `run_manifest_1797372873.json`; 3.4 GB; each `member.json` carries the arrays and curves hashes). 75 of 75 members done in one invocation of 3,810.7 s (timing extrapolation 3,964.5 s). No stop was triggered, so every member's rung-1 outer predictions reproduced the saved arm C within the 1e-4 tolerance and the reference gate passed; the per-member maximum differences are in the `member.json` files and have not been read. Input hashes in the manifest equal the logged values, the script hash equals the file on disk now, and sealed_file_loaded is false. The summarize step was run afterwards (next subsection).

D069 summarize result (2026-12-16; user-run `herg_challenger.py summarize`, local, no model, no encoder; source: printed JSON and `challenger_summary.json` read from disk; output `analysis/herg_001_challenger_summary_20261216`, hashes in the supporting record; first summarize run on real data, no error). Development evidence only; sealed holdout and externals not touched. No adoption, freeze, cutoff or flag change is made or recorded here; the win rule outcome below is a development result, and adoption and freeze are separate decisions not yet made.

Rung selection (inner pooled AUPRC): rung 3 (31 leaves, depth 6) chosen in 75 of 75 members; rungs 1 and 2 in 0. Mean inner pooled AUPRC by rung 0.8398 / 0.8438 / 0.8507. Selection sits at the edge of the ladder: more capacity than rung 3 was not tested and inner AUPRC was still rising. Rung 1 reproduces saved arm C (pooled AUPRC difference 0.0, identical operating point).

| Comparison | Arm C (rung 1) | Challenger (nested-selected) | Difference |
|---|---|---|---|
| A: mean per-member recall, cutoff from own inner scores at inner FPR at most 0.1163, applied to the outer fold | 0.5652 | 0.5893 | mean gain +0.0241; bootstrap over scaffold groups (2,000 replicates, seed 20261216) 95 percent interval 0.0188 to 0.0294 |
| A: mean realized FPR | 0.1093 | 0.1069 | excess -0.0024 |
| A: gain by repetition (positive in 5 of 5) | | | 0.0250, 0.0206, 0.0282, 0.0200, 0.0268 |
| B: pooled 15-member-mean scores, cutoff at FPR 0.1163 chosen with outer labels (descriptive, oracle cutoff) | 3,659 flagged, 3,111 TP, 548 FP, recall 0.5990, cutoff 0.63379, pooled AUPRC 0.8588 | 3,861 flagged, 3,313 TP, 548 FP, recall 0.6379, cutoff 0.62791, pooled AUPRC 0.8722 | recall +0.0389; AUPRC +0.0134 |

The comparison B operating point differs slightly from the frozen-table arm C cutoff 0.6335750873333333 (3,663 flagged) because the matching rule here is FPR 0.1163, not the 0.85 precision floor, which remains undecided.

Win rule as written in D069: all five conditions are met (gain at least 0.02 with the interval excluding 0; FPR excess within +0.01; at least 4 of 5 repetitions positive; comparison B same sign and at least +0.02; pooled AUPRC within -0.005 of arm C). The rule outcome is that the challenger meets the rule on development. This is not an adoption or freeze.

Fixed-rung descriptive comparisons against rung 1: rung 2 (depth alone) comparison A mean gain +0.0085 (interval 0.0053 to 0.0118), FPR excess +0.0011; rung 3 gain +0.0241. Comparison B pooled: rung 2 recall 0.6153, AUPRC 0.8631; rung 3 recall 0.6379, AUPRC 0.8722. Depth alone gives about a third of the comparison A gain; extra leaves at depth 6 add the rest.

Subgroups at the comparison B operating points (rough SMARTS basic-amine proxy; development, all 5,194 blockers; misses, rate):

| Group | Blockers | Arm C | Challenger |
|---|---|---|---|
| All | 5,194 | 2,083 (0.401) | 1,881 (0.362) |
| Basic | 4,007 | 1,211 (0.302) | 1,080 (0.270) |
| Non-basic | 1,187 | 872 (0.735) | 801 (0.675) |

The non-basic gap persists (0.675 against 0.270). The clear-functional subset was not computed (no list file supplied). The earlier audit recorded 871 non-basic misses at the frozen cutoff; 872 here is at the FPR-matched cutoff.

Training and inner-validation curves (means over members and inner fits, round 300):

| Rung | Train AUPRC / logloss | Inner-valid AUPRC / logloss |
|---|---|---|
| 1 | 0.9628 / 0.3311 | 0.8408 / 0.5137 |
| 2 | 0.9721 / 0.3035 | 0.8445 / 0.5083 |
| 3 | 0.9930 / 0.2196 | 0.8512 / 0.4991 |

Rung 2 minus 1: train AUPRC +0.0092, valid AUPRC +0.0037, train logloss -0.0276, valid logloss -0.0054. Rung 3 minus 2: train AUPRC +0.0209, valid AUPRC +0.0067, train logloss -0.0839, valid logloss -0.0092. The best round for inner-validation logloss and AUPRC is 300 (the last round) for all three rungs. Reading under the D069 rule: validation improves with capacity, so underfitting is supported in the sense that more capacity still helped; the train-validation gap widens (rung 3 train AUPRC 0.993 against valid 0.851) and validation gains per step are small; validation curves had not flattened at round 300, so n_estimators was also not at its optimum. LightGBM's logged average_precision is its own metric.

Design note: the keyword rules were tightened relative to the scratchpad audit (word-boundary matches for tail, current(s) and IK/IKr), so real slice counts can differ from the illustrative counts in section 7 (1,938 / 2,285 / 87 / 9,135). The counts from the slice build are authoritative.

Rung 3 development threshold check (2026-12-16; read-only on saved predictions; no fitting, inference, holdout, external, sealed or reference-panel access; script outside the repository, output `analysis/herg_001_challenger_threshold_20261216`, hashes in the supporting record). Proposals only: the precision floor, minimum flagged count, adoption, freeze and cutoff are all undecided, and no floor or flag count is approved for rung 3. The numbers below are shown for review.

Method: score = sum of the 15 rung 3 outer predictions of a structure divided by 15; a structure is flagged when score is at least the cutoff; 9,912 distinct cutoffs; best cutoff = highest recall subject to the precision floor and a minimum of 500 flags, ties to the lowest cutoff. Stop-on-fail checks passed: input hashes equal the logged values; rung 3 config is 31 leaves, depth 6, min_child_samples 20, 300 rounds; 75 member directories done; each member's repetition, fold, seed, checkpoint, split-manifest and encoder-state hashes equal the race summary; array hashes equal `member.json`; each member's validation structures equal the fold assignment; no duplicate structure keys; labels equal structures_dev; scores finite in [0,1]; each of the 9,914 development structures (5,194 blockers) has exactly 15 held-out scores. An earlier run of the same script wrote three table columns as numpy-repr text; that directory was deleted before any use and the script rerun (the other three files identical); only the final directory counts.

| Proposed floor (minimum 500 flags) | Cutoff | Flagged | TP / FP / FN / TN | Precision | Recall | FPR |
|---|---|---|---|---|---|---|
| 0.80 | 0.5347114790975038 | 4,822 | 3,858 / 964 / 1,336 / 3,756 | 0.80008 | 0.74278 | 0.20424 |
| 0.85 | 0.616494325213164 | 3,978 | 3,382 / 596 / 1,812 / 4,124 | 0.85018 | 0.65114 | 0.12627 |
| 0.90 | 0.7185587219502033 | 3,060 | 2,754 / 306 / 2,440 / 4,414 | 0.90000 (exactly 2,754/3,060) | 0.53023 | 0.06483 |

Context only: old arm C scores at its cutoff 0.6335750873333333 reproduce the earlier threshold-table row exactly (3,663 flagged; 3,114 / 549 / 2,080 / 4,171; precision 0.85012; recall 0.59954; FPR 0.11631). Rung 3 scores at that same cutoff, not for use: 3,812 flagged, 3,282 TP, 530 FP, precision 0.86097, recall 0.63188. Neither comparison cutoff from the summarize step was used. These are development estimates with 15 held-out scores per structure; a sealed ensemble would average 75 members, so its score distribution differs and these cutoffs are not transferable as is.

Test path and frozen-head config for the rung 3 head (written 2026-12-16 under the D070 stage plan, uncommitted; hashes in the supporting record). Status: written; the dev-only timing rehearsal of the `test` mode has been run (below). Sealed scoring is neither authorized nor run. The plan covered four items: a `test` subcommand in `cyp/scripts/herg_challenger.py`, the frozen head config `cyp/artifacts/d068_herg/herg_head_rung3_v1.json`, a dev-only timing mode, and tests. `herg_run.py` and the challenger config are unchanged. The challenger script changed only by the addition of the test mode and its helpers; run and summarize logic is unchanged, and the earlier dev run, summarize and threshold-check evidence refers to the previous script version. In `cyp/tests/test_herg_challenger.py`, the earlier source check that banned sealed file names anywhere in the file was replaced by a check that sealed-file reading happens only inside `run_test` after the authorization check.

Head config content: LightGBM on the frozen embedding, rung 3 (num_leaves 31, max_depth 6, min_child_samples 20, 300 rounds, other settings as arm C and the challenger config); cutoff 0.616494325213164 with status ok; precision floor 0.85; minimum flagged 500; decision reference D070; dev table `rung3_threshold_table.csv` hash `081c002c...`; dev row 3,978 flagged, TP 3,382, FP 596, FN 1,812, TN 4,124, precision 0.8501759678230266, recall 0.6511359260685406, FPR 0.12627118644067797. Status text in the file: frozen head and cutoff pending readback and explicit sealed-scoring authorization.

Test mode as written: it refuses to run unless the head parameters equal rung 3 of the challenger config, the dev table hash matches, and the cutoff recomputed from the table under the floor and count equals the frozen value. Each of the 75 members fits the rung 3 head on its outer-training pool (as in the dev run) and must reproduce its saved dev rung 3 predictions within 1e-4, otherwise the run stops before any sealed partition is scored. The 75 member predictions are averaged and a structure is flagged when the score is at least the cutoff. The holdout and each external set are reported separately with the D068 diagnostics. Sealed files are read only when both `--authorize-inference` and `--authorize-sealed-scoring` are given. `--timing-only-cell` is dev-only: it opens no sealed file, rejects the sealed flag, and extrapolates sealed embedding time from the measured per-structure rate with an estimated 3,354 sealed structures.

Dev-only timing rehearsal of the `test` mode, cell 0 (2026-12-16; interactive local CPU, no Slurm; host Miless-MacBook-Pro-10.local; 1 LightGBM thread, 1 torch thread; batch 256; LightGBM 4.7.0; source: printed JSON; output directory `analysis/herg_001_sealed_timing_20261216`, output file hash not recorded; hashes in the supporting record). The script hash in the output equals the file on disk. sealed_file_loaded false; input hashes in the output equal the logged values.

| Item | Result |
|---|---|
| Member time (cell 0) | 13.38 s: build 1.18, gate 0.34, embed of 9,914 dev structures 8.18, head 3.65 |
| Extrapolated per member | 16.15 s, using the measured per-structure embedding rate and an estimated 3,354 sealed structures |
| Extrapolated 75 members | 1,211.4 s, 16.8 percent of the 7,200 s reference wall (straight multiple, not a guarantee) |
| Reference gate | 560 comparisons, max abs diff 9.19e-07 (tolerance 1e-5) |
| Rung 3 reproduction | the rung 3 fit refitted for this member reproduces the saved dev rung 3 predictions exactly (max abs diff 0.0; tolerance 1e-4) |
| Head-config cutoff recomputation from the dev table | passed (the run did not stop) |

The 3,354 is the sum of the holdout and external partition counts and was an estimate for timing only; it is not a measured sealed count. This is a development-only rehearsal for one member: no sealed file was read, and it neither authorizes nor performs sealed scoring.

Sealed scoring, rung 3 head (2026-12-16; D070 head and cutoff; user-run `herg_challenger.py test`, interactive local CPU, no Slurm; host Miless-MacBook-Pro-10.local; 1 LightGBM thread, 1 torch thread; batch 256; reference tolerance 1e-5; LightGBM 4.7.0; source: printed summary and files read from disk; output `analysis/herg_001_sealed_20261216`, hashes in the supporting record). Scored once. Script `herg_challenger.py` hash equals the file on disk and the timing run; head config, challenger config and dev table hashes as logged; the holdout and the three external partition files were verified by hash against the split `SHA256SUMS`. 75 members; every member's rung 3 refit reproduced its saved dev predictions exactly (max abs diff 0.0). Total member time 1,249.9 s (timing extrapolation 1,211.4 s). Head: frozen rung 3 (31 leaves, depth 6, min_child_samples 20, 300 rounds); score is the mean of the 75 member predictions; flag when score is at least the cutoff 0.616494325213164. Dev reference at this cutoff (15 held-out scores per structure): precision 0.8502, recall 0.6511, FPR 0.1263. Partitions are reported separately and not pooled. Slices and "excluding" rows are report-only.

| Partition | n (positive; prevalence) | AUPRC | AUROC | Flagged | TP / FP | Precision | Recall | FPR | Mean member AUPRC |
|---|---|---|---|---|---|---|---|---|---|
| Internal holdout | 2,529 (1,358; 0.537) | 0.8848 | 0.8701 | 1,052 | 921 / 131 | 0.8755 | 0.6782 | 0.1119 | 0.8715 (SD 0.0045) |
| External test I (descriptive only, tiny) | 43 (30; 0.698) | 0.8650 | 0.7077 | 21 | 17 / 4 | 0.8095 | 0.5667 | 0.3077 | 0.8597 |
| External test II (descriptive only, tiny) | 41 (11; 0.268) | 0.5075 | 0.7848 | 9 | 5 / 4 | 0.5556 | 0.4545 | 0.1333 | 0.5282 |
| External test III | 740 (34; 0.0459) | 0.2231 (about 4.9 times prevalence) | 0.8157 | 131 | 19 / 112 | 0.1450 | 0.5588 | 0.1586 | 0.2173 (SD 0.0325) |

Excluding overlap (report-only): holdout without pool overlap (n 2,489) AUPRC 0.8832, AUROC 0.8693; test I without the 6 compounds sharing a connectivity block with the training block (n 37) AUPRC 0.8869, AUROC 0.7222; test II without the 2 sharing a block (n 39) AUPRC 0.6205, AUROC 0.8052; test III without pool overlap (n 725) AUPRC 0.2432, AUROC 0.8216. Test III shares no connectivity block with training.

Holdout slices (report-only): electrophysiology n 418 AUPRC 0.8466, AUROC 0.7901; binding n 404 AUPRC 0.9444, AUROC 0.8555; both n 15 AUPRC 0.8168 (too small to read); unknown n 1,692 AUPRC 0.8763, AUROC 0.8873.

Reading. On the holdout the dev operating point carried over (precision 0.875 against 0.850 on dev, recall 0.678 against 0.651, FPR 0.112 against 0.126). On the external sets the precision floor does not transfer: precision depends on prevalence, and test III (prevalence 4.6 percent) gives precision 0.145 at similar recall (0.559) and a higher FPR (0.159). The report-only adjusted precision values in the summary at assumed prevalences 0.2, 0.1 and 0.05 are 0.60, 0.40 and 0.24 on the holdout and 0.47, 0.28 and 0.16 on test III. Sets I and II are too small to read beyond direction. Arm C was not scored on the sealed partitions, so there is no sealed comparison with arm C; the challenger's gain over C is a development result only. The development-selected cutoff and head were frozen from development data alone; this scoring does not authorize changing either, and it decides nothing about flag wording, flag integration, the README rationale or whether the head ships.

## 9. Decisions (2026-12-15)

D067 (Approved for planning scope and audit-stage data steps only; text in `notes/Decisions.md`) covers: the victim as the affected molecule; use of the GitHub CardioTox partition files for InChIKey membership mapping of partitions only if the chosen release lacks a partition column; a report-only prevalence-adjusted precision beside the dataset precision (the training data are about 53 percent blockers); the hERG precision floor and minimum flagged count (originally held until the audit; see the third dated note below), with the P-gp 0.85 not reused by default; ChEMBL and BindingDB lookups permitted for the assay-type audit if the file lacks assay type; and logging under this session with D067 as the shared-log number. D067 authorizes no download of model data, run, training or scoring. Two dated notes on D067 (2026-12-15) record the release choice (section 4) and, within D067 scope, the repository pin and the assay-type lookups (sections 4 and 5); the pin resolves the durable-location Pending item.

A third dated note (2026-12-15) records, still within planning and audit scope with no run authorized: the race stays pooled (one pooled development matrix, one winner) with electrophysiology, binding and unknown assay-class slices report-only, with no effect on arm selection, cutoff or freeze; the annotation applies to predicted exposure increases of the victim only; the precision floor, minimum flagged count and cutoff are determined from development-set results (not reused from P-gp by default), replacing the audit-complete timing, with hERG-specific targets still needing an explicit decision entry before the sealed test; and the ChEMBL and BindingDB pin and the P-gp reference panel overlap are done (sections 4 and 5). The unknown-slice definition was left open by that note and is resolved by D068 (below).

D068 (Approved 2026-12-15 for writing code, config, tests and split artifacts only; text in `notes/Decisions.md`) fixes the race contract, the development-matrix split and the four-bucket report-only slice definition (section 7). It authorizes no run, execution, Slurm submission, test scoring or sealed-partition load, and no change to D052 to D056 or the frozen P-gp files. D067 text is unchanged. The holdout-size correction in section 7 is also recorded as a correction note under D068 in `notes/Decisions.md` (approved 2026-12-15; D068 section 2 sentence marked superseded in place).

A dated note under D068 (2026-12-15; text in `notes/Decisions.md`) records that the one-member timing run counts as the smoke test (smoke-test requirement only) and authorizes the local CPU development race; see section 12.

D069 (Approved 2026-12-16 as a development-only study; text in `notes/Decisions.md`) fixes a nested LightGBM capacity-ladder challenger study for arm C: three rungs (num_leaves 15 / max_depth 4, the current arm C; 15 / 6; 31 / 6; min_child_samples 20 throughout), the 75 existing outer members with the four other development folds of each repetition as inner folds (1,125 fits: 900 inner, 225 outer), selection by inner pooled AUPRC with ties to the lower rung, and a win rule fixed before fitting (comparison A at false-positive rate 0.1163 against the saved arm C, paired over 75 members with a scaffold-group bootstrap; five conditions including comparison B and an AUPRC floor of -0.005). Arm C, its cutoff 0.6335750873333333 and all D068 files stay unchanged; no change to labels, split, encoder, data or class weights. The reason is that arm C's LightGBM settings are the untuned TDI configuration and no training metrics were recorded in the race, so underfitting is a hypothesis, not a conclusion. The checkpoint mapping was verified from the race summary only (75 unique cells and checkpoint hashes, reference gates within 1e-5 with maximum 1.20e-06, 25 split manifests equal to the recorded hashes and `FREEZE_RECORD.json`); CoreHPC manifests were not checked and checkpoint files were not re-hashed. Authorized: writing `cyp/scripts/herg_challenger.py` and `cyp/tests/test_herg_challenger.py` (adapted from `herg_run.py`; frozen files unchanged), frozen-encoder embedding inference for the 75 members with embeddings saved for reuse (run by the user), and a one-member interactive CPU timing of rung 3 before any full run. Not authorized: Slurm, any change to arm C or its cutoff, selecting a winner or freezing anything, holdout, external or sealed-set access, reference-panel access, flag integration, GUI or README changes. Embeddings for the 75 members are now saved in `analysis/herg_001_challenger_run_20261216/embeddings/` (section 8). Open: per-fit LightGBM time is measured only for cell 0 (section 8), and inner fits train on about 60 percent of development against about 80 percent for outer fits. The precision floor and minimum flagged count were then set by D070 (below).

D070 (Approved 2026-12-16; text in `notes/Decisions.md`) sets, for the rung 3 head (31 leaves, depth 6, min_child_samples 20, 300 rounds), a precision floor of 0.85 and a minimum flagged count of 500 under the D068 section 5 rule, on pooled development scores averaged over the 15 members that held each structure out. The development-derived cutoff is 0.616494325213164 (3,978 flagged; TP 3,382, FP 596, FN 1,812, TN 4,124; precision 0.85018; recall 0.65114; FPR 0.12627; section 8 table row for 0.85). It is a dev estimate; the sealed ensemble averages 75 members. The floor and count are not relaxed; one cutoff qualifies, so the head is not research-only. D070 also records the choice of the rung 3 head for the sealed scoring; the old arm C cutoff 0.6335750873333333 is superseded for the hERG head only as a reference and is not changed or deleted. Nothing is frozen: the frozen-head configuration with readback, a test path for the rung 3 head and the explicit sealed-scoring authorization are separate later steps. Flag wording, flag integration and the README rationale are not decided.

D071 (Approved 2026-12-16; text in `notes/Decisions.md`) decides that the rung 3 head (frozen config `cyp/artifacts/d068_herg/herg_head_rung3_v1.json`, SHA-256 `c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a`; cutoff 0.616494325213164; 75-member ensemble mean; D070 floor 0.85 and minimum 500) ships as the hERG head for v1, on the single sealed scoring in `analysis/herg_001_sealed_20261216`. The sealed scoring was authorized in conversation immediately before it ran (one scoring of the frozen head and cutoff); this closes the earlier note that no authorization entry existed. Flag wording and the limitation line are deliberately deferred until the backend is wired to the front end; flag integration follows that wiring; the README rationale stays pending. Precision depends on prevalence (external test III precision 0.145 at prevalence 0.046), which the eventual wording must account for. Head, cutoff and sealed result are unchanged.

## 10. Pending (an explicit decision entry is required for each)

- The wording of the annotation and its limitation line.
- Flag integration (a separate step that follows the backend-to-front-end wiring).
- The README rationale.

Resolved 2026-12-16: sealed scoring run once, no further scoring pending (section 8); the rung 3 head ships as the hERG head for v1 (D071).

Resolved 2026-12-16: the hERG precision floor 0.85, minimum flagged count 500 and development cutoff 0.616494325213164 for the rung 3 head, and the choice of rung 3 as the head for the sealed scoring (D070).

Resolved 2026-12-15: exposure increases only; assay class pooled with report-only slices; ChEMBL and BindingDB pin; P-gp panel overlap; the exact slice definition (four buckets), the race contract and the development-matrix split (D068).

## 11. Claim boundary

The audit results in sections 4 and 5 are data-file descriptions and indicative cross-checks against current public records, not a reconstruction of the authors' inputs; assay classes are heuristic. The development race (section 8) used development data only; its AUPRC values are selection-biased. The sealed scoring of the rung 3 head was run once on 2026-12-16 (section 8); dev and sealed numbers are separate, the holdout and external sets are not pooled, and external sets I and II are descriptive only. Counts in section 7 are illustrative scratchpad figures; the section 8 slice and split counts are the measured ones. The release is pinned in the repository (uncommitted); the ChEMBL and BindingDB pulls are also pinned in the repository (uncommitted). The source review and asset verification in sections 3 and 6 are reading-level.

## 12. Stopping point and next step

Stopping point: release, ChEMBL pull and BindingDB pull pinned in the repository (uncommitted); assay-type audit partial; P-gp panel overlap done; D068 code, config and tests written (uncommitted); tests passed, slice table built, split run with output hashes recorded. One-member timing run done (section 8; reference gate passed, extrapolation fits the requested wall). A dated note under D068 (2026-12-15) counts that run as the smoke test required by D068 section 7 (waiver covers only that requirement; the run did not exercise writing and reading validation predictions across members, the race summary, or the threshold step on real output) and authorizes the 75-member development race to run locally on CPU, no Slurm, output `analysis/herg_001_race_20261215`. The race has since been run (section 8; arm C leads by the pre-set rule, not frozen). Still unrecorded: the timing output hash. The `herg_run.py` hash at the timing run was not recorded; the current disk hash equals the race-time value (not checked at the timing run). The threshold table on arm C validation predictions has been produced (section 8; no floor or count set). A read-only arm C error audit (2026-12-16, section 8) followed; a fold-specific nearest-neighbour check followed (section 8; dev-only diagnostic); the arm B versus arm C comparison for clear functional blockers has been logged (section 8). The arm C error audit, nearest-neighbour check and B-versus-C comparison were logged earlier on 2026-12-16 in section 8 and are unchanged. The LightGBM challenger plan was presented and approved on 2026-12-16 as D069 (section 9): the challenger code, config and tests were written and the one-member timing was run on 2026-12-16 (section 8; extrapolated 3,964.5 s for 75 members, 55.1 percent of the reference wall; rung-1 reproduction matched). The full 75-member challenger run was then completed on 2026-12-16 (section 8; 75 of 75 members in 3,810.7 s, no stop triggered, rung-1 reproduction and reference gate passed, sealed_file_loaded false). The summarize step was then run on 2026-12-16 (section 8): rung 3 selected in 75 of 75 members, comparison A mean recall gain +0.0241 (interval 0.0188 to 0.0294), all five D069 win-rule conditions met on development; this is not an adoption or freeze. A read-only rung 3 development threshold check was then run (section 8): proposal table at floors 0.80, 0.85 and 0.90 with minimum 500 flags, for review only. D070 (2026-12-16) then set the precision floor 0.85, minimum flagged count 500 and development cutoff 0.616494325213164 for the rung 3 head and chose rung 3 as the head for the sealed scoring (section 9); nothing is frozen. The `test` subcommand, frozen head config `herg_head_rung3_v1.json` and updated tests were then written (2026-12-16, uncommitted; section 8); the dev-only timing rehearsal of the `test` mode (cell 0) was then run on 2026-12-16 (section 8; extrapolated 1,211.4 s for 75 members, 16.8 percent of the 7,200 s reference wall; reference gate, rung 3 reproduction and cutoff recomputation passed; sealed_file_loaded false). The single sealed scoring of the rung 3 head was then run once on 2026-12-16 (section 8; 75 members, all dev reproductions exact, 1,249.9 s; holdout precision 0.8755, recall 0.6782, AUPRC 0.8848; external test III AUPRC 0.2231 at prevalence 0.0459, precision 0.1450, recall 0.5588; I and II descriptive only; no sealed arm C comparison). D071 (2026-12-16) decided that the rung 3 head ships as the hERG head for v1. The session was then declared closed, with the chat not archived. Final state: all session work uncommitted, nothing committed. Next: flag wording and limitation line (deferred until the backend is wired to the front end), flag integration (follows that wiring) and the README rationale, each needing its own decision entry; no sealed step remains. The project-log row was written on the session close.
