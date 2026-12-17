# Tripwire-CYP-017 Supporting Record

Supports `notes/Tripwire_CYP_017.md`. Dates: 2026-12-16 (opened), updated 2026-12-17. Earlier version: `notes/archive/Tripwire_CYP_017_supporting_archive_20261217.md`.

## Code, config and test files (D072; uncommitted, untracked)

| File | SHA-256 | Note |
|---|---|---|
| `cyp/scripts/pgpsub_data.py` | `7e61207a63a636191c4d03113af647a74bf21feac160246aeb7971672389d796` | current |
| `cyp/scripts/pgpsub_run.py` | `527eb2a54cde4d11aa29504aa2216a64dbdacd9943cd2f728685b77296eab413` | current; one-thread booster predict added (supersedes `bf4f0a506fe249af5ba4eae4e37ca75069bcf1215775983b0576dcb8a0844d56`, which in turn superseded `acc95c1a5e264868457abb21b1aa0bbf0ae00545e09e666b914a0ebef69effd4`, which lacked the per-member prediction-ID coverage check); modes fit-heads, score-holdout, evaluate and `rule_cutoff` added (tradeoff-mode version `986513337295d46955767843e2a5a2d9ba0e571033f17f078b64cab6e1910bab`; race ran at `4e1ddb80ffbd409e6eaa33f1e68d9f7bd6f486fee2578b6039fbfb8a33105fc9`; earlier `c490834b...`) |
| `cyp/tests/test_pgpsub_pipeline.py` | `8e4c0b65a30489c7238c2dcfda3be3e3666747ef1ef616de2e7c76f65474d281` | current; 41 tests, all pass (supersedes `002cb377b2f24d019b9ea88f2b3844ee325accb30da24fdbe69680aeb0618704`, 40 tests, which superseded `955bbad864cd9eeb2035d7e3c7fc4a6b42f6e2c4108ef0209fd900ce1e7e84ac`; extra and missing ID test added inside the existing fit-heads test); earlier (32-test version `93b632e528293acc58e63dbd0db968234ff39b91c62f0513521d94b5d70b5eed`; race ran at `be8e0faa...`, 31 tests; earlier `2cea1b40...`, 30 tests) |
| `cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json` | `40e01278d37f46ddb37507148cb18803dbaabdcd364ccd83bed6351fa8a2e032` | current; reserve_rule evidence_tier_headline; PXR blinded test protected; hERG external report-only; proxy_checks and out_of_scope; not_checked empty |
| `cyp/artifacts/d072_pgpsub/candidate_evidence_v1.csv` | `4fdae60140544778047f8a7f8c9dc528889fd3e4a84ee651d29573b51324cec9` | per-drug 38-drug source review |

Superseded values: config `10fb5551ecab8a02f740fe520b9b0c2743a1085e16ee4bd8fd818f73a5ee1c47` (uncontested_only), `d23e542a3e7c728ac6f451f51dcf8440d94ea0332ea23e0a9245d481779441a1`, `1ad795a687fae3cc552c92e1d575ec3526008b80074694067d98ee41ec113b24`; `pgpsub_data.py` `667c449413f49006f4efa72cd3d57b961b8f656e3fe6714420dce7447b99d674`, `c9229a2591d84c335534a33b6993858c11a4f4c30054df767adc0bf0a5c9f26e`; `pgpsub_run.py` `2ae248894ed37735baed66747a9cc6a29fcfb31721b60e1af836219a26443161`, `8c4ecd1b049c4c5d45682b5cc33bc3f2971c537f445454d602f00f19b305753a`; test file `3db09be2d7945e422c73bcca6b11bdf5b1aed794e2b6c42440cc3d8896467f35` (29 tests), `b11b2c76b4452450287a3e07bd96c73cfc5b038fb5d7805eb755c8b0793143ed`, `268d6ca200a04aca2839504b2c233dfdcb2679b5807f3274185ad1e1f3a9d2b9`.

Test run: `sh scripts/run_tests.sh cyp/tests/test_pgpsub_pipeline.py`, 30 passed (reported by the main conversation; output not in this record).

Blinded challenge structure file `cyp-challenge-TEST-BLINDED.csv` SHA-256 `a342f8444a8dcb531ca12f3685293f0bd6c36ae9073f491e44a9bc1cc4b741f9` (750 rows, 748 unique blocks): proxy check for the TDI test only (equivalence unverified). PXR TEST_BLINDED structures (513 rows, 512 unique blocks): protected structure file.

## Esposito pin

Archive `ci0c00525_si_002.zip`: 7,469,762 bytes, SHA-256 `cc1ce8f9c3cf33f766b65fea200347c2f160b9ee6596a4a17e2f2245591554fc` (matches the value supplied; manual browser save; archive not stored). Earlier scripted fetch of https://doi.org/10.1021/acs.jcim.0c00525.s002 (redirect to `pubs.acs.org/doi/suppl/10.1021/acs.jcim.0c00525/suppl_file/ci0c00525_si_002.zip`) returned HTTP 403, Cloudflare challenge, not bypassed.

Pin directory `cyp/data/esposito_pgp_substrate_si002_2026-12-17/`:

| File | SHA-256 |
|---|---|
| `PROVENANCE.txt` | `59febac90bc282e767ca313158f210d8a92e63099500164c2b0140f1334c9244` |
| `public_dataset_human_pgp_1114_compounds.csv` (101,018 bytes, extracted unchanged) | `d575c9b334d79df87498d98a2c5ebba9f3a663d0faff8884d39b81b3bdfec478` |
| `SHA256SUMS` | (listing file; hash not recorded) |

License CC BY-NC 4.0 as listed on the deposit, supplied in the task instruction; the deposit page was not fetched by the session.

## Pre-purge split outputs (superseded; kept on disk)

Directory `analysis/cyp_017_pgpsub_split_20261217/`; all output hashes verified against its `SHA256SUMS`.

| Output | SHA-256 |
|---|---|
| structures_dev | `b4c37a250d5df5537aea4b786f31f7be7f0fd2095443fac3eae9792a84febfca` |
| structures_holdout | `a8c60cd143f3574e37ca6e3ca190e6b64be8f7776b64978acdf89a9473e5e502` |
| dev_fold_assignments | `cd8a417572fdf58ee316fe532dc6fd14d2a4b66751f600d203eeb97964f2e40b` |
| compounds | `de46943bc374a5e68fb32c13e42653f348bedd1b4706874bd4c565d6ccb7089c` |
| dev_fold_support | `c536bf88c4038a47dcb1059c439e92a65cf942dfae1420ee461f9cb7f0e842a7` |
| overlap_by_compound | `db8a7110757b707edf75fe54f3deb769329b1836e4d1418ce39dac36530fb0e6` |
| cleaning_report | `18ddc2adbe315c5a61c21d469817e250b34ca822282e09b0ca899c03a07a1c2d` |
| split_report.json | `ae63fd155b05caa3b4f1b0dd023dcacdf1a69bbed572d47c1214cf772bdf01fd` |

## Purged split outputs (current split files)

Directory `analysis/cyp_017_pgpsub_split_purged_20261217/`; all output hashes verified against its `SHA256SUMS` (0 failures). An earlier run of the edited code wrote a mislabeled "kept" count; that directory was deleted and the code fixed before this run.

| Output | SHA-256 |
|---|---|
| structures_dev | `4b53d01b0e64fdd6d1f9ecaae44fc83b4ea3645040d62b3af598994390763d30` |
| structures_holdout | `84d44d5e9773cbdd1af774c5457e5699d5552e929bd8595a4f83e27515b8e69a` |
| dev_fold_assignments | `1182de0870bb2aaab2dadda68c112648358aff7023d6549bf2f52f88343d3a6e` |
| compounds | `ca771209755bf0a1ea687678bf98a96216e9e740df4bbf7452c53d70b5481c44` |
| dev_fold_support | `7757c7eb2ec05af96dd1247bae8dcff7cfbf636259ae01ddc4fce07d514af346` |
| overlap_by_compound (earlier run) | `22ffc7c3dee286061923e7255798b3cc6bb24f214cf0b67eb1d1a8e2a3ab088c` |
| purge_detail (earlier run) | `7c79bb2d1b396d370f3cbe5710e12da38205773a4f6819a2e92e8bfe372c4b14` |
| cleaning_report | `f6211d3e021dfc9dc6c4c7d9ddf1548f94a373ae104bc6595bccfbca0ee0a911` |
| split_report.json (earlier run) | `0f97ee1f41e95409d8648662bf12c3d6116437892c2199750f461c3724b297f7` |

## Rerun with the final config (current report files)

Directory `analysis/cyp_017_pgpsub_split_evidence_20261217/`; 9 of 9 `SHA256SUMS` lines verified. structures_dev, structures_holdout, dev_fold_assignments, compounds and dev_fold_support are byte-identical to the purged split above (hashes `4b53d01b...`, `84d44d5e...`, `1182de08...`, `ca771209...`, `7757c7eb...`); the split did not change.

| Output | SHA-256 |
|---|---|
| split_report.json | `c180271f07f31d5d2269f9571344da86a1c5699da8a68da7bd49368ec6835cc8` |
| purge_detail | `681b2cf630b12ae5686f598e4bbadedff7a4ad942fbfe4b6e30c4d5bd86025b3` |
| overlap_by_compound | `89280c544a3eef2e30d9b52168a7c2af0837be38be21ece13d85160999a8ab94` |
| cleaning_report | `f6211d3e021dfc9dc6c4c7d9ddf1548f94a373ae104bc6595bccfbca0ee0a911` |

Purge unchanged: 55 unique blocks, 55 rows (33 substrates, 22 non-substrates); 1,033 rows after (670 substrates, 363 non-substrates). Zero remaining overlap with the four sealed manifests (sealed blocks 506, 235, 318 and 2,061), the blinded challenge structures, the PXR blinded test, the 36-drug panel and the headline candidates; no block or group crosses development/holdout.

## 38-drug list and source review

List file `cyp/data/pgp_substrate_negatives_supplement_2026-12-11/pgp_substrate_negatives.csv`: SHA-256 `c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c` (full value; the Downloads copy and the repo copy match). Per-drug evidence table `cyp/artifacts/d072_pgpsub/candidate_evidence_v1.csv`, SHA-256 `4fdae60140544778047f8a7f8c9dc528889fd3e4a84ee651d29573b51324cec9`.

Review 2026-12-17 (read-only): web-fetch subagents; 13 PDFs (12 US labels plus the EU aliskiren SmPC) first unreadable binary, extracted locally with macOS PDFKit from harness-saved copies and read as text; 8 DailyMed labels re-fetched at later offsets for the substrate sentence; FDA 2020 archive copy not fetched (web.archive.org refused by the tool); PubMed and J Pharm Sci pages returned no content; ezetimibe DOI redirected to another host, not followed. Result tiers: headline 31 (including aliskiren), secondary 3 (paclitaxel, etoposide, domperidone), not supported 3 (docetaxel, celiprolol, ondansetron), unverified 1 (ezetimibe). Reserved Esposito rows: digoxin, fexofenadine, talinolol, prazosin (labels agree), aliskiren (label disagrees; unchanged). Headline positive panel 30 (26 outside Esposito, 4 reserved agreeing).

## hERG external sets (report only)

Label-free partition map `partition_assignment.csv`: SHA-256 `98fc11834e83e5153cfd5ec5bc2a16678c1ad120cca7e3096d52e0856b96c011`; membership of external I / II / III = 44 / 41 / 740 rows (43 / 41 / 739 unique blocks). Structure file `herg_karim_drugid.csv`: SHA-256 `cb99a0d6a38d7938043f0f5f840a258e3c072db911708b4c232c95e1a4a33239`, read for id and SMILES columns only; label column not accessed. Overlap by connectivity block: set I 1 (development), set II 0, set III 7 (6 development, 1 holdout); the repository normalization and the map's raw InChIKey blocks give the same counts. Compounds: CHEMBL192 (I); CHEMBL460472, CHEMBL1706858, CHEMBL252164, CHEMBL565612, CHEMBL296468, CHEMBL560895 (III, development); CHEMBL31354 (III, holdout). Handling decided 2026-12-17: report only.

## TDI proxy check

Recorded provenance does not establish that the TDI test equals the 750 blinded challenge structures (dataset card: a 750-compound blinded test and a 750-compound TDI test; equal counts are not identity; only recorded use of the blinded file as the TDI test structure source is session 014). The sealed TDI file and the TDI prediction file (carries labels) were not opened. Zero overlap with the blinded list (750 rows, 748 unique blocks) is a proxy check only.

## Prefit review document

`analysis/cyp_017_pgpsub_prefit_review_20261217.md` (sections 2 and 3 carry the cutoff procedure): SHA-256 `7e948086190d78fe5b3a18fcf7ecbc7a5c08a5d925226bd73939b9c92799b7af`. Superseded earlier version, which proposed 0.85 and 42: SHA-256 `053966eadb720f169266d0a73be075ad331316f1d5ad9d16e99e464b3700b027`. Hashes reported by the main conversation; this call did not open the document. Nothing was run, fitted or committed.

## Gate, smoke, timing and development race (2026-12-17)

Local CPU, interactive, no Slurm; host Miless-MacBook-Pro-10.local; one LightGBM thread, one torch thread; batch 256; LightGBM 4.7.0. Values reported by the main conversation; this call did not open the outputs.

| File | SHA-256 |
|---|---|
| `cyp/scripts/pgpsub_run.py` (adds train_auprc and train_auroc) | `4e1ddb80ffbd409e6eaa33f1e68d9f7bd6f486fee2578b6039fbfb8a33105fc9` |
| `cyp/scripts/pgpsub_data.py` (unchanged) | `7e61207a63a636191c4d03113af647a74bf21feac160246aeb7971672389d796` |
| `cyp/tests/test_pgpsub_pipeline.py` (31 tests pass) | `be8e0faad8064dc94bcb8aafd140d4430f9f3c40147763bf9b9b4fa7641e109d` |
| config (unchanged) | `40e01278d37f46ddb37507148cb18803dbaabdcd364ccd83bed6351fa8a2e032` |
| `analysis/cyp_017_pgpsub_race_20261217/pgpsub_race_member_metrics.csv` | `0ef3d8384e49515ab719fe7113ad2886452c8b839d77410b5d2d74e671ddc737` |
| `analysis/cyp_017_pgpsub_race_20261217/pgpsub_race_summary.json` | `2f5259d352d0eb8dddc23ef9ae24c463210e50ff7bed8b3dbd570f26f9998ce6` |
| `analysis/cyp_017_pgpsub_race_20261217/pgpsub_race_val_predictions.csv` | `2ea10fddb138aa229589ad2dc93b23138343deaebe2406e2e1c306ea46ab5f26` |

Superseded: tests `2cea1b4058edca591824668e467048b494e4fa956c690ca25f68124ca9dd0e06` (30 tests); `pgpsub_run.py` `c490834b718138492ef81016ed086dc61cd26296952f706ac248c5c99c29bca4`. Split inputs verified against the split `SHA256SUMS` before the run: structures_dev `4b53d01b...`, folds `1182de08...`.

Checks: gate `analysis/cyp_017_pgpsub_gate_20261217` (cell 0; 560 compared; max abs difference 9.19e-07, tolerance 1e-05); smoke `analysis/cyp_017_pgpsub_smoke_20261217` (9 metric rows, 1,467 prediction rows, finite probabilities in [0,1], labels equal the structure table, AUPRC defined); timing `analysis/cyp_017_pgpsub_timing_20261217` (7.93 s per member, 595.0 s extrapolated, 8.3 percent of 7,200 s). Race: 629 s wall, 617.5 s member time; 75 member reference gates within tolerance (max 1.20e-06); `holdout_file_loaded` false; 111,240 out-of-fold prediction rows = 9 arm labels x 824 x 15. Result tables are in the report, section 9.2.

## Development tradeoff table (2026-12-17)

Directory `analysis/cyp_017_pgpsub_tradeoff_20261217/`; values reported by the main conversation, outputs not opened by this call. The holdout was not loaded.

| File | SHA-256 |
|---|---|
| `pgpsub_tradeoff_table.csv` (824 rows) | `76f07d0a7a1b45c0bb854da0a321e2cea9e130a26799fdbbb87beaeddf771487` |
| `pgpsub_tradeoff_summary.json` | `f69218b3d44d6ac5f1ddd6b171ae12998572365a5739a46cd22fc005f7c672f8` |

Corrected 2026-12-17: the two hashes above were previously recorded swapped; the values were re-verified by shasum on 2026-12-17. No other value changed.

Inputs: race summary `2f5259d3...` and race validation predictions `2ea10fdd...` (full hashes in the race section). Rule result: cutoff 0.6590085246666668; 518 flagged (446 TP, 72 FP, 97 FN, 209 TN); precision 0.8610; recall 0.8214; FPR 0.2562; the 519-flag edge gives precision 0.8593. Neighbouring floors (recall, flagged): 0.85 -> 0.856 (547); 0.87 -> 0.779 (486); 0.88 -> 0.705 (435); 0.90 -> 0.654 (394). Prevalence re-weighted precision (report only): 0.445 at 0.2, 0.263 at 0.1, 0.144 at 0.05.

## Holdout scorer code and tests (2026-12-17; edit and synthetic tests only)

Values reported by the main conversation. As first reported, `pgpsub_run.py` `acc95c1a...` and tests `955bbad8...`; both are superseded by `bf4f0a50...` and `002cb377...` (full hashes in the code table); `pgpsub_data.py` unchanged `7e61207a...`; no shared scripts touched. 40 tests pass. New tests cover: the rule on the recorded tradeoff table (cutoff 0.6590085246666668, 518 flags, 446 TP, 72 FP, 97 FN, 209 TN); head refit equivalence with the original fit path; reload; stop on a perturbed saved prediction; stop on a drifted encoder state; stop on a tampered head file; member-set mismatch; mean-of-members scoring; identity-only holdout reading with hash check; exact metrics and reproducible bootstrap; evaluate pins and authorization; separate authorizations. Pre-run go/no-go readback (2026-12-17, read-only; nothing fitted or run): one gap in the approved `fit-heads` code was found and fixed within its approved scope. It did not require that a member's saved race predictions cover exactly the structures of that member's validation fold (a missing ID raised a raw key error; extra IDs were ignored). It now stops with a clear message if the sets differ, checked per member before any value comparison; the new hashes are in the code table. `tdi_arms.py` `92c4ea09faefcbd643c3b65aeca3d30584dc37a782ae47fd550e9f5e7358d27a` (unchanged; matches the race manifest); `pgpsub_data.py` unchanged. Read-only verifications: the rule re-derives cutoff 0.6590085246666668, 518 flags, 446 TP, 72 FP, 97 FN, 209 TN from the recorded tradeoff table (`76f07d0a...`) at floor 0.86 and minimum 42; race winner is C; `holdout_file_loaded` false; for all 75 members the saved arm C predictions cover exactly the validation-fold structure IDs; saved predictions carry at most 8 decimals; all 75 encoder checkpoint files exist locally and match the race record hashes. Values reported by the main conversation. `fit-heads` on real data has not been run and is not yet approved to run.

At the time of writing nothing had been executed on real data (`fit-heads` has since run; see the fit-heads section below); no holdout score exists. Pre-sealed review finding: the scorer was not pinned because the race's fitted heads were never saved.

## fit-heads run on development data (2026-12-17)

Values reported by the main conversation, from the manifest and its readback; this call did not open the outputs. Local CPU, host Miless-MacBook-Pro-10.local, no Slurm, one LightGBM thread, one torch thread, batch 256, LightGBM 4.7.0.

| Item | Value |
|---|---|
| `cyp/scripts/pgpsub_run.py` at the successful run | `527eb2a54cde4d11aa29504aa2216a64dbdacd9943cd2f728685b77296eab413` |
| `cyp/scripts/pgpsub_data.py` (unchanged) | `7e61207a63a636191c4d03113af647a74bf21feac160246aeb7971672389d796` |
| `tdi_arms.py` (unchanged) | `92c4ea09faefcbd643c3b65aeca3d30584dc37a782ae47fd550e9f5e7358d27a` |
| `analysis/cyp_017_pgpsub_heads_20261217/pgpsub_scorer_manifest.json` | `9fb1272b00757b5b708b27491eeb579c46e5763e44c70754d18ba52fa34b1e08` |
| Expected holdout file hash (manifest; file not opened) | `84d44d5e9773cbdd1af774c5457e5699d5552e929bd8595a4f83e27515b8e69a` |
| Heads | 75 files `analysis/cyp_017_pgpsub_heads_20261217/heads/head_cell_NNN.txt`; per-head hashes are in the manifest and all 75 equal them |

Failed attempts kept: `analysis/cyp_017_pgpsub_heads_20261217_failed_segfault1` and `analysis/cyp_017_pgpsub_heads_20261217_failed_segfault2` (exit 139 after the first head; one head file and `stdout_stderr.txt` each; no manifest). Cause: the OpenMP runtime conflict between a reloaded LightGBM head's default-thread predict and torch in the same process; synthetic probe confirmed default predict crashes and `num_threads=1` works. An earlier empty output directory of the same name (created by a pre-run argument check mistakenly started with the authorization flag) was removed with rmdir before the first attempt. The third attempt reran the approved run on code that differs by the one-thread predict line from the go/no-go reviewed version.

Checks: exit 0; 258 s wall (manifest 249.5 s); max absolute difference to saved race arm C out-of-fold predictions 4.9996e-09 against tolerance 1e-8 (the 8-decimal rounding bound is 5e-9), compared per member for all 75; structure IDs matched per member; reload check max difference 0.0; 75 reference gates within 1e-5 (max 1.20e-06); `holdout_file_loaded` false; cutoff 0.6590085246666668 re-derived at floor 0.86 and minimum 42 (518 flagged; 446 TP, 72 FP, 97 FN, 209 TN). The manifest records config, development split, dataset, original split, race and script hashes. 41 tests pass.

## Label-free holdout scoring (2026-12-17)

Values reported by the main conversation; this call did not open the outputs. Local CPU, host Miless-MacBook-Pro-10.local, no Slurm, one LightGBM thread, one torch thread, batch 256. Script `cyp/scripts/pgpsub_run.py` `527eb2a54cde4d11aa29504aa2216a64dbdacd9943cd2f728685b77296eab413` (unchanged). Scorer manifest `9fb1272b00757b5b708b27491eeb579c46e5763e44c70754d18ba52fa34b1e08`; holdout file pinned `84d44d5e9773cbdd1af774c5457e5699d5552e929bd8595a4f83e27515b8e69a` (verified by the scorer at run time against the manifest and the command).

Output directory `analysis/cyp_017_pgpsub_holdout_scores_20261217`:

| File | SHA-256 |
|---|---|
| `pgpsub_holdout_scores.csv` (209 structures; ik, compound_id, group, score, flagged, n_members; n_members 75 in every row) | `b8366a2fa22a04ab82370bcfb856c6922a2dc346bb4b14b1e4255a4eae4e37ca` |
| `pgpsub_holdout_member_scores.csv` (15,675 rows = 209 x 75) | `08ad135cf7726a1a72db2d9e942f40c1d39452918a657d352736558cac241958` |
| `pgpsub_holdout_score_summary.json` | `62640ef89e92250f40902bffa31b20e0435b2a476cd28c7dd7cb2c04d216a273` |

Attempts: first run segmentation fault (exit 139) after 13 s, OpenMP runtime, nothing written, empty output directory removed with rmdir; second run identical command and code with `OMP_NUM_THREADS=1`, exit 0, 193 s wall (184.7 s in manifest). The only difference was the environment variable, which is required for this process on this machine.

Checks: `holdout_labels_loaded` false; 75 reference gates within 1e-5 (max 1.20e-06); every stored flag equals (mean at or above 0.6590085246666668); mean scores 0.0412 to 0.9818; 138 of 209 flagged (flag count only); no label field in the score files. The holdout CSV was read with Python's csv reader, so the label column was read as text and dropped, never converted or used. No holdout performance is known.

## Single descriptive holdout evaluation (2026-12-17)

Values reported by the main conversation; this call did not open the outputs. Command: `evaluate`, local, `OMP_NUM_THREADS=1`, holdout-label authorization flag; exit 0. Inputs pinned by hash: scores `b8366a2fa22a04ab82370bcfb856c6922a2dc346bb4b14b1e4255a4eae4e37ca`, score summary `62640ef89e92250f40902bffa31b20e0435b2a476cd28c7dd7cb2c04d216a273`, holdout file `84d44d5e9773cbdd1af774c5457e5699d5552e929bd8595a4f83e27515b8e69a`; code `pgpsub_run.py` `527eb2a54cde4d11aa29504aa2216a64dbdacd9943cd2f728685b77296eab413`. Bootstrap (assistant's choice, not specified by the decision): 5,000 resamples, seed 20261217, whole scaffold groups (122) resampled with replacement, percentile 95 percent interval.

Output directory `analysis/cyp_017_pgpsub_holdout_eval_20261217`:

| File | SHA-256 |
|---|---|
| `pgpsub_holdout_evaluation.json` | `3c121cf55f44d79da75947a600cd1ce5bade136c84e54fb3ab357047ad37b565` |
| `pgpsub_holdout_joined.csv` (holdout labels joined to scores) | `bb0e8e4ad4651f94ee1a211a4941ee51abef43029b90a23af3ca546422e87ba0` |

Checks passed: score set equals the holdout set; stored flags equal score at or above 0.6590085246666668; `pass_fail` null. Results (one scoring; mean of 75 member scores): n 209, 127 substrates, prevalence 0.6077; flagged 138 (109 to 170); TP 111, FP 27, FN 16, TN 55; precision 0.8043 (0.717 to 0.881); recall 0.8740 (0.796 to 0.937); FPR 0.3293 (0.212 to 0.464); AUPRC 0.915; AUROC 0.873; prevalence-reweighted precision 0.399 at 0.2, 0.228 at 0.1, 0.123 at 0.05. Development at the same cutoff: precision 0.861, recall 0.821, FPR 0.256 (dev-tuned, selection-biased). The cutoff, floor and count were fixed before the evaluation and not changed by it. The holdout is now opened; it is not used to change the model, cutoff, floor or count.

## Member mapping

Source: local cell plans under `~/tripwire_models/run_root/trials/trial_121` (150 plans); 75 members (repetition at most 5, fold at most 5); seeds 20261101 to 20261103 per (repetition, fold). Cross-check: `analysis/herg_001_race_20261215/herg_race_summary.json`. All 75 `best.ckpt` re-hashed equal to the recorded `checkpoint_sha256`; 0 mismatches.

## Not audited or out of scope

PXR dose-response-curve file: not audited; the in-scope encoder members (updated-T121 screening stage; CYP1A2, CYP2C9, CYP2D6, CYP3A4 only; 11,357 molecules per enzyme) carry no recorded PXR training; PXR-004 checkpoints are separate and not in scope. ActFound ChEMBL32 corpus: out of scope, not pulled from CoreHPC (raw ChEMBL32 SQLite archive in the checkout, SHA-256 `8b00f349726e7cc0d84d25195c3bdf09f76089159a93eed58401932ad0cbdecd`, recorded in session 005, is not the corpus).

## Archive copies

`notes/archive/Tripwire_CYP_017_archive_20261217.md` and `notes/archive/Tripwire_CYP_017_supporting_archive_20261217.md`: copies of the live files as they stood before this restructuring, written without a shell; SHA-256 equality with the originals was not computed (no hash tool available to this call). The originals are untracked, so the repository history holds no earlier version.
