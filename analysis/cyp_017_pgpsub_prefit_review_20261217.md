# P-gp substrate head (D072, Tripwire-CYP-017): prefit review, 2026-12-17

Status: a review document, not a decision record. Nothing below was fitted, run through the encoder, scored or submitted. Branch tripwire-extension; nothing committed.

## 1. What is ready (edit, test, run: kept apart)

| Item | State | Evidence |
|---|---|---|
| Esposito pin (1,115 rows, CC BY-NC 4.0) | pinned, hashed | `cyp/data/esposito_pgp_substrate_si002_2026-12-17/` (CSV sha d575c9b3...fec478) |
| Cleaning | run on real data; counts match the expected values (25 collapsed, 2 conflict rows, 1,088 kept) | `analysis/cyp_017_pgpsub_split_evidence_20261217/cleaning_report.json` |
| Purge before split (protected tests, panel, headline candidates) | run on real data; 55 rows removed; 1,033 left (670 substrates, 363 non-substrates) | `purge_detail.csv`, `split_report.json` |
| Split (same splitter and seeds) | run on real data | dev 824 structures (543/281, prevalence 0.659); holdout 209 (127/82, prevalence 0.608) |
| Folds | 25 validation sets, 162-172 structures, 95-122 substrates, 45-72 non-substrates; both classes in every fold; smallest training fold 421/209 | `dev_fold_support.csv` |
| Code, config, tests | edited; 30 non-fitting tests pass (`sh scripts/run_tests.sh cyp/tests/test_pgpsub_pipeline.py`) | config 40e01278...2e032, data 7e61207a...d796, run c490834b...a4, tests 2cea1b40...0e06 |
| Member mapping | 75 members, checkpoint hashes re-verified against the recorded values (0 mismatches) | checked 2026-12-16 |
| Encoder gate, one-member smoke test, timing | NOT RUN. The gate, race and one-cell code paths have only been exercised by synthetic tests, never against the real encoder |

Risk this leaves: a bug on the real encoder path would show only at the first real run. That is why the gate, the one-cell smoke test and the timing cell run before the full race.

## 2. Open items that need an explicit decision entry

1. **Precision floor and minimum flag count**: OPEN. 0.85 and 42 are proposals only. They are chosen after the dev tradeoff table is reviewed (section 3). Nothing in this review authorizes a fit or clears any outstanding prefit check.
2. **CHEMBL634 (alfentanil)**: kept, label 1, ER_avg 1,100,000, orders of magnitude above any other ER. Options: keep as is (label rule is satisfied), remove it, or keep and exclude from reporting. Kept for now; it is one row among 1,033.
3. **Evidence-tier reading of the 38-drug list** (assistant interpretation): headline = a checked source states substrate status without hedging. Used only for the reference check and for reserving rows; no effect on training labels.
4. **TDI test equivalence**: unverified; zero overlap with the blinded list stays a proxy. The audit stays incomplete until confirmed.
5. **hERG external overlaps (8 compounds)**: decided report only.

## 3. Precision floor and minimum flag count: OPEN (decided after the dev tradeoff table)

Status: neither value is set. The earlier proposal of floor 0.85 and minimum flag count 42 stays a proposal only and binds nothing. Nothing in this section authorizes a fit, a race, or the clearing of any outstanding prefit check.

Procedure (not yet authorized to run):
1. A race is separately approved first. Its approval is not given by this review.
2. After that race, the winning arm's saved out-of-fold development predictions are used to build a tradeoff table: for each distinct score cutoff, the exact cutoff value, the number of distinct structures flagged, precision, recall and false-positive rate (pooled development scores, as in the hERG threshold table of D070).
3. The floor and the minimum flag count are then chosen by the decision-maker after seeing that table, and recorded as dev-tuned choices, as for hERG, not preregistered.
4. The cutoff is the one that maximizes development recall while meeting both constraints. If none qualifies, the head stays research-only.
5. The 209-structure holdout (206 compounds) stays sealed until the model and cutoff are locked and holdout scoring is separately approved. It is not used to choose the floor, the count or the cutoff.

Gap in the code: `cyp/scripts/pgpsub_run.py` has no threshold or table mode by design (a test asserts this). Writing a table-only mode, and its tests, needs a separate approval. It is not written.

Facts that bear on the later choice (structure counts only; no model result exists):
- Development prevalence is 0.659 (543 of 824), so flagging everything gives precision 0.659 and recall 1. A floor must sit well above 0.659 to mean anything.
- Precision depends on prevalence. The deposit is a curated literature set; victim-drug prevalence in real use is unknown and probably lower. hERG test III showed a floor not transferring at low prevalence (precision 0.145 at prevalence 0.046). Report-only adjusted precision at assumed prevalences (for example 0.2, 0.1, 0.05) should accompany any flag line, as for hERG.
- The hERG count of 500 is 5.04 percent of its 9,914 development structures. A count of 500 is impossible here (824 development structures). Scaling that proportion gives 42; 10 percent of the 543 development substrates gives 55. Pooled development scores come from 15 held-out predictions per structure, so a count this small rests on a few dozen compounds and its cutoff will be noisy.
- Dev-tuned choices carry selection bias: the race winner is the best of four arms and, for arm A, of an l2 grid, and the floor and count are then chosen from the same development table. The development numbers are not unbiased estimates.

The D068 cutoff rule is reused as written; no new method is introduced.

## 4. Prepared commands (not run). Machine: this Mac, CPU, interactive, no Slurm. Directory: `/Users/mileshuang/Desktop/tripwire-project`.

Run in one shell so the variables persist. The block only defines variables and checks hashes; it starts nothing.

```sh
cd /Users/mileshuang/Desktop/tripwire-project
RUN="uv run --frozen python -I"
CFG=cyp/artifacts/d072_pgpsub/pgpsub_config_v1.json
CFG_SHA=40e01278d37f46ddb37507148cb18803dbaabdcd364ccd83bed6351fa8a2e032
SPL=analysis/cyp_017_pgpsub_split_evidence_20261217
POOL=cyp/data/cyp-challenge-TRAIN_inhibition.csv
sum_of() { awk -v f="$2" '$2==f{print $1}' "$1/SHA256SUMS"; }
test "$(shasum -a 256 $CFG | awk '{print $1}')" = "$CFG_SHA" && echo config-hash-ok
(cd $SPL && shasum -a 256 -c SHA256SUMS)
test "$(sum_of $SPL structures_dev.csv)" = 4b53d01b0e64fdd6d1f9ecaae44fc83b4ea3645040d62b3af598994390763d30 && echo dev-hash-ok
test "$(sum_of $SPL dev_fold_assignments.csv)" = 1182de0870bb2aaab2dadda68c112648358aff7023d6549bf2f52f88343d3a6e && echo folds-hash-ok
```

The shared arguments below are the ones `cyp/scripts/pgp_v2_stage1.sh` uses for the same encoder; every path was confirmed to exist on 2026-12-17.

```sh
COMMON="--config $CFG --config-sha256 $CFG_SHA --pgpsub-split-dir $SPL \
  --structures-dev-sha256 $(sum_of $SPL structures_dev.csv) --folds-sha256 $(sum_of $SPL dev_fold_assignments.csv) \
  --split-manifest-root cyp/artifacts/cyp_007/split_manifests --run-root $HOME/tripwire_models/run_root \
  --trial-index 121 --dataset $POOL \
  --dataset-sha256 b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278 \
  --original-split cyp/artifacts/cyp_baseline/molecule_split_assignments.csv \
  --original-split-sha256 4cea719334a0836e4b9c0d50dd093872d472142b33337eb98362f95aa10c1902 \
  --reference-dir t121_valinf_full_20261118/full_cells_000_149 \
  --executor-source-dir qualification/t121_executor_source_20261117 \
  --executor-source-sha256 625a64fae191573b5a860cdba9a6ae9456d17bc6cd5b0337cc0b7cff1df1a00b \
  --cells 0-149 --reference-tolerance 1e-5 --batch-size 256 --lgbm-threads 1 --torch-threads 1 \
  --accelerator cpu --authorize-inference"
```

Step 1, encoder gate on cell 0 (stops if the reference gate or the state hash fails; no fitting):

```sh
$RUN cyp/scripts/pgpsub_run.py gate $COMMON --cell 0 --out-dir analysis/cyp_017_pgpsub_gate_20261217
```

Step 2, one-member smoke test (fits all arms for cell 0 and reads the outputs back; stops on any failed check):

```sh
$RUN cyp/scripts/pgpsub_run.py race $COMMON --smoke-cell 0 --out-dir analysis/cyp_017_pgpsub_smoke_20261217
```

Step 3, interactive timing of one member, extrapolated times 75 against a requested wall of 7,200 s (the wall the hERG race was checked against; set it to the wall you intend to request):

```sh
$RUN cyp/scripts/pgpsub_run.py race $COMMON --timing-only-cell 0 --requested-wall-seconds 7200 --out-dir analysis/cyp_017_pgpsub_timing_20261217
```

Stopping conditions: any non-zero exit; a reference gate difference above 1e-5; a state-hash change; a hash mismatch in the first block. Step 4 (the 75-member race, same arguments without the one-cell flags and with its own output directory) is not prepared for running. It needs steps 1 to 3 to pass and its own separate approval; the floor and count are not needed for it, because they are chosen after its output (section 3). The hERG race of 75 members on a larger table took 3,810.7 s locally on CPU with no Slurm; no figure for this table exists until step 3 is measured.

## 5. Not done, by instruction

No model inference, fitting, cutoff, job submission, sealed scoring, report wiring, commit or merge. No split change. The holdout is not accessed. No sealed or TDI label was opened. The PXR dose-response file and the ActFound corpus are out of scope.
