# Tripwire

Two-arm drug-drug interaction (DDI) liability characterization and re-ranking module: CYP inhibition and PXR induction. Built for the OpenADMET blind challenges and Stanford CS230.

A compound that induces PXR can increase clearance of co-administered drugs; one that inhibits CYPs can decrease it. Both can contribute to DDI liability. Tripwire characterizes both arms so a candidate's DDI profile can be assessed before it becomes a clinical surprise.

Where this README and a decision record disagree, `notes/Decisions.md` governs.

## Run the GUI

The GUI is a local demo: a 15-drug medicine cabinet that shows, for a chosen pair of drugs, the interaction flag each drug raises against the other. It is a research demo, not a clinical risk rating.

Requirements: macOS on Apple Silicon or Linux on x86_64. uv installs Python 3.12 itself.

Run everything from the repository root.

1. Install [uv](https://docs.astral.sh/uv/).

2. On macOS only, install the OpenMP library that LightGBM needs:

   ```bash
   brew install libomp
   ```

3. Create the environment from the lock file:

   ```bash
   uv sync --frozen
   ```

4. Put the model files in place. They are not in git. `docs/data_and_models.md` lists them, with sizes and SHA-256 hashes, and explains how to unpack and link them. The model folder is `$TRIPWIRE_MODELS`, or `~/tripwire_models` if that variable is unset. Then check:

   ```bash
   uv run --frozen python scripts/check_artifacts.py
   ```

   The check should end with `0 problem(s)`. If it names a missing or changed file, get the original file; the scripts do not rebuild model files.

5. Start the server:

   ```bash
   uv run --frozen python -I gui_backend/server.py --port 8765
   ```

   It binds to `127.0.0.1` only and prints `serving on http://127.0.0.1:8765`. Models are not loaded at start.

6. Open <http://127.0.0.1:8765> in a browser.
   1. On the title card, press **Load models**. Loading the 150 CYP potency models and the PXR and screening models takes several minutes, and the progress bar shows it.
   2. When loading finishes, the medicine cabinet opens. Click two pill bottles to select two drugs (click a selected bottle to put it back, or press **Clear selection**).
   3. Press **Predict** and wait while the page runs the models.
   4. When the page says the results are ready, click the liver to see each drug's predicted interaction profile. Use **Back to body** and **New prediction** to return.

7. Press Ctrl-C in the terminal to stop the server.

Useful checks and options:

- `http://127.0.0.1:8765/api/health` shows load progress and which model group, if any, failed its load checks.
- If a model group fails its checks, predictions return an error with the reason. There is no mock or cached fallback.
- One prediction runs at a time; a second request while one is running is refused.
- Use `--port` to change the port. Set `TRIPWIRE_MODELS` to use a model folder somewhere else.

## What the GUI shows

Choosing two drugs from the cabinet opens a panel for each, with one composite verdict line in the center header. That line is the only place the victim-side reading appears, and it follows the two perpetrator directions: the same direction on both drugs gives one combined verdict ("Mutual CYP3A4 inhibition: each drug raises the other's exposure."), opposing directions give a two-clause verdict, one active direction gives a one-way verdict, and no direction reads "NO INTERACTION PREDICTED". Each panel has one flag: what that drug does to the other drug's exposure, with the strength (Strongly, Moderately or Weakly) and the mechanism. Rifampin as the other drug reads "no meaningful effect", because rifampin is cleared by deacetylation, not CYP3A4. Below the flag, a clickable detail tab shows the numbers behind it: the five potency predictions, 3A4 and 2D6 TDI probability, PXR pEC50 and Emax, unbound Cmax, the induction response and score for every drug (with the strong edge), the exposure multiple, and the head table.

### Where the data comes from

Card values come from saved, hash-pinned files, and a missing or changed file stops the GUI with an error (no fallback). Live model inference only gates the animation.

- **CYP potency (pIC50) and PXR potency:** the saved 15-drug panel run of 2026-11-28 (`analysis/gui_panel_predictions_20261128/`): the 150-member updated-T121 ensemble mean for CYP and the five-seed PXR multitask Chemprop ensemble for PXR.
- **TDI probability and PXR-005 pEC50 / Emax:** `analysis/gui_panel_heads_20261210/panel_heads.csv`: 3A4 and 2D6 TDI probability from the persisted 150-member TDI heads, and pEC50 and Emax from the PXR-005 two-head arm.
- **Unbound Cmax:** `analysis/gui_route2_pk_inputs_20261211/`, built from the frozen file `tripwire-route-2-pk-and-fda-tables.md` (total Cmax and fraction unbound per drug; ranged values taken as the geometric mean; µM = µg/mL × 1000 / parent molecular weight, never the salt).
- **FDA label classes:** `analysis/gui_fda_cyp3a_classes_20261211/`, the FDA CYP3A inhibitor and inducer classes for the 15 drugs (examples page current as of 05/29/2026, index tables as of 06/05/2023). Used only for comparison, never as an input to a score.

### How a drug gets its flag

1. **TDI route-out.** If the 3A4 TDI probability is at or above 0.40, the drug gets the HIGH RISK time-dependent-inhibition card and that is its flag. Time-dependent inhibition cannot be sized without kinact and KI, so no exposure multiple is given for it.
2. **Inhibition.** Otherwise the reversible inhibition leg is 1 / (1 + [I]/Ki), with IC50 (µM) = 10^(6 − pIC50), Ki = IC50 / 2 (Cheng-Prusoff with [S] = Km) and [I] fixed at 1 µM.
3. **Induction.** The induction response is (2^Emax − 1) · [I] / (EC50 + [I]), with Emax the PXR-005 log2 fold change, EC50 (µM) = 10^(6 − pEC50), and [I] the drug's own unbound Cmax. The score is that response as a percentage of rifampin's (rifampin = 100%).
4. **Victim exposure multiple.** exposure multiple = 1 / (fm · pathway + (1 − fm)), where pathway is the inhibition leg and fm is the victim's CYP3A4 fraction metabolized. Only rifampin's fm is frozen (about zero); the other fm values are not, so a multiple for another victim is shown as a model bound (an upper bound), not an expected exposure.

### Why these cutoffs and labels

- **TDI cutoff 0.40.** Chosen on a literature reference set of 63 compounds (47 core; 38 core rows remain after removing SMILES overlap with the TDI, inhibition and qHTS training data). At 0.40, 14 of 22 literature TDI compounds fire and 0 of 16 literature non-TDI compounds do; the earlier working cutoff of 0.80 fired on none (the highest score was verapamil at 0.698). The highest non-TDI score is 0.398 (iptacopan), so 0.40 sits just 0.002 above it. The cutoff was picked on this same set, so it is not independently validated. It misses known time-dependent inhibitors such as clarithromycin and erythromycin.
- **Exposure tiers (frozen working values).** HIGH at 5x or more (or 0.2x or less), MODERATE at 2x or more (or 0.5x or less), LOW between those and the no-effect band, and "no meaningful DDI" from 0.8x to 1.25x. The 1.25x, 2x and 5x edges and their reciprocals follow the fold-change convention FDA uses to classify CYP inhibitors. They are frozen as written but not calibrated against clinical data.
- **Induction at unbound Cmax.** An earlier fixed 1 µM ranking put carbamazepine and phenytoin below drugs that are not inducers, so induction uses each drug's own free exposure. The 2^Emax conversion is used because Emax is a log2 fold change.
- **Strong induction tier.** The edge is the lowest score among the three FDA-classified strong CYP3A index inducers, rifampin, carbamazepine and phenytoin (currently phenytoin, about 11.8%). It is computed from those drugs and never set from the panel. At or above the edge is a strong flag; below it there is no induction flag. There are no moderate or weak induction tiers until a calibration against clinical AUC changes exists.
- **Labels.** The flag is built from the heads and the equations above, not from the older INHIBITOR / INDUCER / MIXED / SILENT profile.

### Agreement with FDA labels

A standing test, `gui_backend/tests/test_fda_label_comparison.py`, compares each drug's card with the frozen FDA CYP3A classes and pins the outcome. The cards miss four FDA-listed inhibitors (clarithromycin, erythromycin, fluconazole, fluvoxamine), under-tier two (itraconazole and ritonavir are FDA strong, the cards say MODERATE), and over-tier one (verapamil is FDA moderate, the card says HIGH RISK). Paroxetine and mirabegron get HIGH RISK although FDA lists them only for CYP2D6. The three strong inducers are flagged and the other twelve drugs are not, which is circular for the three drugs that define the edge. The comparison is descriptive, not validation. Fluvoxamine's FDA class is recorded as weak, with a conflict between FDA's two pages noted unresolved.

Known limitation: inhibition flags run at a fixed concentration with fm=1 and uncalibrated tiers, so they under-call and miss several FDA-listed CYP3A inhibitors; a label-anchored freeze cycle is planned.

## CYP inhibition (lead arm)

Direct-inhibition pIC50 regression across CYP3A4, CYP2C9, CYP2D6 and CYP1A2 on the OpenADMET CYP data (4,905 training compounds, sparse across isoforms). Primary metric: **MA-ST-RAE**, the macro-averaged soft-threshold relative absolute error. Lower is better.

The official OpenADMET CYP blind-challenge deadline passed without a submission. Predictions from the frozen T121 ensemble for the 750-compound blind set were generated and frozen before OpenADMET released the test labels on 2026-11-04. The released labels are preserved in the repository. Any evaluation against them is a post-deadline blind evaluation, not an official challenge result, and no challenge score is reported here.

Macro ST-RAE:

| Model | Evaluation set | Macro ST-RAE |
|---|---|---|
| ECFP4 + LightGBM, one regressor per isoform | Held-out test (70/15/15 analog-cluster split) | 0.838997 |
| Stock masked-multitask Chemprop | Held-out test | 0.705435 |
| Stock masked-multitask Chemprop | O150 development matrix | 0.718103 |
| T121 (best of 128 Chemprop configurations) | O150 development matrix | 0.701213 |
| Updated T121 (mean of three screening seeds) | O150 development matrix | 0.671693 |

O150 is the development matrix of 150 cells: 50 clustered cross-validation folds × 3 seeds. Held-out-test and O150 figures are not directly comparable.

The three screening seeds of updated T121 score 0.676954, 0.668499 and 0.669626 on O150; 0.671693 is their mean.

The selected model is **updated T121**: the T121 Chemprop configuration in a two-stage pipeline that trains on screening data before the pIC50 stage. Its 150-checkpoint ensemble mean supplies the CYP potency values.

Alternatives tested against updated T121 on the O150 matrix, none adopted. The comparisons use different baselines, so each row names its own:

| Alternative | Macro ST-RAE | Updated T121 baseline in that comparison |
|---|---|---|
| Pretrained CheMeleon encoder | 0.703396 (mean of three seeds) | 0.671693 (mean of three seeds) |
| Added molecule-level descriptors | Not favoured; mean paired difference +0.0115 | Three seeds, paired per seed |
| ActFound-CYP | 0.851334; worse in every partition; comparison not final | 0.676954 (first seed only) |
| Q3-cutoff prediction penalty | 0.689167 | 0.676954 (first seed only) |
| Response-rank prediction penalty | 0.672844; fails the adoption rule | 0.676954 (first seed only) |
| Two-sided prediction penalty | 0.669120; fails the tail-error clauses | 0.676954 (first seed only) |
| Huber prediction penalty | 0.669652; fails the tail-error clauses | 0.676954 (first seed only) |
| Mirrored band penalty | 0.679699; fails all four adoption clauses | 0.676954 (first seed only) |

The penalty arms and ActFound-CYP were run against the first screening seed only, so they are compared with that seed's score, not the three-seed mean.

### qHTS pretraining (exploratory, not adopted)

Pretraining the Chemprop encoder on the public NCGC qHTS CYP inhibition panel (PubChem AIDs 410, 883, 884, 891) before fine-tuning was tested on the same O150 matrix, paired cell by cell with the frozen baselines. Results are descriptive; no interval was computed and the internal test and challenge sets were not scored.

| Arm | Macro ST-RAE | Paired difference from its frozen baseline |
|---|---|---|
| Updated T121 + qHTS, three screening replicates | 0.67003, 0.67452, 0.67131 | -0.00692, +0.00602, +0.00168 (mean +0.00026; the sign is not stable) |
| Stock Chemprop (C0) + qHTS | 0.70627 | -0.01183 against C0 at 0.718103 (113 of 150 cells improved; single run) |
| C0 + qHTS with a censored (Tobit) loss | 0.70293 | -0.01518 against C0; -0.00334 against the standard qHTS arm, within run-to-run variation |
| Updated T121 + qHTS with the Tobit loss, three replicates | 0.67556 (mean) | +0.00361 against the standard qHTS arm on updated T121; not better |

Pretraining helps the stock model a little and does not clearly help updated T121, so updated T121 without qHTS pretraining stays the selected model.

### Time-dependent inhibition (TDI) head

An additive classification head on the frozen updated-T121 encoder predicts time-dependent inhibition for CYP3A4 and CYP2D6; the direct-inhibition output is untouched. Labels are the paired single 30-minute preincubation endpoints in the OpenADMET TDI training file (CYP3A4: 2,334 paired rows, 764 positive; CYP2D6: 1,493 paired rows, 324 positive). The 513 PXR challenge structures were removed from head training (CYP3A4 falls to 1,822 rows, 608 positive). The CYP3A4 head is LightGBM on the frozen embeddings and the CYP2D6 head is a logistic regression (L2 = 100); each is a 150-member ensemble mean. The test file was scored once:

| Isoform | Test compounds | Positives | Ensemble AUPRC | Ensemble AUROC |
|---|---|---|---|---|
| CYP3A4 | 747 | 232 (31.1%) | 0.6673 | 0.8306 |
| CYP2D6 | 741 | 44 (5.9%) | 0.0856 | 0.5695 |

CYP3A4 is usable. CYP2D6 is close to chance (AUPRC about 1.4 times the test prevalence), so the GUI does not route on it and shows it only as an annotation that confidence is not high. The CYP3A4 head supplies the GUI's time-dependent-inhibition route-out.

## PXR induction

pEC50 regression on OpenADMET PXR dose-response data (4,139 training molecules), with a predeclared Bemis-Murcko scaffold holdout: 2,897 train, 621 validation and 621 holdout molecules, seed 20261115. The evidence is internal and retrospective; the official PXR test set has not been used.

The neural model is a multitask Chemprop with one pEC50 head and three auxiliary log2 fold-change heads. Holdout results for five-seed train-only ensembles, each read once:

| System | MAE | Spearman | RMSE |
|---|---|---|---|
| Multitask Chemprop (primary) | 0.48427 | 0.73567 | 0.67936 |
| Chemprop, auxiliary heads off | 0.48469 | 0.73675 | 0.68374 |
| ECFP4 + LightGBM | 0.54461 | 0.72780 | 0.71982 |
| ECFP4 + random forest | 0.61269 | 0.68224 | 0.80864 |

A constant training-mean predictor has holdout MAE 0.92372. The comparison is descriptive: no numerical bar or statistical test was defined. The auxiliary heads are not distinguishable from the auxiliary-off ablation. A sequential-pretraining pilot was evaluated on validation only and supports no conclusion beyond its numbers.

### Two-head pEC50 and Emax arm (PXR-005)

A second PXR arm predicts both pEC50 and Emax (log2 fold change versus baseline) as two heads on the CheMeleon direct arm, trained on all 4,139 labelled challenge training molecules for the final models. Model selection used only the predeclared scaffold split's train (2,897) and validation (621) molecules; the holdout and the 513 blinded test labels were not used. Validation of the three-seed select models:

| Target | Seed-mean ensemble MAE | RMSE | Spearman | Constant-predictor MAE |
|---|---|---|---|---|
| pEC50 | 0.5173 | 0.7153 | 0.7422 | 0.9218 |
| Emax (log2 fold change) | 0.4220 | 0.5663 | 0.4898 | 0.5246 |

These are descriptive and internal. The final refits (three seeds, 21 epochs each, the rounded median of the selected best epochs) have no held-out score. Predictions for the 513 blinded test structures exist and are not scored. The GUI takes its PXR pEC50 and Emax from these final checkpoints, and Emax is converted to a fold change as 2^Emax.

## Evaluation

- **CYP:** MA-ST-RAE (official challenge metric), reported per isoform and macro-averaged across the four endpoints. The baseline report also lists MAE, R², Spearman ρ and Kendall τ.
- **PXR:** MAE as the primary metric, with Spearman ρ; RMSE for the classical baselines. The two-head arm reports MAE, RMSE and Spearman ρ per target.
- **TDI:** AUPRC (primary) and AUROC per isoform.

## Provenance

Scientific decisions are recorded in `notes/Decisions.md` (D001 to D050). Run logs and the project log are in `notes/`.

Frozen configurations, search trial tables, split assignments and evaluation artifacts are committed, so the Git history is part of the audit trail. Upstream challenge reference code is in `references/cyp_upstream/`. Dataset revisions and hashes are recorded in the run logs.

## Layout

    cyp/            CYP arm: scripts/, data/, artifacts/, tests/
    pxr/            PXR arm: scripts/, data/, artifacts/, tests/
    gui/            GUI page and assets
    gui_backend/    Local GUI server, model workers and report code
    scripts/        Artifact check and model-folder link scripts
    configs/        Model file manifest (model_artifacts.json)
    docs/           Data and model file guide; transfer records
    notes/          Decision records, project log and run logs
    analysis/       Analysis outputs, including the saved 15-drug GUI panel run
    artifacts/, qualification/, d021_launch/, d022_launch/
                    Closure, qualification and launch evidence (frozen)
    references/     Upstream CYP challenge reference code
    external/       Upstream ActFound source; not tracked by git

Treat the data, artifact, analysis and qualification folders as frozen evidence.
