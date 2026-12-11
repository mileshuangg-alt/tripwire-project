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

Choosing two drugs opens a panel for each. The card data comes from saved, hash-pinned files (the panel report, the panel heads table and the route-2 unbound Cmax table); live model inference only gates the animation. A missing or changed input fails closed with an error, never a fallback.

**One flag per drug panel, perpetrator direction only.** Each panel states what that drug does to the other drug, naming both drugs. The wording follows frozen sentence structures:

- Inhibition: "{Strongly/Moderately} raises {victim}'s exposure by inhibiting CYP3A4-mediated metabolism. The effect scales with {perpetrator} concentration and reverses as {perpetrator} clears."
- Time-dependent inhibition: the same structure with "irreversibly inactivating CYP3A4".
- Induction: "{Strongly} lowers {victim}'s exposure by activating PXR and upregulating CYP3A4 expression. The effect develops over several days after {perpetrator} is started and outlasts {perpetrator} for one to two weeks after it is stopped."
- Rifampin as the victim of any perpetrator reads "No meaningful effect on rifampin expected: rifampin is cleared by deacetylation, not CYP3A4." and shows no number.

There is no composite verdict line and no center verdict box; the center shows only the pair title. Flags and the detail tab use the heads and the static equations directly, not the older INHIBITOR / INDUCER / MIXED / SILENT labels.

**Routing and inhibition.** A drug whose 3A4 time-dependent inhibition (TDI) probability is at least 0.40 (D040) gets the TDI card (HIGH RISK) and that card is its flag. Other drugs get an exposure-multiple tier from the static equation at a fixed 1 µM: reversible leg 1/(1 + [I]/Ki), Ki = IC50/2, and 1/(fm·pathway + (1 − fm)). fm values are unfrozen except rifampin (not cleared by CYP3A4), so a pair with an unfrozen victim fm is shown as an upper bound, labelled "Model bound (not expected exposure)" in the detail tab. The exposure-multiple tier boundaries are proposals, not frozen.

**Induction (route 2, D044, D045).** Induction is scored as a relative induction score (RIS) at each drug's frozen unbound Cmax: response = (2^Emax − 1)·[I]/(EC50 + [I]) from the PXR-005 heads (D041, D042), with [I] the frozen unbound Cmax in µM (parent molecular weight, never salt), expressed as a percentage of rifampin's response (rifampin = 100%). The strong tier is anchored to the FDA-classified strong index inducers: the edge is the lowest score among rifampin, carbamazepine and phenytoin (currently phenytoin, about 11.8%), computed and never set from the panel. At or above the edge is a strong flag; below it there is no induction flag. There are no moderate or weak tiers until route 1 calibration, which is wired but disabled.

**Detail tab.** Each panel has a clickable "Concentration-dependent detail" tab holding the five potency predictions, 3A4 TDI probability, PXR pEC50 and Emax, the 2D6 TDI annotation (confidence is not high), unbound Cmax, induction response, the induction score for every drug with the strong edge, and the head table and notes.

**FDA label reference and standing test.** The FDA CYP3A inhibitor and inducer classes for the 15 panel drugs are frozen as a hash-pinned reference table (D046, `analysis/gui_fda_cyp3a_classes_20261211/`; FDA examples page current as of 05/29/2026 and index tables as of 06/05/2023; the fluvoxamine weak-versus-moderate conflict is recorded unresolved). A standing test, `gui_backend/tests/test_fda_label_comparison.py` (D047), pins the card-versus-label outcomes: four inhibitor misses (clarithromycin, erythromycin, fluconazole, fluvoxamine), two under-tiers (itraconazole and ritonavir, FDA strong, cards MODERATE), one over-tier (verapamil), and two HIGH RISK flags for drugs FDA lists only for CYP2D6 (paroxetine, mirabegron). The three strong inducers are flagged and the other twelve are not, which is circular for the three drugs that define the edge. The comparison is descriptive, not validation.

Known limitation: inhibition flags run at a fixed concentration with fm=1 and uncalibrated tiers, so they under-call and miss several FDA-listed CYP3A inhibitors; a label-anchored freeze cycle is planned.

Models behind the heads: the 150-member updated-T121 ensemble mean for CYP potency, the five-seed PXR multitask Chemprop ensemble for PXR potency, and the PXR-005 two-head pEC50 and Emax arm. The page's model load has not been run end to end.

## CYP inhibition (lead arm)

Direct-inhibition pIC50 regression across CYP3A4, CYP2C9, CYP2D6 and CYP1A2 on the OpenADMET CYP data (4,905 training compounds, sparse across isoforms). Primary metric: **MA-ST-RAE**, the macro-averaged soft-threshold relative absolute error. Lower is better.

The official OpenADMET CYP blind-challenge deadline passed without a submission. Predictions from the frozen T121 ensemble for the 750-compound blind set were generated and frozen before the labels were released. At the last record, the labels were unreleased and no blind scoring had occurred.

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

## Open items

- The ActFound comparison is not final, and the located `C0_COMPARISON.json` has not been accepted as satisfying D013 Amendment 4 item 6.
- The frozen blind predictions have not been scored, because the labels are unreleased.
- PXR official-test evaluation and retraining on train plus validation are unauthorized.
- Holdout MAE is below validation MAE for every PXR system; the cause is uninvestigated.

## Evaluation

- **CYP:** MA-ST-RAE (official challenge metric), reported per isoform and macro-averaged across the four endpoints. The baseline report also lists MAE, R², Spearman ρ and Kendall τ.
- **PXR:** MAE as the primary metric, with Spearman ρ; RMSE for the classical baselines.

## Provenance

Scientific decisions are recorded in `notes/Decisions.md` (D001 to D035). Run logs and the project log are in `notes/`.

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
