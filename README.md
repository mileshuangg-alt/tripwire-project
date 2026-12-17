# Tripwire

Tripwire is a structure-only drug-drug interaction (DDI) flagger. Give it two drugs and it predicts, for each drug, what it may do to the other's exposure through CYP inhibition (reversible and time-dependent), PXR induction and P-glycoprotein, and it adds a possible-liability note when a predicted exposure increase falls on a predicted hERG blocker. It started as a two-arm system for the OpenADMET blind challenges (CYP inhibition and PXR induction) and was extended with further heads (P-gp inhibition and substrate, hERG, CYP substrate, plasma protein binding) at the recommendation of Dr. Chun. It is a research demo, not a clinical risk rating.

Contents: [1. The gap](#1-the-gap) · [2. Approach at a glance](#2-approach-at-a-glance) · [3. Technical description](#3-technical-description) · [4. Run and use Tripwire](#4-run-and-use-tripwire) · [5. What the GUI shows](#5-what-the-gui-shows) · [Results by arm](#results-by-arm) · [Provenance and layout](#provenance)

## 1. The gap

A drug is rarely taken alone, and a candidate molecule can change how much of a co-administered drug reaches the blood. Three families of mechanism matter most:

- **Inhibition** of drug-metabolizing CYP enzymes, reversible or time-dependent, raises a co-administered drug's exposure.
- **Induction** through the nuclear receptor PXR upregulates CYP3A4 and lowers exposure.
- **Transporter effects**, notably P-glycoprotein (P-gp) efflux in the gut, change how much of an oral dose is absorbed.

Raised exposure matters most when the affected drug has its own safety liability, for example blocking the hERG potassium channel, which can prolong the QT interval.

These effects are normally characterized with in vitro assays and clinical studies, which are slow and costly and are run late, on compounds that already exist. A medicinal chemist choosing between candidate structures has, at that stage, only the structure. Public data cover each mechanism separately and unevenly (sparse multi-isoform CYP data, a PXR dose-response set, small transporter sets), and the standard static DDI equations need potency inputs that do not exist before the assays are run.

**What Tripwire addresses.** It tests whether public data and frozen, structure-only models can reproduce the first-pass DDI screen in one place: predicted CYP, time-dependent inhibition, induction, P-gp and hERG signals for a pair of drugs, translated through static equations and fold-change conventions drawn from the FDA in vitro guidance, with every threshold fixed in advance and every limitation shown. It is a triage aid for a hypothesis ("this pair deserves an assay"), not a substitute for the assay. Section 3.8 and the FDA-label comparison in section 5 state where it under-calls.

## 2. Approach at a glance

![Figure 1. Tripwire framework for drug-drug interaction characterization: drug-pair input and molecular inference, mechanistic DDI characterization with the static equations, and the directional pair report with report-only flags.](docs/figures/fig1_framework.webp)

1. **Predict mechanisms from structure.** A Chemprop message-passing encoder (updated T121, a 150-checkpoint ensemble) predicts CYP pIC50 for four isoforms. Lightweight classification heads on its frozen 600-dimensional embedding predict time-dependent inhibition, P-gp inhibition, P-gp substrate status and hERG blockade. A separate CheMeleon-based arm predicts PXR pEC50 and Emax.
2. **Translate with static equations.** A backend layer converts the predictions into an exposure estimate with the reversible-inhibition equation, a time-dependent-inhibition route and an induction score, then into one flag per drug and a composite pair verdict.
3. **Annotate, never override.** P-gp and hERG results appear as boxed notes under the flag. They carry no number and change no estimate, badge or verdict. A result that is missing is shown as unavailable, never as negative.
4. **Freeze first, score once.** Every head and cutoff is fixed on development data only, with scaffold-grouped splits, before a sealed partition is scored once. Saved outputs are hash-pinned and the GUI refuses to run on a changed file.

## 3. Technical description

![Figure 2. Trained model architectures: (A) updated T121 CYP inhibition, (B) PXR-005 PXR activation, (C) time-dependent inhibition heads, (D) additional LightGBM heads.](docs/figures/fig2_architectures.webp)

### 3.1 Data

| Arm | Source | Size used |
|---|---|---|
| CYP inhibition | OpenADMET CYP challenge training set | 4,905 compounds, sparse over CYP3A4, CYP2C9, CYP2D6, CYP1A2 |
| Time-dependent inhibition | OpenADMET TDI training file, paired 30-minute preincubation endpoint | CYP3A4 2,334 and CYP2D6 1,493 paired rows (before the PXR-structure purge) |
| PXR induction | OpenADMET PXR release (pinned revision) | 4,139 training molecules |
| P-gp inhibition | TDC Pgp_Broccatelli | 1,212 structures |
| P-gp substrate | Esposito et al. 2020 (J Chem Inf Model 60:4730), CC BY-NC 4.0 | 1,088 structures after hygiene (703 substrates) |
| hERG | Karim et al. hERG set, Harvard Dataverse doi:10.7910/DVN/VPZUHM v2.0 | 13,445 rows (12,620 in the training block) |
| CYP substrate, PPB | TDC / Ni et al. 2025; TDC PPBR_AstraZeneca | built and frozen, not wired into the GUI |

Each pinned file has its hash recorded under `cyp/data/` or `pxr/data/`. Structures that overlap a protected test set are purged before splitting; overlap with the 15-drug demo panel is reported, not hidden (section 3.7).

### 3.2 Encoder

The CYP encoder is **updated T121**, the best of 128 Chemprop configurations: a directed message-passing network (BondMessagePassing with norm aggregation) trained in two stages, first on screening data and then on multitask masked pIC50 regression for the four isoforms. It is trained over a 150-cell development matrix (50 clustered cross-validation folds times 3 seeds); the 150 checkpoints are kept and their mean is the CYP potency prediction. The 600-dimensional graph embedding it produces is the shared input to the classification heads and is never fine-tuned for them. Before any member is used, its encoder state hash and its reference predictions are checked against the recorded values (tolerance 1e-5).

The PXR arm uses a separate CheMeleon-pretrained encoder with two heads, pEC50 and Emax (a log2 fold change), trained on all 4,139 labelled molecules for the final models (three seeds). The older five-seed multitask model is described in the results below.

### 3.3 Heads on the frozen embedding

| Head | Model | Members | Evidence |
|---|---|---|---|
| CYP3A4 TDI | LightGBM | 150 | test AUPRC 0.667, AUROC 0.831 |
| CYP2D6 TDI | logistic regression, L2 = 100 | 150 | near chance (AUPRC 0.086) |
| P-gp inhibitor | LightGBM (arm C) | 75 | sealed n = 244: precision 0.833, recall 0.920, AUPRC 0.957 |
| P-gp substrate | LightGBM (arm C) | 75 | holdout n = 209, prevalence 0.61: precision 0.804, recall 0.874, AUPRC 0.915, descriptive only |
| hERG blocker | LightGBM (rung 3: 31 leaves, depth 6) | 75 | holdout n = 2,529: precision 0.876, recall 0.678, AUPRC 0.885; external set at prevalence 0.046: precision 0.145 |

A member's head is refit on that member's development training fold, so no member has seen the structures it scores; the score is the mean over members. The 75 members are the 25 development-matrix cells times 3 seeds. The P-gp, substrate and hERG heads were each chosen in a four-arm race (class-weighted logistic regression, LightGBM on ECFP4, LightGBM on the embedding, a Chemprop head on the frozen encoder) on mean development AUPRC, with the order of ties fixed in advance. Built and frozen but not wired into the GUI: the per-isoform CYP substrate classifiers (test AUPRC 0.49, 0.25, 0.64, 0.76 for CYP1A2, 2C9, 2D6, 3A4) and the plasma-protein-binding regression (sealed n = 326: MAE 0.355 log10 fu, R2 0.58, Spearman 0.78).

### 3.4 Validation protocol

- Bemis-Murcko scaffold grouping, with whole groups kept on one side; a 20 percent sealed holdout drawn from small groups; a 5 x 5 development matrix with 3 member seeds.
- AUPRC is primary and is always reported beside prevalence. Precision depends on prevalence, so adjusted-precision values at assumed prevalences are reported alongside the raw figure.
- Cutoffs come from a precision floor and a minimum flagged count fixed on development predictions (each structure scored by the members that held it out). Development numbers are selection-biased and are labelled so.
- Each sealed partition is scored once. The scoring scripts have no path for sealed or label files unless that step is explicitly authorized.

### 3.5 Translation layer (backend)

The equations, tier boundaries and cutoffs are listed in section 5 under "How a drug gets its flag". In short, a drug with 3A4 TDI probability at or above 0.40 gets a HIGH RISK time-dependent flag with no multiple; otherwise the reversible leg 1 / (1 + [I]/Ki) with Ki = IC50 / 2 and [I] = 1 uM gives an exposure multiple, an upper bound while the victim's CYP3A4 fraction metabolized is unfrozen; induction is a score relative to rifampin at each drug's unbound Cmax.

### 3.6 Annotation notes

For a pair, each drug's flag describes what it does to the other (the perpetrator direction). Two notes may sit under a flag:

- **Possible P-gp interaction:** the perpetrator is a predicted P-gp inhibitor and the affected drug is a predicted P-gp substrate. If the substrate call is unavailable, the earlier conditional line stays; a predicted non-substrate gives no note.
- **Possible hERG liability:** the affected drug is a predicted hERG blocker and the existing estimate predicts its exposure to rise. If the saved hERG scores fail to load, the card says the result is unavailable and that this is not a negative result.

Both are computed in `gui_backend/verdict.py` from saved panel scores (`gui_backend/panel_ext.py`), and the page only renders them.

### 3.7 Limitations

- The inhibition flags run at a fixed [I] = 1 uM with uncalibrated tiers and miss several FDA-listed CYP3A inhibitors (section 5). Only rifampin's fm is frozen.
- hERG and P-gp precision depend on prevalence; a flag is a screening signal. The absence of a note does not mean a drug is safe.
- Several demo-panel drugs share a connectivity block with training data (nine of 15 with the hERG file), so their panel scores are in-sample; fluvoxamine falls in a sealed external set and its panel score is from the panel structure, not that file.
- The P-gp inhibitor head does not separate inhibitors from substrates, so a flagged drug may be a substrate that does not inhibit P-gp.
- The TDI cutoff 0.40 was chosen on the same reference set it was checked on, and TDI misses clarithromycin and erythromycin.
- The 15-drug panel is fixed. New compounds are not scored through the page; they need the scoring scripts in section 4.4.

## 4. Run and use Tripwire

### 4.1 Run the GUI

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

### 4.2 Use the tool

- **Pick a pair.** The cabinet holds the 15 panel drugs: fluvoxamine, fluoxetine, paroxetine, mirabegron, clarithromycin, itraconazole, erythromycin, verapamil, fluconazole, rifampin, carbamazepine, phenytoin, ritonavir, levetiracetam and pregabalin. Each drug's panel shows its flag toward the other drug, any boxed notes ("Possible P-gp interaction", "Possible hERG liability") and a detail tab with the numbers. The composite line in the center header gives the pair verdict.
- **Read the notes correctly.** A note is an annotation: it carries no number and changes no estimate, badge or verdict. "Unavailable" means the saved result could not be loaded, not that it is negative. No note does not mean safe.
- **HTTP API** (same server, `127.0.0.1` only): `GET /api/health`, `/api/panel`, `/api/panel_report`, `/api/panel_verdicts`, `/api/pair_verdict?drug_a=itraconazole&drug_b=paroxetine`, `POST /api/load` and `POST /api/predict` with `{"drug_a": "...", "drug_b": "..."}`. The verdict endpoints need only the saved files, not the loaded models.
- **Notebooks.** `tripwire_demo.ipynb` computes live pair flags with the GUI's rules, and `tripwire_gui_embed.ipynb` starts the GUI server and embeds it.

### 4.3 Run the tests

From the repository root, in the locked environment:

```bash
sh scripts/run_tests.sh
```

This runs `gui_backend/tests`, `pxr/tests` and `cyp/tests`, one pytest process each; pass directories or files to run less, for example `sh scripts/run_tests.sh gui_backend/tests`. At the last full run, one collection error was reported, in `cyp/tests/test_t121_training_weights.py` (it looks for two functions in `cyp/scripts/cyp002_model.py` that are not there); everything else passed. Some tests are skipped when optional files are absent.

### 4.4 Score new compounds or regenerate the saved panel scores

The page scores only the fixed panel. Scoring a compound outside it, or regenerating the saved outputs, uses the offline scripts. They need the model folder (section 4.1, step 4), run on CPU with no Slurm, and write to a new empty output directory (they refuse to overwrite). Each takes a label-free CSV with exactly the columns `name,smiles`.

- hERG: `cyp/scripts/herg_panel.py`; P-gp substrate: `cyp/scripts/pgpsub_panel.py` (run with `OMP_NUM_THREADS=1`; it crashes without it on the machine it was developed on); P-gp inhibition: `cyp/scripts/pgp_panel.py`. They read their frozen cutoffs from hash-verified files, and a `compose` step combines per-structure scores into one score per drug.
- `cyp/scripts/ext_gui_panel_run.sh herg|pgpsub` is the exact recorded command sequence for the 15-drug panel. To rerun it, point its `OUT` at a new directory, since `analysis/gui_panel_ext_20261217/` already exists.
- To use new scores in the GUI, add a hash-pinned entry in `gui_backend/config.py`; the loaders in `gui_backend/panel_ext.py` check the hash, the panel coverage and each flag against its frozen cutoff.

## 5. What the GUI shows

Choosing two drugs from the cabinet opens a panel for each, with one composite verdict line in the center header. That line is the only place the victim-side reading appears, and it follows the two perpetrator directions: the same direction on both drugs gives one combined verdict ("Mutual CYP3A4 inhibition: each drug raises the other's exposure."), opposing directions give a two-clause verdict, one active direction gives a one-way verdict, and no direction reads "NO INTERACTION PREDICTED". Each panel has one flag: what that drug does to the other drug's exposure, with the strength (Strongly, Moderately or Weakly) and the mechanism. Rifampin as the other drug reads "no meaningful effect", because rifampin is cleared by deacetylation, not CYP3A4. Below the flag, a clickable detail tab shows the numbers behind it: the five potency predictions, 3A4 and 2D6 TDI probability, PXR pEC50 and Emax, unbound Cmax, the induction response and score for every drug (with the strong edge), the exposure multiple, and the head table.

### Notes under the flag

Two annotation notes can sit under a drug's flag, each as a boxed header with the text beneath. They are computed by the backend from saved, hash-pinned panel scores (`analysis/gui_panel_ext_20261217/` for hERG and P-gp substrate, `analysis/gui_panel_pgp_20261211/` for P-gp inhibition), carry no number, and change no estimate, badge or composite line.

- **Possible P-gp interaction.** Shown when the flagged drug is a predicted P-gp inhibitor and the other drug is a predicted P-gp substrate: it may inhibit intestinal P-gp, reducing efflux of the substrate back into the gut lumen and potentially increasing its oral bioavailability and systemic exposure.
- **Possible hERG liability.** Shown when the existing estimate predicts the other drug's exposure to rise and that drug is a predicted hERG blocker: the raised exposure could amplify its predicted hERG block, which can prolong the QT interval and increase the risk of dangerous heart rhythms.

If a result is missing, the hERG note reads "unavailable" and the P-gp note falls back to its earlier conditional wording; nothing is read as negative.

### Where the data comes from

Card values come from saved, hash-pinned files, and a missing or changed file stops the GUI with an error (no fallback). Live model inference only gates the animation.

- **CYP potency (pIC50) and PXR potency:** the saved 15-drug panel run of 2026-11-28 (`analysis/gui_panel_predictions_20261128/`): the 150-member updated-T121 ensemble mean for CYP and the five-seed PXR multitask Chemprop ensemble for PXR.
- **TDI probability and PXR-005 pEC50 / Emax:** `analysis/gui_panel_heads_20261210/panel_heads.csv`: 3A4 and 2D6 TDI probability from the persisted 150-member TDI heads, and pEC50 and Emax from the PXR-005 two-head arm.
- **Unbound Cmax:** `analysis/gui_route2_pk_inputs_20261211/`, built from the frozen file `tripwire-route-2-pk-and-fda-tables.md` (total Cmax and fraction unbound per drug; ranged values taken as the geometric mean; µM = µg/mL × 1000 / parent molecular weight, never the salt).
- **hERG and P-gp substrate calls:** `analysis/gui_panel_ext_20261217/panel_herg.csv` and `panel_pgpsub.csv` (frozen rung 3 and P-gp substrate heads applied to the panel; 75-member means).
- **P-gp inhibition calls:** `analysis/gui_panel_pgp_20261211/panel_pgp.csv`.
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

## Results by arm

The sections below keep the per-arm development records for the lead CYP and PXR arms.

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
|---|---|---|---|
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
|---|---|---|---|
| pEC50 | 0.5173 | 0.7153 | 0.7422 | 0.9218 |
| Emax (log2 fold change) | 0.4220 | 0.5663 | 0.4898 | 0.5246 |

These are descriptive and internal. The final refits (three seeds, 21 epochs each, the rounded median of the selected best epochs) have no held-out score. Predictions for the 513 blinded test structures exist and are not scored. The GUI takes its PXR pEC50 and Emax from these final checkpoints, and Emax is converted to a fold change as 2^Emax.

## Extension heads (P-gp, hERG, CYP substrate, PPB)

Four additions were built on the frozen updated-T121 encoder on the `tripwire-extension` branch, each frozen before a single sealed scoring: P-gp inhibition, CYP substrate classifiers, plasma protein binding and hERG, followed by a P-gp substrate head. These extension heads were recommended by Dr. Chun. The P-gp inhibitor, P-gp substrate and hERG heads drive the notes in section 5. The CYP substrate and PPB heads are frozen and scored but not wired into the GUI, because no display behavior or human PK lookup has been agreed. The table in section 3.3 gives each head's model, cutoff rule and sealed or holdout result; full records are in `notes/Tripwire_CYP_014.md` to `notes/Tripwire_CYP_017.md` and `notes/Tripwire_hERG_001.md`.

## Evaluation

- **CYP:** MA-ST-RAE (official challenge metric), reported per isoform and macro-averaged across the four endpoints. The baseline report also lists MAE, R², Spearman ρ and Kendall τ.
- **PXR:** MAE as the primary metric, with Spearman ρ; RMSE for the classical baselines. The two-head arm reports MAE, RMSE and Spearman ρ per target.
- **TDI:** AUPRC (primary) and AUROC per isoform.
- **P-gp, hERG, CYP substrate:** AUPRC (primary) beside prevalence, with precision, recall and prevalence-adjusted precision at the frozen cutoff.
- **PPB:** MAE, RMSE, R2 and Spearman on log10 fu.

<a id="provenance"></a>
## Provenance

Scientific decisions are recorded in the notes. Run logs and the project log are in `notes/`.

Frozen configurations, search trial tables, split assignments and evaluation artifacts are committed, so the Git history is part of the audit trail. Upstream challenge reference code is in `references/cyp_upstream/`. Dataset revisions and hashes are recorded in the run logs.

## Layout

    cyp/            CYP arm: scripts/, data/, artifacts/, tests/
    pxr/            PXR arm: scripts/, data/, artifacts/, tests/
    gui/            GUI page and assets
    gui_backend/    Local GUI server, model workers and report code
    scripts/        Artifact check and model-folder link scripts
    configs/        Model file manifest (model_artifacts.json)
    docs/           Data and model file guide, figures (docs/figures), transfer records
    notes/          Decision records, project log and run logs
    analysis/       Analysis outputs, including the saved 15-drug GUI panel run
    artifacts/, qualification/, d021_launch/, d022_launch/
                    Closure, qualification and launch evidence (frozen)
    references/     Upstream CYP challenge reference code
    external/       Upstream ActFound source; not tracked by git

Treat the data, artifact, analysis and qualification folders as frozen evidence.
