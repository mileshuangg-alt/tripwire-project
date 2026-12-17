# D001 — CYP-002 Two-Variant Masked Multitask Chemprop Experiment

**Decision date:** 2026-10-01  
**Status:** Approved and frozen

## Decision

Tripwire-CYP-002 will proceed as a two-variant experiment within the Chemprop/D-MPNN architecture frozen by Rev. 3 of the Tripwire proposal.

**Variant 1 — stock masked multitask Chemprop**

- Chemprop/D-MPNN trained from scratch.
- Four-output multitask CYP regression.
- Missing labels are masked from the loss using stock Chemprop behavior.
- No custom loss modification.

**Variant 2 — task-balanced masked multitask Chemprop**

- Identical Chemprop/D-MPNN architecture, data, preprocessing, frozen splits, tuning protocol, seed policy, and evaluation procedure as Variant 1.
- The only experimental change is the training objective.
- For each CYP task `t` within batch `b`:

```latex
L_{b,t}
=
\operatorname{mean}_{i:m_{it}=1}
\ell_{it}
```

- Overall batch objective:

```latex
L_b
=
\frac{1}{4}
\sum_{t=1}^{4}
L_{b,t}
```

- A task with zero observed labels in a batch contributes zero loss and zero gradient; the batch loss is **not renormalized over the tasks present**.
- Zero-label task/batches are explicitly detected, counted, and flagged in diagnostics.
- Variant 2 is a **custom loss implementation**, not stock Chemprop behavior.
- README and experiment metadata must explicitly state that the architecture remains Rev. 3 Chemprop while the objective departs from stock Chemprop.

## Configuration

- Chemprop version: **2.3.1**
- Architecture: Chemprop/D-MPNN, trained from scratch.
- Train/validation/test split: frozen CYP-001 split of 3,433 / 736 / 736 compounds.
- Complete-case training is prohibited.
- Both variants use the same dataset, preprocessing, representation, tuning protocol, compute constraints, and primary random seed.
- Validation checkpoint selection is based on macro-averaged ST-RAE across CYP1A2, CYP2C9, CYP2D6, and CYP3A4.
- The single checkpoint with the lowest macro validation ST-RAE is retained.
- Early stopping uses:
  - patience = 20 epochs;
  - min_delta = 0.0.
- The held-out test set is not used for tuning or checkpoint selection.
- Primary A/B experiment uses one fixed shared random seed.
- A second seed is not part of the primary A/B experiment.

## Selection rule

After both variant configurations are frozen, each variant is evaluated once on the untouched held-out test partition.

Primary adjudication metric:

```latex
\operatorname{Macro\ ST\text{-}RAE}
=
\frac{
\operatorname{ST\text{-}RAE}_{1A2}
+
\operatorname{ST\text{-}RAE}_{2C9}
+
\operatorname{ST\text{-}RAE}_{2D6}
+
\operatorname{ST\text{-}RAE}_{3A4}
}{4}
```

Variant 2 replaces Variant 1 only if Variant 2 has the lower macro-averaged held-out test ST-RAE.

No post-hoc cutoff, endpoint-specific exception, qualitative override, or new selection criterion may be introduced after observing the test results.

Per-isoform test ST-RAE remains reported alongside the macro value.

Secondary diagnostics may include MAE, R², Spearman correlation, and Kendall tau, but they do not override the preregistered selection rule.

## Baseline context

The CYP-001 independent baseline produced different per-isoform results, including approximately:

- CYP3A4 ST-RAE = 0.655
- CYP1A2 ST-RAE = 0.888

These values, together with the unequal endpoint label counts, are contextual only. Endpoint difficulty, label availability, and endpoint-specific behavior are confounded, so the CYP-001 results are not evidence for or against task balancing.

The Variant 1 versus Variant 2 experiment is the adjudicator of the task-balancing question.

The independent CYP-001 baseline remains frozen and is not retuned.

## Parked alternatives

The following remain explicitly parked and are not part of CYP-002:

- task-specific heads;
- uncertainty weighting;
- GradNorm;
- gradient surgery;
- IM-GNN-style missing-label imputation.

These may be reconsidered only if the completed A/B experiment provides documented evidence of negative transfer, task-imbalance behavior, or another specific failure mode that directly motivates escalation.

Missing-label imputation remains excluded from the current program.

## Artifact and compute requirements

Compute is metered.

Every scientific training run must preserve sufficient provenance to reproduce and audit the result, including:

- configuration;
- variant;
- random seed;
- software/dependency versions;
- hardware;
- runtime;
- validation history;
- checkpoint selection;
- training outcome.

Failed, rejected, diagnostic, and non-selected CYP-002 runs are preserved until the experiment is finalized.

## Governing principle

CYP-002 changes one scientifically interpretable variable at a time:

**the relative weighting of the four partially observed CYP task losses.**

Architecture, data, preprocessing, representation, splits, tuning protocol, validation criterion, checkpoint-selection rule, seed policy, and final adjudication remain fixed.

## Revisit when

Reconsider the parked multitask methods only if the completed Variant 1 versus Variant 2 experiment provides documented evidence of negative transfer, task-imbalance behavior, or another specific failure mode that a parked method directly addresses.

# D002 — CYP-002 Sensitivity Grid and Variant Retention

**Decision date:** 2026-10-05  
**Status:** Approved and frozen

## Decision

The CYP-002 task-balanced masked multitask Chemprop variant is **not retired** following the completed C0 validation comparison.

The frozen CYP-002 contract remains unchanged:

- Variant 1 is stock masked multitask Chemprop.
- Variant 2 is task-balanced masked multitask Chemprop.
- The full eight-configuration grid, C0-C7, is run for **both variants** under the same seed and controls.
- The sensitivity grid is judged using validation macro ST-RAE only.
- The primary sensitivity statistic is `k/8`, where `k` is the number of configurations for which Variant 2 has lower validation macro ST-RAE than Variant 1.
- The grid does not alter the C0 headline A/B selection rule and does not become an iterative configuration-search procedure.
- After configurations and checkpoints are frozen, each headline variant receives one held-out test evaluation.
- Variant 2 replaces Variant 1 only if Variant 2 has the lower held-out test macro ST-RAE.

The earlier statement that task-balanced was retired is withdrawn as unapproved.

The earlier plan to run a stock-only C1-C7 grid is withdrawn as unapproved.

## C0 Diagnostic Result

The completed C0 validation comparison is recorded as a diagnostic result only:

- Stock masked multitask Chemprop: **0.684556823058**
- Task-balanced masked multitask Chemprop: **0.690857884653**

These validation results do **not** adjudicate the headline Variant 1 versus Variant 2 experiment.

The headline selection rule remains the frozen held-out test rule in D001.

The completed C0 runs and their provenance remain preserved.

## Contract Interpretation

The CYP-002 contract specifies that each of the eight configurations is run for both variants under the same seed and controls.

Accordingly, the remaining sensitivity analysis consists of:

```text
C1-C7 × Variant 1
C1-C7 × Variant 2
```

with validation macro ST-RAE used to calculate the `k/8` sensitivity statistic.

No C1-C7 configuration may be run for only one variant on the basis of the C0 validation result.

## Withdrawal of Unapproved Interpretation

The following prior statements are withdrawn because they were not supported by an approved decision record:

1. Task-balanced is retired after C0.
2. C1-C7 should be run using stock MSE only.
3. The C0 validation result establishes the headline Variant 1 versus Variant 2 winner.
4. The grid should exclude Variant 2 after C0.

These statements do not modify D001.

---

# Amendment — CYP Arm Evaluation and Split Robustness

**Amendment date:** 2026-10-10  
**Status:** Approved and frozen  
**Source:** Course staff guidance

## 1. Effect-Size and Confidence-Interval Reporting

All model comparisons in the CYP arm are reported as an effect size with a 95% confidence interval from bootstrapping.

This applies to:

- stock vs task-balanced loss;
- shared vs separate encoders;
- two-arm vs inhibition-only.

This is a fixed decision, not an open methodological choice.

## 2. Split Robustness

Split robustness includes both:

- the existing repeated clustered k-fold analysis; and
- Monte Carlo bootstrapped sampling over split realizations.

For the Monte Carlo split-realization analysis, many random cluster splits are drawn, the model is refit for each split realization, and the distribution of held-out performance is reported rather than committing to one k.

The repeated grouped/clustered k-fold analysis remains.

Whenever a fixed k is used, each fold must contain enough of the minority class.

No numeric minimum for minority-class representation is specified by this guidance. No numeric cutoff is introduced by this amendment.

## 3. Relationship to Existing Preregistered Decisions

These decisions sit alongside the existing preregistered decisions:

- one held-out test difference per headline variant;
- within-seed noise from paired training seeds for judging whether an improvement is real.

These existing decisions remain unchanged.

## 4. Relationship to CYP-002

This amendment does not change the CYP-002 variant-retention decision or the C0-C7 two-variant sensitivity grid established above.

The amendment changes the required evaluation/reporting framework for CYP-arm comparisons and split robustness.

The completed CYP-002 C0 held-out comparison already used a bootstrapped 95% confidence interval and is not reopened by this amendment.

## 5. Conflict with Existing Evaluation Plan

The existing Step-3 plan specifies:

> "Step 3 (only after step 2 is recorded): cluster k-fold cross-validation at C0, as an analysis-stage contract amendment for split-robustness reporting."

The staff guidance adds the Monte Carlo cluster-split/refit analysis alongside the repeated clustered k-fold analysis and therefore **amends the scope of Step 3**.

No other CYP-002 decision is changed by this amendment.

## 6. Step-3 Analysis Universe and Protected Evaluation Data

The Step-3 split-robustness analysis is restricted to the compounds assigned to the frozen CYP-001 **train and validation partitions**:

- frozen train partition: **3,433 compounds**;
- frozen validation partition: **736 compounds**;
- total Step-3 universe: **4,169 compounds**.

The frozen **736-compound internal held-out test partition is excluded from Step 3**. It must not enter Step-3 split construction, feasibility analysis, model fitting, refitting, evaluation, or statistical analysis. Its completed one-shot C0 headline evaluations remain frozen and are not reopened.

The separate **750-compound blinded OpenADMET challenge set is also excluded from Step 3** and remains reserved for prospective external evaluation.

This boundary preserves the independence of the already-spent internal held-out test while allowing split robustness to be measured using only the development data that were available for training and validation.

Within the 4,169-compound Step-3 universe, the frozen scaffold/analog cluster is the splitting and resampling unit. Individual compounds within the same cluster must not cross a training/evaluation boundary within a fold or split realization.

Stock and task-balanced C0 always receive identical outer and inner partitions within each paired comparison.

## 7. Pre-Run Step-3 Data Audit

A zero-training feasibility audit was performed before selecting the fixed number of folds.

Identity alignment was verified using `Molecule_Name` across the CYP training dataset, frozen split assignments, and frozen cluster assignments:

- dataset rows: **4,905**;
- unique molecule names: **4,905**;
- missing molecule names: **0**;
- duplicate molecule names: **0**;
- split/cluster assignment disagreements: **0**;
- eligible Step-3 compounds: **4,169**;
- protected internal-test compounds: **736**.

The 4,169-compound Step-3 universe contains **4,111 scaffold/analog clusters**. The largest eligible cluster contains 6 compounds and the median cluster size is 1.

Observed endpoint support in the eligible universe is:

| CYP endpoint | Observed labels | Clusters with at least one observed label |
|---|---:|---:|
| CYP1A2 | 1,201 | 1,197 |
| CYP2C9 | 1,093 | 1,093 |
| CYP2D6 | 1,269 | 1,264 |
| CYP3A4 | 1,986 | 1,940 |

CYP2C9 is therefore the least-observed enzyme endpoint.

No pIC50 target values were used to construct candidate folds and no enzyme-label balancing or stratification was introduced.

### Fixed-k feasibility audit

A zero-training simulation evaluated unconstrained random grouped assignments for `k = 5` and `k = 10`.

For each candidate `k`, **10,000 random whole-cluster assignments** were generated using audit RNG seed `20261010`. Fold construction balanced only approximate compound count; enzyme-label availability and pIC50 values were not consulted during assignment.

For CYP2C9:

| Quantity | k = 5 | k = 10 |
|---|---:|---:|
| Expected labels per fold | 218.6 | 109.3 |
| Median minimum-fold support | 205 | 96 |
| 2.5th percentile of minimum-fold support | 189 | 86 |
| Worst minimum observed across 10,000 assignments | 172 | 74 |
| Realizations containing a zero-label fold | 0 | 0 |

For `k = 10`, no zero-label fold was observed for **any of the four CYP endpoints** across the 10,000 simulated random assignments.

This audit is a feasibility analysis only. No production fold was selected from the audit, and the audit was not used to optimize enzyme-label balance.

## 8. Repeated Clustered 10-Fold Cross-Validation

Step 3 uses **repeated 10-fold clustered cross-validation with 5 repetitions**.

Whole scaffold/analog clusters are randomly assigned to outer folds. Enzyme-label availability and pIC50 values are not used to optimize, stratify, accept, reject, or select fold assignments.

### Justification for k = 10

`k = 10` is selected because:

1. each outer fit trains against approximately 90% of the eligible development universe before its training-side inner-validation allocation, placing the outer resampling regime closer to a full-development-data fit than 5-fold CV;
2. the principal empirical concern with the smaller 10-fold evaluation sets was tested prospectively rather than assumed;
3. the 10,000-assignment feasibility audit demonstrated substantial natural representation of the least-observed CYP endpoint under random cluster assignment, including a median minimum CYP2C9 support of 96 labels, a worst observed minimum of 74 labels, and zero zero-label realizations;
4. this representation was achieved without label stratification or optimization, preserving the purpose of Step 3 as a measurement of sensitivity to naturally varying cluster splits;
5. the separate Monte Carlo arm provides complementary sampling of alternative cluster-level train/evaluation realizations, so the k-fold arm does not need to maximize the size of each individual held-out partition at the expense of training-set fraction.

No numeric minimum for adequate minority-enzyme representation is retrospectively introduced. The feasibility evidence establishes that the selected design does not exhibit the obvious failure mode of absent or extremely sparse enzyme representation that motivated the staff requirement.

### Justification for five repetitions

The complete 10-fold procedure is repeated **5 times**, with independent randomized whole-cluster fold assignments.

Five repetitions are selected to provide multiple complete out-of-fold prediction passes over the entire 4,169-compound development universe and to expose variation caused by alternative cluster assignments.

Five repetitions are a **project-level design choice rather than a claimed literature-derived optimum**. The methodological literature supports repeated resampling to characterize split-dependent variability but does not establish a universally optimal repetition count for this setting.

Compute capacity is not used to reduce the repetition count.

The repeated-CV arm therefore requires:

`5 repetitions × 10 folds × 2 variants = 100 C0 fits`.

Within each repetition, every eligible compound appears in exactly one outer held-out fold.

## 9. Inner Validation for Checkpoint Selection and Early Stopping

Every Step-3 refit uses a **training-side, cluster-disjoint inner-validation partition**.

The outer held-out evaluation fold or Monte Carlo held-out set must never be used for checkpoint selection, early stopping, architecture selection, hyperparameter selection, or any other model-selection operation.

For each outer refit:

1. freeze the outer held-out clusters;
2. operate only on the remaining outer-training clusters;
3. randomly assign whole outer-training clusters to inner training and inner validation;
4. target **17.65% of the outer-training compounds for inner validation**, subject to preservation of whole clusters;
5. use the remaining clusters for gradient-based training;
6. use inner-validation macro ST-RAE for checkpoint selection and early stopping under the existing frozen C0 procedure;
7. evaluate the selected checkpoint exactly once on the outer held-out data.

Stock and task-balanced receive the identical inner partition.

Neither enzyme-label availability nor pIC50 target values may be used to optimize the inner split.

### Justification for the 17.65% inner-validation fraction

The inner-validation fraction is derived from the already-established development-data allocation:

`736 / 4169 = approximately 0.17654`.

The choice therefore preserves the project's existing relative validation allocation rather than introducing a newly tuned validation fraction after observing Step-3 results.

The 17.65% value is a **project-derived continuity choice, not a claimed literature optimum**.

The procedure preserves the scientific function of the existing C0 validation process—macro ST-RAE checkpoint selection and early stopping—while preventing leakage from the outer evaluation set.

No automatic post-selection refit on combined inner-training plus inner-validation data is introduced. Such a refit would require a new rule for transferring the selected stopping point/checkpoint to a model trained on different data and is not part of the frozen C0 training procedure.

Accordingly, Step-3 absolute performance is interpreted as performance of this nested refitting procedure and not as an estimate from a model trained on all 4,169 development compounds.

## 10. Monte Carlo Cluster-Split/Refit Analysis

The second Step-3 arm uses **30 Monte Carlo split realizations**, each targeting an outer held-out fraction of **10%** of the 4,169-compound Step-3 universe while preserving whole scaffold/analog clusters.

For every realization:

1. whole clusters are randomly assigned to outer development and held-out subsets;
2. no enzyme-label stratification or pIC50-based optimization is permitted;
3. the outer held-out fraction targets approximately 10%, subject to cluster integrity;
4. the remaining outer-development clusters undergo the same training-side inner-validation procedure defined above;
5. stock and task-balanced are fit from scratch on identical partitions;
6. the selected checkpoints are evaluated on the identical outer held-out clusters;
7. absolute macro and per-enzyme ST-RAE and the paired stock-versus-task-balanced effect are preserved.

### Justification for the 10% outer holdout

The 10% Monte Carlo holdout is selected to align the approximate outer training/evaluation fraction with the selected 10-fold CV design.

This limits an avoidable confound: differences between the two Step-3 arms should primarily reflect their resampling structures rather than a deliberate change in training-set size.

The Monte Carlo arm remains complementary to repeated k-fold despite the matched fraction. Repeated k-fold provides complete out-of-fold coverage within every repetition, whereas Monte Carlo independently samples random cluster-level held-out realizations and permits compounds or clusters to appear in the held-out set multiple times or not at all across realizations.

The 10% value is therefore a project-specific design choice that serves comparability between the two robustness arms; it is not asserted to be a universally optimal holdout fraction.

### Justification for 30 realizations

Thirty realizations are selected to provide a substantive empirical distribution of split-dependent held-out performance while preserving independent random split generation.

The methodological literature supports repeated split/refit analysis for characterizing sensitivity to training/evaluation composition but does not establish a universally optimal realization count for this setting.

Thirty is therefore a **predeclared project-level characterization depth**, not a claimed statistical optimum and not a claim that extreme distribution tails are estimated precisely.

Compute capacity is not used to reduce the realization count.

The Monte Carlo arm requires:

`30 realizations × 2 variants = 60 C0 fits`.

## 11. Paired Effect Size

For every Step-3 comparison, the paired effect retains the existing CYP-002 sign convention:

`Delta = ST-RAE_stock - ST-RAE_task-balanced`.

Therefore:

- positive `Delta` favors task-balanced;
- negative `Delta` favors stock.

Stock and task-balanced are always evaluated using identical outer and inner partitions within a comparison.

For repeated 10-fold CV, predictions are concatenated across the ten outer held-out folds within a repetition and macro ST-RAE is calculated once from that complete out-of-fold prediction set. Fold-level ST-RAE ratios are not averaged to construct the repetition-level primary effect.

The five repetition-level effects are individually preserved and their distribution is reported.

For Monte Carlo, each realization produces its own paired effect, and the complete 30-realization effect distribution is preserved and reported.

These distributions characterize **split sensitivity** and do not reopen the completed C0 headline adjudication.

## 12. Effect-Size Confidence Intervals

The D002 requirement that CYP model comparisons report an effect size with a **95% bootstrap confidence interval** remains in force.

Step 3 uses a **paired scaffold/analog-cluster bootstrap** with:

- bootstrap draws: **10,000**;
- confidence level: **95%**;
- interval type: **percentile**;
- resampling unit: frozen scaffold/analog cluster;
- pairing: identical resampled cluster information is applied to stock and task-balanced within each comparison.

Individual compounds are not independently bootstrapped.

### Repeated-CV bootstrap

For each bootstrap draw, eligible scaffold/analog clusters are sampled with replacement.

The corresponding preserved out-of-fold observations are used to recompute stock and task-balanced macro ST-RAE within each of the five completed CV repetitions.

A paired effect is calculated for each repetition and the five repetition-level effects are aggregated to produce the bootstrap statistic for that draw.

The resulting 10,000 bootstrap statistics define the 95% percentile interval for the aggregate repeated-CV paired effect.

### Monte Carlo bootstrap

For the Monte Carlo arm, the preserved held-out membership of each realization is retained.

Cluster-aware paired resampling is applied to the held-out prediction information, and stock and task-balanced remain paired within every realization.

The realization-level paired effects are recomputed and aggregated across the 30 realizations to produce the bootstrap statistic for each draw.

Repeated appearances of the same chemical cluster across Monte Carlo realizations must not be treated as independent molecular observations.

### Claim boundary

The Step-3 bootstrap intervals are explicitly interpreted as **conditional out-of-sample prediction bootstrap intervals given the completed fitted models and realized split structure**.

They are not claimed to be unconditional confidence intervals for the complete learning algorithm under repeated sampling of an entirely new molecular population and complete retraining.

This limitation is necessary because repeated cross-validation and Monte Carlo refitting create dependence through overlapping training and evaluation data. Naively treating folds, realizations, or repeated appearances of compounds as independent would understate uncertainty.

The empirical distributions of the five repeated-CV effects and thirty Monte Carlo effects are therefore reported separately from the bootstrap confidence intervals.

This separation preserves two distinct quantities:

1. observed sensitivity of the stock-versus-task-balanced comparison to alternative cluster splits; and
2. cluster-aware uncertainty in the aggregate paired prediction comparison conditional on the completed Step-3 refits.

The bootstrap procedure is a project-specific extension of the already-established paired scaffold-cluster bootstrap principle. It is not claimed to have demonstrated unconditional 95% frequentist coverage for the complete repeated-refitting process.

## 13. Step-3 Execution Size and Scheduling

The approved Step-3 resampling design requires:

| Arm | Design | C0 fits |
|---|---|---:|
| Repeated clustered CV | 5 × 10 folds × 2 variants | 100 |
| Monte Carlo split/refit | 30 realizations × 2 variants | 60 |
| **Total** | | **160** |

Compute capacity is **not a binding constraint** for Step 3. Available execution resources include UCSF CoreHPC through program-level AICD3 access and NVIDIA-sponsored CS230 course compute.

The scientific resampling design must therefore not be reduced merely to save compute.

Before training begins, a scheduling pass must extract observed runtime-per-fit from the preserved C0 and C0-C7 grid artifacts and place the approved 160-fit execution plan against the **2026-11-03 OpenADMET CYP challenge deadline**.

This scheduling pass controls execution planning only and does not reopen the approved resampling size.

Execution order is:

1. completed C0 headline evaluation — already finished and not rerun;
2. repeated clustered 10-fold Step-3 arm;
3. Monte Carlo cluster-split/refit Step-3 arm.

## 14. Step-3 Non-Claims and Prohibitions

Step 3:

- does not reopen the completed C0 stock-versus-task-balanced headline decision;
- does not access or reuse the protected 736-compound internal held-out test for robustness analysis;
- does not access the 750-compound blinded challenge set;
- does not tune C0 architecture or hyperparameters;
- does not optimize folds for enzyme-label balance;
- does not select favorable random splits after observing model performance;
- does not introduce a retrospective numeric minority-enzyme adequacy cutoff;
- does not treat folds, repeated appearances, or Monte Carlo realizations as independent molecular samples;
- does not grant Tripwire candidate-attrition authority.

Its purpose is strictly to characterize whether the stock-versus-task-balanced C0 comparison is robust to alternative chemically grouped development-data splits.

## 15. Step-3 Design Status

The following Step-3 parameters are now **approved and frozen before production model fitting**:

- eligible universe: 4,169 frozen train+validation compounds;
- protected internal held-out test: excluded;
- blinded challenge: excluded;
- splitting unit: frozen scaffold/analog cluster;
- label stratification: none;
- repeated clustered CV: **5 repetitions of 10 folds**;
- inner validation: cluster-disjoint, training-side only, targeting **17.65% of outer-training compounds**;
- Monte Carlo: **30 random cluster-split/refit realizations**;
- Monte Carlo outer holdout: **10% target**;
- stock/task-balanced partition pairing: required;
- effect direction: `ST-RAE_stock - ST-RAE_task-balanced`;
- effect-size reporting: required;
- bootstrap: paired, cluster-aware, **10,000 draws**, **95% percentile interval**;
- empirical split-performance distributions: reported separately from bootstrap confidence intervals;
- bootstrap inference claim: conditional on completed fitted models and realized split structure.

Production split RNG seeds and execution manifests must be declared and recorded before the corresponding production splits are generated. They may not be selected based on resulting model performance.

### Amendment — Step-3 Aggregate Effect Functional

**Amendment date:** 2026-10-11  
**Status:** Approved and frozen

For the Step-3 stock-versus-task-balanced comparison, the aggregate paired effect is the **arithmetic mean of the unit-level paired effects**.

For repeated clustered cross-validation:

- each of the five completed CV repetitions produces one repetition-level paired effect after concatenating the ten outer-fold prediction sets and recomputing macro ST-RAE on the complete out-of-fold prediction set;
- the aggregate repeated-CV effect is the arithmetic mean of those five repetition-level paired effects;
- the same arithmetic-mean aggregation is applied within every bootstrap draw after the five repetition-level paired effects have been recomputed.

For the Monte Carlo arm:

- each of the thirty completed split realizations produces one realization-level paired effect;
- the aggregate Monte Carlo effect is the arithmetic mean of those thirty realization-level paired effects;
- the same arithmetic-mean aggregation is applied within every bootstrap draw after the thirty realization-level paired effects have been recomputed.

The effect retains the frozen sign convention:

`Delta = ST-RAE_stock - ST-RAE_task-balanced`

so positive Delta favors task-balanced and negative Delta favors stock.

#### Rationale

For repeated clustered cross-validation, each completed repetition provides complete and identical out-of-fold coverage of the 4,169-compound Step-3 universe. Equal weighting of the five repetition-level effects therefore follows from the experimental design rather than from post hoc weighting based on observed performance.

The same arithmetic-mean functional is applied consistently to the thirty Monte Carlo realization-level effects and to every corresponding bootstrap draw. The aggregation rule is fixed before inspection of any Step-3 ST-RAE values.

The empirical Monte Carlo split-sensitivity distribution remains a separate reported quantity. All thirty realization-level paired effects are preserved, with at minimum their **mean, range, and standard deviation** reported separately from the cluster-aware bootstrap confidence interval.

This amendment does not change the frozen split realizations, completed fitted models, paired effect definition, bootstrap resampling unit, bootstrap draw count, confidence level, interval type, or inference claim boundary.


### Amendment — Completed Step-3 Split-Robustness Result

**Amendment date:** 2026-10-13  
**Status:** Approved and frozen

#### Decision

The completed Step-3 split-robustness analysis does **not** provide sufficient evidence to replace the stock masked multitask Chemprop loss with the task-balanced masked multitask loss.

The task-balanced objective is the challenger to the existing stock loss. Across both preregistered Step-3 robustness arms, the aggregate paired point estimates are small, similar in magnitude, and in the direction of stock under the frozen sign convention:

`Delta = ST-RAE_stock - ST-RAE_task-balanced`.

The completed results are:

| Step-3 arm | Aggregate Delta | Conditional 95% cluster-bootstrap CI | Direction |
|---|---:|---:|---|
| Repeated clustered CV | -0.005985558047 | [-0.009363336928, -0.002749970389] | stock |
| Monte Carlo split/refit | -0.003777541737 | [-0.008193401963, 0.000964253581] | stock |

The two arms are therefore directionally concordant and quantitatively similar. The fact that the repeated-CV interval excludes zero while the Monte Carlo interval includes zero is **not interpreted as disagreement between the two arms**.

The repeated-CV arm provides the clearer evidence for the modest stock-leaning effect. The Monte Carlo arm produces a concordant point estimate but a conditional interval that includes zero.

The Step-3 conclusion is:

**Stock leans ahead across both split-robustness arms, and repeated clustered CV alone shows that advantage clearly under its conditional cluster-bootstrap interval. Task balancing does not show sufficient robust performance evidence to justify replacing the stock masked multitask loss.**

This result does not claim a large stock advantage, does not establish equality between the variants in the Monte Carlo arm, and does not convert failure of the Monte Carlo interval to exclude zero into evidence that the two arms disagree.

#### Repeated clustered-CV result

The repeated clustered-CV arm consisted of five complete 10-fold repetitions with paired stock and task-balanced fits.

The frozen aggregate paired effect is:

`Delta_CV = -0.0059855580469182264`.

The paired scaffold/analog-cluster bootstrap used 10,000 draws and produced the frozen 95% percentile interval:

`[-0.009363336928, -0.002749970389]`.

The five repetition-level effects remain preserved and reported separately as the split-sensitivity distribution. Their summary is:

- mean Delta: `-0.005985558047`;
- standard deviation: `0.00723007`;
- range: `[-0.01595089, 0.00388128]`;
- direction: 4 of 5 repetitions favor stock and 1 of 5 favors task-balanced.

The canonical repeated-CV bootstrap production job is CoreHPC Slurm job `2208142`. It completed successfully with 10,000/10,000 bootstrap draws, finite bootstrap statistics, reconstructed percentile bounds identical to the persisted result, and no traceback.

#### Monte Carlo split/refit result

The Monte Carlo arm consisted of thirty independently generated frozen cluster-split/refit realizations with paired stock and task-balanced fits on identical partitions.

The frozen aggregate paired effect is:

`Delta_MC = -0.0037775417371858967`.

The shared-global-multinomial paired scaffold/analog-cluster bootstrap used:

- master seed: `20261011`;
- namespace: `CYP003|bootstrap|monte_carlo`;
- global sampling universe: 4,111 frozen scaffold/analog clusters;
- 4,111 cluster draws with replacement per bootstrap draw;
- 10,000 bootstrap draws;
- identical global cluster multiplicity applied everywhere the same cluster appears across the thirty fixed Monte Carlo held-out realizations.

This construction retains each realization's frozen held-out membership while preventing repeated appearances of the same chemical cluster across realizations from being treated as independent molecular observations.

The frozen 95% percentile interval is:

`[-0.008193401963, 0.000964253581]`.

All thirty realization-level effects remain preserved and reported separately as the Monte Carlo split-sensitivity distribution. The aggregate point estimate remains in the stock-favoring direction, while the conditional bootstrap interval includes zero.

The canonical Monte Carlo bootstrap production job is CoreHPC Slurm job `2229761`. It completed successfully in `00:39:05` with 10,000/10,000 bootstrap draws, no traceback, 10,000 finite bootstrap statistics, and 10,000 finite positive denominator diagnostics.

The frozen Monte Carlo production-manifest SHA-256 is:

`2bc39538d9bb52621cb0dc35aa2a18341ec64c7261afab7f449192b4551ee04e`.

#### Monte Carlo bootstrap feasibility and denominator diagnostics

Before Monte Carlo bootstrap implementation, a zero-bootstrap analytic feasibility audit evaluated all 120 realization-endpoint cells under the frozen shared-global-multinomial resampling mechanism.

A project-owned unified failure-probability cutoff of `1e-6` was frozen before the audit result was read. The unified feasibility gate covered zero-label and nonpositive-denominator failure across all 120 realization-endpoint cells and all 10,000 planned bootstrap draws. The analytic audit passed that gate.

The production implementation remained fail-closed: an empty endpoint, nonpositive or nonfinite ST-RAE denominator, or nonfinite score would terminate the run without redraw, skipped draw, substitution, or altered multiplicity.

Positive denominator magnitude was retained as a reporting-only diagnostic with **no cutoff and no independent decision authority**.

For the unperturbed thirty-realization analysis, the minimum denominator across the 240 realization × variant × endpoint scores was:

`18.720925675393943`.

Across all 10,000 production Monte Carlo bootstrap draws, the minimum authoritative ST-RAE denominator encountered was:

`9.12999913229333`.

The production minimum is reported descriptively as the realized denominator diagnostic across the 10,000 bootstrap draws. No denominator cutoff was defined or applied, and this observation does not introduce a retrospective denominator threshold.

#### Interpretation boundary

The five repeated-CV effects and thirty Monte Carlo effects remain the separate empirical split-sensitivity distributions. They characterize variation in the stock-versus-task-balanced comparison across alternative chemically grouped development-data splits.

The bootstrap intervals answer a different question: they characterize cluster-sampling uncertainty in the aggregate paired prediction comparison **conditional on the completed fitted models and realized split structures**.

The intervals do not quantify:

- variance from generating a new set of randomized Monte Carlo split realizations;
- variance from repeating the complete repeated-CV split-generation procedure;
- training-seed variability;
- uncertainty from retraining the complete learning algorithm on a newly sampled molecular population.

The completed Step-3 result therefore does not reopen the completed C0 headline adjudication. Its role is robustness characterization of the stock-versus-task-balanced comparison.

#### Retention consequence

The stock masked multitask loss remains the retained loss function.

The task-balanced masked multitask loss does not replace it because the completed Step-3 robustness evidence does not demonstrate a sufficiently robust performance advantage for the challenger.

This retention decision does not retire or erase the task-balanced results. All completed task-balanced fits, predictions, split-sensitivity effects, bootstrap artifacts, diagnostics, and provenance remain preserved as experimental evidence.


## Governing Principle

CYP-002 changes one scientifically interpretable variable at a time:

**the relative weighting of the four partially observed CYP task losses.**

The purpose of the sensitivity grid is to characterize whether the task-balanced objective changes performance across the preregistered architectural configurations without converting the grid into an implicit optimization procedure.

Architecture, data, preprocessing, representation, splits, tuning protocol, validation criterion, checkpoint-selection rule, seed policy, and final adjudication remain fixed.

## Revisit when

Reconsider the retained two-variant grid only if a subsequent approved decision explicitly amends D001/CYP-002 or the completed sensitivity analysis provides documented evidence requiring a methodological amendment.

# D003 — OpenADMET CYP Submission Non-Adaptivity, Pre-Upload Validation, and Technical-Submission Contract

**Decision date:** 2026-10-13  
**Status:** Approved and frozen

#### Decision

OpenADMET CYP challenge submissions are external evaluation events. Challenge-derived performance information must not become an additional model-development or model-selection dataset.

An early OpenADMET CYP submission is permitted solely as a **technical pipeline-shakeout**. It may establish that the submission pipeline works, but it has no authority to determine which model should be developed, selected, or submitted finally.

Authority is separated as follows:

- **Authorized internal development and validation evidence** determines model development and model selection under the separately approved modeling procedure.
- **The deterministic pre-upload validator** determines whether a proposed submission file is technically eligible for upload.
- **Challenge-derived performance evidence** has zero model-development, model-selection, or technical-defect-investigation authority.
- **The final challenge result** is prospective external evaluation evidence after the final model and entry have been selected and frozen.

If approved, this amendment supersedes Revision 3 only where Revision 3 permits bounded leaderboard-informed CYP development. Revision 3's authorization of an early technical pipeline-shakeout submission remains in force.

#### Submission track and TDI scope

The project submission track is **Regression Prediction**, covering direct-inhibition pIC50 predictions for:

- CYP1A2;
- CYP2C9;
- CYP2D6;
- CYP3A4.

The optional **time-dependent inhibition (TDI) classification track is deliberately deferred**.

TDI is not required for the early pipeline-shakeout submission or the core November 3 CYP deliverable. It may be reconsidered only as separately approved stretch scope and must not jeopardize the direct-inhibition regression submission or required Method Report Link.

This retains Revision 3's distinction between direct-inhibition pIC50 regression as the core track and TDI classification as stretch scope.

#### Prediction-manifest prerequisite

No submission file may enter pre-upload validation until a **frozen prediction manifest** exists for the exact predictions contained in that file.

For every proposed submission, the prediction manifest must identify at minimum:

- model architecture;
- frozen model configuration;
- training seed;
- producing checkpoint path or immutable checkpoint identifier;
- producing checkpoint SHA-256;
- prediction-generation code/version and relevant provenance;
- frozen official challenge-test input identity and SHA-256;
- molecule-identity mapping;
- CYP endpoint mapping;
- raw prediction artifact identity and SHA-256;
- relationship between the raw prediction artifact and the proposed submission file.

The manifest establishes which authentic model outputs are being submitted.

Every upload record must identify the exact prediction manifest and producing checkpoint SHA-256 associated with that entry.

#### Organizer-facing submission identity and form

The live OpenADMET CYP Space requires:

- an existing Hugging Face username; and
- a prediction file.

The Space checks the supplied Hugging Face username for existence. Login through the submission form is not required.

The project must use **one Hugging Face account for the team** throughout challenge participation. Alternative accounts may not be used to circumvent the one-team-entry rule, submission rate limit, or replacement mechanics.

The track selected for this project is:

**Regression Prediction.**

The Hugging Face username used for each upload must be recorded as submission provenance.

#### Accepted prediction-file contract

For the Regression Prediction track, the live Space accepts `.csv` or `.parquet`.

The proposed upload must contain:

- exactly **750 data rows**;
- exactly **six columns**;
- the two required molecular-identity columns;
- all four direct-inhibition prediction columns;
- finite prediction values for all four direct-inhibition endpoints;
- the organizer-specified **case-sensitive** column names.

The project's required six-column schema and order are:

1. `SMILES`
2. `Molecule_Name`
3. `CYP1A2_pIC50_direct_inhibition`
4. `CYP2C9_pIC50_direct_inhibition`
5. `CYP2D6_pIC50_direct_inhibition`
6. `CYP3A4_pIC50_direct_inhibition`

The organizer's published direct-inhibition submission example and current live-Space/FAQ requirements are the external specification references.

The project intentionally imposes stricter identity and ordering requirements than the live Space handler where necessary to prevent technically accepted but scientifically misaligned submissions.

#### Exact submission identity and alignment contract

Every proposed Regression Prediction upload must be validated against three frozen artifacts:

1. the **official organizer-provided 750-compound challenge test file**, which defines the authoritative submission-row universe and row ordering;
2. the **frozen prediction manifest and referenced raw prediction artifact**, which define which prediction belongs to each molecule and CYP endpoint;
3. the **proposed submission file**, which is the exact file intended for upload.

##### Molecule identity

For every row position `i=1,\ldots,750`:

- `Molecule_Name` in the proposed submission must exactly equal `Molecule_Name` in row `i` of the frozen official challenge test file;
- `SMILES` in the proposed submission must exactly equal `SMILES` in row `i` of the frozen official challenge test file as the organizer-provided string.

No canonicalization, normalization, salt handling, fragment selection, neutralization, tautomer conversion, stereochemistry manipulation, or other molecular transformation may be used to make mismatching identity strings agree.

The complete ordered `Molecule_Name` vector and complete ordered `SMILES` vector must each be exactly identical between the proposed submission and the frozen official test input.

The validator must additionally require:

- exactly 750 `Molecule_Name` values;
- no missing `Molecule_Name`;
- no missing challenge row;
- no additional challenge row;
- no substituted challenge identity;
- no duplicated row introduced relative to the official test file;
- no row reordering relative to the official test file.

##### Prediction identity

For every molecule, each submitted prediction must equal the authentic prediction assigned to that same `Molecule_Name` and endpoint in the frozen raw prediction artifact referenced by the prediction manifest.

The endpoint mappings are exactly:

- `CYP1A2_pIC50_direct_inhibition` → CYP1A2 direct-inhibition prediction;
- `CYP2C9_pIC50_direct_inhibition` → CYP2C9 direct-inhibition prediction;
- `CYP2D6_pIC50_direct_inhibition` → CYP2D6 direct-inhibition prediction;
- `CYP3A4_pIC50_direct_inhibition` → CYP3A4 direct-inhibition prediction.

Prediction alignment must first be compared **by molecule identity and endpoint**, not merely by row position.

After identity-based prediction alignment passes, the validator must independently verify that the proposed submission rows occur in the exact official test-file order.

All **3,000 predictions**—750 molecules × four endpoints—must be finite numeric values.

##### Identity/alignment PASS condition

Identity and alignment validation passes only if all required comparisons succeed:

- 750/750 ordered `Molecule_Name` matches;
- 750/750 ordered organizer-provided `SMILES` matches;
- exact six case-sensitive column names;
- exact project-required column order;
- 3,000/3,000 molecule × endpoint prediction associations match the frozen prediction artifact;
- 3,000/3,000 prediction values are finite;
- zero missing challenge rows;
- zero additional challenge rows;
- zero substituted identities;
- zero introduced duplicate rows;
- zero reordered challenge rows.

The validation artifact must record these counts explicitly rather than only emitting a generic PASS.

##### Identity/alignment mismatch behavior

Any mismatch causes **pre-upload validation failure**.

On failure:

- no upload is authorized;
- the proposed submission file is preserved unchanged;
- the mismatch is recorded with row position, field or endpoint, expected identity/value relationship, and observed identity/value relationship as applicable;
- the validator must not repair the file automatically;
- the failure may trigger a technical investigation because it arose from permitted pre-upload technical evidence;
- any correction must satisfy the verified-technical-defect carve-out below;
- a corrected file must undergo a completely new validation run and receive its own PASS artifact before upload.

Authentic prediction values may never be modified merely to obtain challenge acceptance.

#### Mandatory pre-upload validation

Every proposed upload—including an early pipeline-shakeout submission—must pass deterministic pre-upload validation.

The validator must compare the proposed submission against:

1. the current organizer submission specification and live-Space/FAQ requirements;
2. the organizer's published direct-inhibition submission example/schema;
3. the frozen official 750-compound challenge test input;
4. the frozen prediction manifest and referenced raw prediction artifact.

The validator must verify at minimum:

- permitted file type;
- exact row count;
- exact column count;
- exact case-sensitive headers;
- exact project-required column order;
- exact test-set molecule identities;
- exact organizer-provided SMILES strings;
- exact official test-file row ordering;
- no missing, additional, substituted, or introduced duplicate challenge identities;
- correct prediction-to-molecule mapping;
- correct prediction-to-CYP-endpoint mapping;
- 3,000 finite regression predictions;
- consistency with the frozen raw prediction artifact;
- consistency with the producing checkpoint and prediction manifest;
- frozen-input and candidate-output hashes.

The live Space handler's acceptance is **not** a substitute for these checks.

The current Space handler does not enforce exact column order or verify row identity against the official challenge test input. The project pre-upload validator is therefore the mandatory control for both properties.

A submission file that fails validation is not authorized for upload.

The validator must produce and preserve a PASS/FAIL artifact identifying:

- organizer-specification references;
- frozen official test-input identity and hash;
- prediction-manifest identity;
- producing checkpoint hash;
- individual validation results and counts;
- SHA-256 of the exact proposed submission file.

Only the exact file whose hash received PASS may be uploaded.

#### Near-constant prediction rejection

The live Space handler rejects near-constant predictions when prediction standard deviation is below `0.01`.

This challenge-side validation rule must never become an optimization target.

If authentic frozen model outputs fail this requirement:

- stop the submission attempt;
- preserve and report the failure;
- do not add noise;
- do not rescale predictions merely to increase their variance;
- do not perturb predictions;
- do not transform predictions merely to satisfy the handler;
- do not substitute another model on the basis of the challenge-side rejection alone.

Predictions must **never be modified merely to pass the near-constant-output check**.

Any scientific response to genuinely degenerate model output requires an independently justified development decision based on authorized internal evidence.

#### Unified definition of prohibited challenge-performance evidence

For this decision, **prohibited challenge-performance evidence** means any information whose content depends on submitted predictions' performance against blinded challenge outcomes.

This includes:

- live leaderboard score;
- live leaderboard rank;
- relative leaderboard position;
- performance tier;
- per-isoform challenge performance, if exposed;
- aggregate challenge performance;
- changes in score, rank, tier, or relative position after a submission;
- comparisons with another team's challenge performance;
- any other feedback whose information content depends on prediction performance against blinded challenge outcomes.

Prohibited challenge-performance evidence has **zero authority** to:

- select or reject a model;
- choose Chemprop versus AttentiveFP;
- choose model architecture;
- choose hyperparameters;
- choose regularization;
- choose preprocessing;
- choose calibration;
- choose a training seed;
- choose a checkpoint;
- choose ensemble membership;
- choose ensemble weights;
- choose the final-training procedure;
- continue, stop, prioritize, deprioritize, or reopen a modeling branch;
- trigger investigation of a possible submission defect;
- support or strengthen a hypothesis that a submitted file is technically defective;
- determine or influence how a technical defect is corrected.

A suspiciously high, low, improved, worsened, or otherwise unexpected challenge result therefore **cannot even trigger inspection of the submission artifacts for a technical defect**.

This definition applies everywhere in this decision whenever **prohibited challenge-performance evidence** is referenced.

Organizer-generated technical validation/error information is not prohibited challenge-performance evidence when it reports only file validation, schema, account, rate-limit, upload, processing, receipt, or other technical submission state and contains no blinded-performance information.

#### Early-submission non-adaptivity firewall

After any challenge upload, prohibited challenge-performance evidence must not enter:

- model development;
- model selection;
- final-entry selection;
- submission-defect investigation;
- technical correction.

Such information may be preserved as external-evaluation provenance but remains outside development and selection authority.

Technical submission-state information—such as whether an upload was received, whether validation succeeded, or whether the organizer generated a technical error—is governed by the technical-defect provisions below and is not prohibited merely because it originates from the organizers.

#### Narrow verified-technical-defect carve-out

A technical investigation or correction may be triggered only by **permitted technical evidence**:

- the proposed or submitted file itself;
- its frozen prediction manifest;
- its frozen raw prediction artifact;
- the frozen official 750-compound challenge test input;
- the current organizer submission specification;
- the project's preserved pre-upload validator output; or
- an automated organizer technical validation/error message, including technical validation/error logs posted in Discord `#cyp-challenge-submissions`.

Organizer-generated technical error logs are permitted to trigger investigation because they report submission validation or processing failures rather than blinded model performance.

The technical evidence must identify, or permit independent demonstration of, a concrete submission defect.

Permitted defects include, for example:

- incorrect row identity;
- incorrect row ordering;
- incorrect target association;
- incorrect target ordering;
- incorrect headers;
- incorrect serialization;
- incorrect file schema or formatting;
- concrete validation or processing failures identified by the organizer's technical submission system.

**Prohibited challenge-performance evidence cannot trigger an investigation, constitute evidence for a defect, strengthen a defect hypothesis, or influence its correction.**

Any correction must be restricted to repairing the independently verified technical defect.

Authentic scientific prediction values may not be altered. Prediction values may change position only when necessary to restore their already-established association with the correct molecule or endpoint. Serialization may change only as necessary to satisfy the independently verified technical specification.

The following are not technical corrections:

- retraining;
- model reselection;
- checkpoint reselection;
- recalibration;
- ensembling;
- prediction adjustment;
- score-driven transformation;
- replacement by another model.

The original file, permitted technical evidence, any organizer technical error log, original prediction manifest, raw prediction artifact, corrected file, exact correction, validator artifacts, hashes, and complete submission history must all be preserved.

#### Submission rate, account, and replacement contract

The live Space permits **one submission per 12 hours**.

Every upload therefore consumes a 12-hour submission window.

Submission attempts must be planned so that at least 12 hours separate uploads, including the final replacement submission.

The project must use **one Hugging Face account per team**.

Alternative accounts may not be used to bypass the submission rate limit or one-entry rule.

Only the **latest valid submission** counts as the active team entry.

#### Submission receipt and technical acceptance verification

The immediate on-screen **“received”** message is not sufficient evidence that the entry has been accepted as a valid challenge submission.

After upload, the project must verify the automated response in Discord channel `#cyp-challenge-submissions`, expected within approximately two hours.

That response may consist of:

- an automated receipt confirming successful submission processing; or
- an automated technical validation/error log identifying a submission-processing defect.

A technical validation/error log is permitted evidence under the narrow technical-defect carve-out and has no model-performance or model-selection authority.

The submission record must preserve:

- submission timestamp;
- Hugging Face username;
- selected track;
- submitted-file SHA-256;
- prediction-manifest identity;
- producing checkpoint SHA-256;
- pre-upload validator PASS artifact;
- on-screen acknowledgement, if retained;
- automated Discord receipt or technical error log;
- Discord response timestamp.

Failure to obtain the expected automated response is a **submission-state problem**, not evidence about model quality.

Investigation of receipt or transport status may inspect permitted technical evidence but may not use prohibited challenge-performance evidence.

#### Method Report Link and final-leaderboard eligibility

The comprehensive model report is a separate mandatory final-eligibility deliverable.

For the live Space, the report is supplied through a **Method Report Link**: a reachable `https://` URL entered in the submission form.

The final report must therefore be hosted at an accessible HTTPS URL before the challenge deadline.

Revision 3 records:

> “A missing model report excludes the entry from the final leaderboard.”

The final challenge deadline is:

**November 3, 2026, 23:59 UTC = Tuesday, November 3, 2026, 3:59 PM Pacific (PST).**

Revision 3 records:

> “In my America/Los_Angeles timezone, that is **Tuesday, November 3 at 3:59 PM PST**”

For final-leaderboard eligibility, the final active prediction entry and reachable Method Report Link must satisfy the organizer's requirements by that deadline.

The Method Report Link is a separate eligibility requirement from prediction-file validation. A technically valid prediction file alone does not establish final-leaderboard eligibility.

#### First-upload declarations reserved for user decision

Before the first upload, the following live-Space form choices remain explicitly reserved for user decision:

- whether the entry is anonymous;
- if anonymous, the alias to use;
- the proprietary-data declaration/checkbox;
- the open-source declaration/checkbox.

The submission pipeline must not infer or select these values automatically.

The selected values must be recorded as part of submission provenance.

#### Scope of an early pipeline-shakeout submission

An early submission may establish only that:

- a frozen prediction manifest exists;
- the exact candidate submission file passes the project validator;
- the selected Hugging Face username is recognized;
- the Regression Prediction track and required form fields function;
- the Space accepts the technical upload;
- the organizer's automated receipt or technical validation response is generated;
- the complete pipeline can carry an internally selected model's authentic predictions through to a technically valid external entry.

An early submission does **not** establish that the submitted model:

- is preferable to another model;
- is competitive;
- is sufficiently accurate;
- should be retained;
- should replace another model;
- should become the final challenge entry.

Any score, rank, tier, or other prohibited challenge-performance evidence produced by that submission remains outside development and selection authority.

#### Relationship to Revision 3

Revision 3 authorizes an early pipeline-shakeout submission and states that live leaderboard feedback may be used as a bounded development signal.

This amendment, if approved, **narrows that authority**.

The early technical pipeline-shakeout remains authorized, but challenge-derived performance information loses all model-development, model-selection, and technical-defect-investigation authority.

Revision 3's other challenge requirements—including direct-inhibition regression priority, TDI as stretch scope, one team identity, final submission, and comprehensive model report—remain unchanged except where this amendment specifies stricter technical controls.

#### Governing principle

The blind CYP challenge is preserved as prospective external evidence by preventing challenge-derived performance information from becoming another tuning or model-selection dataset.

The project separates three functions:

**Internal evidence chooses the model.**

**The pre-upload validator proves the file.**

**The challenge evaluates the frozen entry.**

Technical defects may be investigated and corrected only from independently permitted technical evidence. Blinded challenge performance cannot create, trigger, strengthen, or resolve a technical-defect hypothesis.

#### Revisit when

Revisit this submission contract only if:

- the organizers change the live-Space submission specification, validation behavior, rate limit, track structure, account requirements, Method Report Link requirements, or deadline;
- the official 750-compound test input or required submission schema changes;
- an organizer-generated technical error reveals a previously undocumented submission requirement; or
- a separately approved decision explicitly amends the non-adaptivity firewall.

Any such change must be documented before it affects a subsequent submission.

# D004 — C5/C6 Stock-Chemprop Seed-Replication Decision

**Decision date:** 2026-10-13  
**Status:** Approved and frozen

## Decision

The project will perform a validation-only seed-replication experiment to determine whether the observed validation advantages of the **C5** and **C6** stock-loss Chemprop configurations over stock C0 persist across training-seed stochasticity.

This experiment does not reopen the completed stock-versus-task-balanced loss decision. Stock masked multitask MSE remains the retained loss function.

The only decision this experiment may change is whether **C5 and/or C6 replaces C0 as the stock-loss Chemprop candidate carried forward for downstream comparison with AttentiveFP and possible final model selection**.

It cannot alter D001, D002, CYP-003/Step-3, the retained stock-loss decision, or D003.

## Configurations under replication

The relevant existing configurations are:

- **C0:** message-passing depth 3; message hidden dimension 300; FFN hidden dimension 300; one FFN layer; dropout 0.0; maximum learning rate 0.001.
- **C5:** message-passing depth 3; message hidden dimension 300; FFN hidden dimension 300; two FFN layers; dropout 0.10; maximum learning rate 0.001.
- **C6:** message-passing depth 3; message hidden dimension 500; FFN hidden dimension 500; two FFN layers; dropout 0.10; maximum learning rate 0.001.

The original seed-`20261001` validation macro ST-RAE results were:

- C0 stock: `0.684556823058`
- C5 stock: `0.672421`
- C6 stock: `0.670208`

These observations motivate replication but do not by themselves establish that C5 or C6 should replace C0.

## Seeds and existing controls

Use exactly the five training seeds previously prespecified for CYP-002:

```text
20261001
20261002
20261003
20261004
20261005
```

These are inherited directly from the frozen CYP-002 five-seed replication protocol.

The preserved C5 and C6 seed-`20261001` runs are reused and are not rerun unless an integrity failure invalidates an existing artifact.

The existing stock-C0 runs at all five seeds are likewise reused.

Therefore, the experiment requires:

- four new C5 stock fits at seeds `20261002`–`20261005`;
- four new C6 stock fits at seeds `20261002`–`20261005`;
- **eight new scientific training fits total**.

No new C0 training is required.

## Same-seed paired comparison

For each candidate `j\in\{C5,C6\}` and training seed `s`, define the validation advantage:

```latex
A_{j,s}
=
ST\!-\!RAE_{C0,s}
-
ST\!-\!RAE_{j,s}.
```

Lower ST-RAE is better. Therefore:

- `A_{j,s}>0`: candidate `j` beats C0 at that seed;
- `A_{j,s}=0`: tie;
- `A_{j,s}<0`: C0 beats candidate `j`.

Every candidate result is compared with the **existing C0 result generated at the same training seed**.

The experiment does not substitute the five-seed C0 mean for these same-seed controls.

The authoritative existing C0 validation values are:

```text
20261001    0.684556823057850
20261002    0.680145541646839
20261003    0.690064499896603
20261004    0.696088668668752
20261005    0.676340834323393
```

## Required reporting

For C5 versus C0 and C6 versus C0 separately, report:

- all five paired advantages `A_{j,s}`;
- mean paired advantage;
- median paired advantage;
- sample SD of the five paired advantages;
- number of seeds favoring the candidate;
- number of seeds favoring C0;
- five-seed candidate mean validation macro ST-RAE;
- five-seed C0 mean validation macro ST-RAE;
- per-isoform validation ST-RAE;
- paired 95% bootstrap confidence interval for the mean validation advantage.

The approved CYP-arm evaluation amendment requires model comparisons to report an effect size with a 95% bootstrap confidence interval.

## Paired-seed bootstrap

For each candidate separately, the bootstrap unit is the **paired training seed**.

The observed five-element vector is:

```latex
(A_{j,1},A_{j,2},A_{j,3},A_{j,4},A_{j,5}).
```

For each bootstrap draw, sample **five seed indices with replacement** from the fixed five-seed set.

Whenever a seed index is sampled, its already-computed paired advantage `A_{j,s}` is carried as one indivisible observation. C0 and candidate scores are never resampled independently.

For bootstrap draw `b`:

```latex
\bar A_j^{*(b)}
=
\frac{1}{5}
\sum_{r=1}^{5}
A_{j,s_r^{*(b)}}.
```

Use:

```text
bootstrap draws       10,000
sampling              paired seeds with replacement
observations/draw     5
statistic             mean paired validation advantage
confidence interval   95% percentile
```

The analysis RNG seed must be fixed prospectively before the bootstrap is executed, must be distinct from the five training seeds, and must be recorded with the analysis artifacts.

The percentile interval is:

```latex
[
Q_{0.025}(\bar A_j^*),
Q_{0.975}(\bar A_j^*)
].
```

Define:

```latex
LCB(A_j)=Q_{0.025}(\bar A_j^*).
```

The use of 10,000 paired bootstrap draws and a 95% percentile interval follows the already-frozen CYP-002 bootstrap precedent; the experimental unit here is changed appropriately to the five paired training-seed replicates.

## Candidate-specific seed variability

For candidate `j`, define:

```latex
SD_{\mathrm{seed},j}
=
SD(A_{j,1},A_{j,2},A_{j,3},A_{j,4},A_{j,5}).
```

This is the sample SD of the **C0-versus-candidate paired validation advantages**.

The previously frozen numerical value

```text
0.007094968910757
```

is not reused as the C5/C6 threshold because it was specifically measured from the stock-versus-task-balanced contrast.

The prior CYP-002 preregistration established the methodological principle:

```latex
LCB(\Delta_{\mathrm{test}})>SD_{\mathrm{seed}}
```

for an observed improvement to displace the incumbent.

D004 retains that principle while estimating the stochastic scale from the correct C0-versus-C5 or C0-versus-C6 contrast.

## Frozen decision rule

C5 displaces C0 only if:

```latex
\boxed{
LCB(A_{C5})>SD_{\mathrm{seed},C5}
}
```

C6 displaces C0 only if:

```latex
\boxed{
LCB(A_{C6})>SD_{\mathrm{seed},C6}
}
```

Otherwise that candidate does not displace C0.

Failure to clear this rule means **insufficient evidence to replace C0**. It does not establish equivalence and does not establish that the candidate is intrinsically worse.

C5 and C6 are adjudicated independently.

If neither clears the rule, C0 remains the stock-loss Chemprop candidate.

If exactly one clears the rule, that configuration replaces C0 as the stock-loss Chemprop candidate.

If both clear the rule, D004 does **not** select between C5 and C6. A C5-versus-C6 choice would require a separately prospectively specified selection rule before either can be declared the final optimized Chemprop candidate.

## Conservatism at five seeds

The frozen rule is deliberately conservative at `n=5`.

Only five paired training-seed effects are observed. Consequently:

- the empirical seed distribution is sparsely sampled;
- the sample SD is itself uncertain;
- the paired-seed bootstrap can resample only the five observed effects and cannot characterize behavior at unobserved training seeds;
- the 2.5th-percentile lower bound must nevertheless exceed an entire sample SD before the incumbent is displaced.

Thus the rule requires substantially more than a positive mean advantage or a majority of favorable seeds. It requires the lower tail of the estimated mean-effect distribution to remain larger than the observed scale of between-seed variation.

The CYP-002 record already limits interpretation of five-seed variability accordingly:

> “The five-seed `SD_seed` is an empirical sample SD across the five prespecified seeds, not an exhaustive characterization of all possible stochastic variation.”

D004 makes the same limitation for the C0-versus-C5 and C0-versus-C6 contrasts.

## Scientific interpretation boundary

D004 evaluates **whole configurations**.

It is not a factorial hyperparameter-ablation experiment.

C5 changes both:

- FFN depth: 1 → 2;
- dropout: 0.0 → 0.10.

Therefore, even if C5 reproducibly beats C0, D004 cannot establish whether the improvement is caused by:

- additional FFN depth;
- dropout;
- their interaction;
- or another consequence of the joint configuration change.

C6 makes the same FFN-depth and dropout changes and additionally changes:

- message hidden dimension: 300 → 500;
- FFN hidden dimension: 300 → 500.

Therefore C6 versus C0 cannot separately identify the effects of width, FFN depth, dropout, or their interactions.

C6 versus C5 also jointly changes both message width and FFN width and therefore cannot isolate either width effect.

The authorized claim is limited to whether **C5 and/or C6 as complete configurations reproducibly improves validation performance over C0 under the five prespecified training seeds**.

## Evaluation boundary

D004 is **validation-only**.

The 736-compound held-out internal-test partition must not be accessed for this experiment.

The 750-compound blinded OpenADMET challenge set and all D003-prohibited challenge-performance evidence must not enter fitting, evaluation, selection, interpretation, or investigation of the D004 scientific result.

## Runtime qualification and Slurm gate

Historical production timings on the original `gpu-dev1` NVIDIA L40S were:

- C5 stock: **82.06 seconds per fit**;
- C6 stock: **66.96 seconds per fit**. 

Using those configuration-specific historical measurements:

- four new C5 fits extrapolate to approximately **5.47 minutes**;
- four new C6 fits extrapolate to approximately **4.46 minutes**;
- eight new fits extrapolate to approximately **9.93 minutes of serial scientific training** under the historical L40S environment.

These historical measurements do not qualify CoreHPC runtime.

Before the Slurm production gate, execution time must be qualified with **one direct interactive benchmark run on the actual target CoreHPC GPU and runtime environment**.

The CoreHPC benchmark must **never be submitted as a Slurm job**.

Its observed wall time is used only to:

- estimate the eight-fit CoreHPC production runtime;
- select an appropriate Slurm wall-time request;
- verify that the intended production execution is operationally reasonable.

The interactive benchmark has no additional model-selection authority.

Its scientific output must not be used as an extra replicate or additional evidence unless it is itself one of the prespecified D004 seed/configuration fits executed under the frozen scientific contract.

Full Slurm production is authorized only after the direct interactive benchmark is recorded and the extrapolated production requirement is reviewed.

## Governing principle

D004 asks one narrow question:

**Do the C5 and/or C6 stock-loss Chemprop configurations retain enough of their observed validation advantage over C0 across the same five training seeds to justify replacing C0 as the downstream Chemprop candidate?**

The experiment measures configuration-level reproducibility, not individual hyperparameter causality.

The incumbent changes only when the candidate's paired validation effect remains large relative to its own observed training-seed variability under the prospectively frozen rule.

## Revisit when

Revisit D004 only if:

- an integrity failure invalidates an existing C0, C5, or C6 artifact used by the experiment;
- the frozen validation split, ST-RAE implementation, Chemprop implementation, or scientific configuration changes before execution;
- the direct CoreHPC benchmark identifies an execution incompatibility requiring a scientific rather than mechanical change;
- both C5 and C6 clear the frozen rule and a separate prospective C5-versus-C6 selection decision is therefore required; or
- a separately approved decision explicitly supersedes this experiment.

# D005 — Bounded Post-D004 Chemprop Search

**Decision date:** October 14, 2026  
**Status:** APPROVED AND FROZEN

## Objective and scope

D005 is a prospective, validation-only search around C5 using **stock masked multitask MSE**.

D004 remains closed and unmodified. C0 remains the baseline of record unless a D005-eligible configuration clears the D005 rule.

Only two factors may vary:

- dropout: `0.00` or `0.10`
- FFN layers: `1` or `2`

Everything else remains frozen at the shared C0/C5 settings: message-passing depth 3, message width 300, FFN width 300, max LR 0.001, LR schedule, batch size, epoch limit, early stopping, preprocessing, validation metric, and other training machinery.

No width, message-passing-depth, learning-rate, or weight-decay search is authorized.

The protected 736-compound internal test and 750-compound blinded challenge remain untouched.

## Grid and seeds

| Configuration | Dropout | FFN layers | Evidence |
|---|---:|---:|---|
| C0 | 0.00 | 1 | existing baseline |
| C5 | 0.10 | 2 | existing five-seed D004 results |
| D005-A | 0.00 | 2 | 5 new fits |
| D005-B | 0.10 | 1 | 5 new fits |

Seeds are exactly:

`20261001, 20261002, 20261003, 20261004, 20261005`

Therefore **10 new fits** are required. C0 and C5 are not rerun.

C5 is eligible to replace C0 under D005. Its D004 five-seed results are **reused under this new prospective D005 rule**. D004 itself remains closed and unmodified, but C5's evidence is therefore **not fresh D005-generated data**. This selection-informed reuse must accompany interpretation of any C5 D005 result.

Before execution, manifests must verify that:

- D005-A differs from C5 in **exactly one** searched setting: dropout `0.10 -> 0.00`;
- D005-B differs from C5 in **exactly one** searched setting: FFN layers `2 -> 1`;
- all other scientific settings equal C5 exactly.

## Runtime and execution

Interactive `gpu-dev1` or interactive CoreHPC only.

Historical C5 fits were approximately 67–91 seconds. Use approximately **90 seconds per new fit** for planning.

Ten new fits therefore require approximately:

`10 × 90 s = 900 s = 15 minutes`

Reserve approximately 20 minutes including manifest and integrity checks. Record actual wall time for every fit.

## D005 selection rule

For candidate `j` and seed `s`:

`A(j,s) = ST-RAE(C0,s) - ST-RAE(j,s)`

Positive values favor the candidate.

The eligible family is exactly:

`{C5 vs C0, D005-A vs C0, D005-B vs C0}`

Use a **0.05 one-sided familywise error budget**. This is the overall Type-I error budget for the three predeclared candidate-vs-C0 claims; using 0.025 familywise would impose additional conservatism for which D005 has no separate justification.

Bonferroni arithmetic:

`per-comparison alpha = 0.05 / 3 = 0.0166666667`

Therefore, for each candidate, use the **1.66666667th percentile** of its paired-seed bootstrap distribution as the multiplicity-adjusted lower confidence bound.

For each candidate:

- bootstrap unit = paired training seed;
- sample five seed indices with replacement;
- preserve C0/candidate pairing;
- statistic = mean paired advantage;
- 10,000 draws;
- analysis RNG seed fixed prospectively before execution.

**Displacement criterion:**

`adjusted LCB(A_j) > 0`

This is deliberately **looser than D004's `LCB > SD_seed,j` rule**. It is acceptable here only because D005 asks the narrower model-selection question of whether a predeclared candidate shows a multiplicity-controlled positive validation advantage over C0. D005 does **not** interpret `LCB > 0` as demonstrating an improvement larger than seed variability or as establishing practical materiality.

If no candidate clears, retain C0.

If exactly one clears, that candidate replaces C0.

If multiple candidates clear, select the candidate with the **largest multiplicity-adjusted LCB**. If the largest adjusted LCB is exactly tied, retain C0 rather than introduce an unregistered tie-breaker.

## Failure rule

For any failed or interrupted new fit:

1. preserve the failed attempt and its artifacts;
2. rerun the **same configuration and same seed** under the frozen D005 settings in a new run directory;
3. use the successful rerun as that seed's evidence.

No alternate seed, configuration, imputation, neighboring run, or other substitution is permitted.

## Interpretation limits

The 2×2 grid can compare dropout at each tested FFN depth, FFN depth at each tested dropout, and describe their interaction within these four settings.

It cannot identify optimal values outside dropout `{0.00, 0.10}` or FFN layers `{1, 2}`, and cannot separate or estimate effects of width, message-passing depth, learning rate, weight decay, or other frozen parameters.

D005 is **selection-informed**: C5 motivated this local search, and C5 itself reuses already-observed D004 data. Multiplicity correction addresses the three formal candidate-vs-C0 comparisons but does not erase that historical selection process. Claims must therefore remain bounded to this post-D004 validation search.

### Bootstrap RNG implementation

Before bootstrap execution, the deterministic implementation is frozen as follows.

NumPy's Generator API is initialized exactly once:

`rng = np.random.default_rng(20261015)`

Candidates consume that single RNG stream in this fixed order:

`C5`, `D005-A`, `D005-B`

For each candidate, exactly one index matrix is generated by:

`rng.integers(0, 5, size=(10000, 5))`

Rows are bootstrap draws and columns are the five sampled paired-training-seed indices. The resulting index matrix is applied to that candidate's five same-seed paired advantages.

The RNG is not reinitialized between candidates, and candidates do not share a common index matrix.

This implementation choice resolves an otherwise unspecified random-stream allocation while preserving D005's frozen scientific design: five paired seed indices sampled with replacement per draw, 10,000 draws per candidate, and the mean paired advantage as the bootstrap statistic. It is frozen before any D005 bootstrap draw is generated and may not be changed in response to results.

## Governing principle

D005 may replace C0 only through the prospectively frozen, multiplicity-controlled validation rule above. It spends no protected-test or blind-challenge evidence.

## Revisit when

Revisit after the ten authorized new fits and frozen D005 analysis are complete, or if an execution/integrity failure prevents completion.

# D006 — Joint Chemprop Hyperparameter Optimization and Disclosed Internal-Test Evaluation

**Decision date:** 2026-10-14  
**Status:** APPROVED — execution remains blocked on the open items identified under *Revisit when*

## Decision

D006 authorizes one joint Chemprop 2.3.1 Bayesian/TPE hyperparameter search using the existing frozen training/validation split, followed by a single preregistered advancement decision against C0 on validation.

Only if the selected search configuration strictly beats C0 at that advancement gate may D006 proceed to a five-seed paired comparison on the existing 736-compound internal test.

The internal test is not fresh. It was previously used under D001/D002 for the C0 stock-versus-task-balanced comparison. That prior exposure must be disclosed in D006 and in any resulting writeup.

D003 remains unchanged. No blinded OpenADMET challenge data, score, rank, tier, leaderboard result, or other challenge-derived performance feedback may enter D006 training, hyperparameter selection, debugging, final internal-test adjudication, or methodological adaptation.

Descriptors, ensembling, and pretrained encoders are outside D006.

## Existing evidence boundary

D006 uses the existing frozen CYP-002 molecular universe and split:

- training: 3,433 compounds;
- validation: 736 compounds;
- internal test: 736 compounds.

The 736 validation compounds drive hyperparameter selection.

The 736 internal-test compounds were already accessed once under D001/D002. The recorded C0 results were:

- stock masked multitask MSE: macro ST-RAE `0.705435453184784`;
- task-balanced masked multitask MSE: macro ST-RAE `0.705530217573275`.

C0 stock was retained.

No fresh labeled evaluation population is available in the current record.

Accordingly, a D006 final evaluation is explicitly a **disclosed reused-internal-test comparison**, not a first-look or untouched internal validation.

The current record contains only one C0 stock internal-test evaluation, not five C0 test evaluations across training seeds. Therefore, if D006 reaches its final phase, the required five-seed C0 test results must be produced alongside the tuned configuration.

No test-result-driven retry, tuning, configuration substitution, or further model selection is permitted after D006 accesses the internal test.

## Search method

D006 uses one joint Bayesian/TPE hyperparameter search.

The search uses stock masked multitask MSE only. D001/D002's task-balanced loss is not reopened.

The search RNG seed is frozen prospectively as:

`20261016`

## Search space

The search space follows the installed Chemprop 2.3.1 hpopt implementation:

| Setting | D006 search space |
|---|---|
| Message-passing depth | integers `2–6` |
| FFN layers | integers `1–2` |
| Dropout | categorical `[0.0] × 8` plus `0.05, 0.10, ..., 0.40` |
| Message hidden width | `300` upward in increments of `100`; production ceiling **NOT APPROVED — pending benchmark** |
| FFN hidden width | `300` upward in increments of `100`; production ceiling **NOT APPROVED — pending benchmark** |
| Batch size | `{16, 32, 64, 128, 256}` |
| Maximum learning rate | log-uniform `1e-4–1e-2` |

Installed-source qualification established that the native Chemprop/Ray width support extends through `2400` inclusive. `2400` is therefore the native boundary available to the compute benchmark; it is not yet the approved production width ceiling.

Weight decay is **not searched: no stock support** in the relevant Chemprop 2.3.1 train/hpopt path. Adding it would require custom scientific implementation outside D006.

The existing CYP-002 configuration and canonical-manifest interfaces already represent all seven searched parameters. D006 requires one generic dynamic trial-configuration adapter so sampled values can enter the existing CYP-002 manifest/model/training pathway. It does not require seven independent scientific model changes.

D006 retains the existing CYP-002 model construction, frozen split routing, stock masked multitask loss, target processing, validation ST-RAE, deterministic training-seed plumbing, checkpointing, and manifest semantics.

## Search-controller and environment contract

The preserved CYP-002 environment does not contain Ray or HyperOpt and must not be modified to add them.

D006 therefore uses a separate search-controller environment for proposal generation and search state. The controller has no authority to train models, process molecular targets, calculate ST-RAE, access internal-test outcomes, or access blinded-challenge performance information.

All scientific model fitting and validation evaluation occur through the preserved CYP-002 pathway.

The controller interaction is sequential:

`controller proposal -> CYP-002 evaluation at both search seeds -> mean validation macro ST-RAE -> controller -> next proposal`

The only performance objective returned to the controller is:

`mean(validation macro ST-RAE at seeds 20261017 and 20261018)`

Lower is better.

No per-isoform result, internal-test result, challenge result, or other auxiliary performance information is supplied to the controller for proposal generation.

### Controller environment

The separate controller environment uses:

- Python `3.12.14`;
- Ray `2.56.1`;
- HyperOpt `0.3.0`;
- setuptools `81.0.0`;
- NumPy `2.5.4`;
- Pydantic `2.14.1`;
- `idna==3.20`;
- `click==8.5.0`.

During qualification, Python user-site visibility initially masked the absence of `idna==3.20` and `click==8.5.0` from the controller environment. Both dependencies were installed into the controller environment with user-site access disabled. Under `PYTHONNOUSERSITE=1`, `pip check` reports no broken requirements and Ray/HyperOpt import and construction succeed.

**Controller status: import and construction qualified under user-site isolation; trial proposal not yet exercised.**

Trial-proposal qualification may be performed as part of implementation before trial one; it has no scientific-performance authority.

### Python user-site isolation

Historical CYP-002 execution did not explicitly set `PYTHONNOUSERSITE=1`. Retrospective audit found user-site visibility enabled, but every examined scientifically consequential package resolved from the intended preserved `tripwire_cyp002` environment:

- Chemprop `2.3.1`;
- PyTorch `2.14.1+cu126`;
- Lightning `2.6.6`;
- NumPy `2.5.3`;
- pandas `3.0.6`;
- RDKit `2026.3.6`;
- SciPy `1.18.1`.

The only detected environment/user-site distribution overlap was `idna==3.20` in both locations. No examined scientific import resolved from user site. This retrospective audit does not independently reconstruct every historical process, and D001–D005 artifacts are not modified retroactively.

For all D006 controller and CYP-002 execution:

`PYTHONNOUSERSITE=1`

is mandatory.

Preflight must assert:

- `site.ENABLE_USER_SITE is False`;
- user site is absent from `sys.path`;
- consequential imports resolve from their approved environment.

D006 manifests must record user-site isolation state and resolved package paths/versions.

## HyperOpt initialization

D006's frozen search RNG seed is:

`20261016`

The controller must explicitly instantiate:

`HyperOptSearch(n_initial_points=N // 2, random_state_seed=20261016)`

where `N` is the frozen D006 production trial count.

The `N // 2` rule reproduces Chemprop 2.3.1's CLI argument-processing behavior. It must be passed explicitly because the rule is applied by Chemprop before `HyperOptSearch` construction; it is not a `HyperOptSearch` default.

`n_initial_points` is derived deterministically from `N` and is not independently tuned.

## Settings remaining fixed

The following remain frozen:

- model family: Chemprop D-MPNN;
- message-passing implementation: BondMessagePassing;
- loss: stock masked multitask MSE;
- four CYP direct-inhibition pIC50 endpoints;
- aggregation: normalized aggregation;
- aggregation norm: `100`;
- optimizer family: Adam;
- LR schedule family: NoamLR;
- initial LR: `0.0001`;
- final LR: `0.0001`;
- warmup: `2` epochs;
- activation: ReLU;
- batch normalization: false;
- maximum epochs: `50`;
- early-stopping patience: `20`;
- early-stopping minimum delta: `0`;
- validation metric: macro ST-RAE, lower is better;
- missing-target handling: masked;
- per-task target scaling fitted on training only;
- existing frozen train/validation/test assignment.

Descriptors, ensembling, pretrained encoders, and transfer learning are excluded.

## Search training seeds

Every search trial is trained at exactly two frozen training seeds:

`20261017`

`20261018`

The same two seeds apply to every trial.

Using two rather than five search seeds is an explicit compute tradeoff. It does not claim that two seeds fully characterize training stochasticity.

Neither search seed may be substituted after results are observed.

## Trial score

For trial `j`:

`V_j = mean(validation macro ST-RAE at seeds 20261017 and 20261018)`

Lower is better.

The Bayesian/TPE optimizer may use validation results from completed trials to choose subsequent hyperparameter configurations.

No internal-test or blinded-challenge information may enter this process.

## Search-trial tie rule

Each trial receives a deterministic trial index before its training results are available.

If multiple search trials have exactly the same lowest two-seed mean validation macro ST-RAE, select the tied trial with the **lowest predetermined trial index**.

No secondary performance metric is used as a tie-breaker.

## C0 validation advancement gate

C0 is the frozen baseline comparator. It is **not** a sampled Bayesian/TPE search candidate.

C0 is evaluated using the same two search training seeds:

`20261017`

`20261018`

and the same frozen training/validation compounds and validation scoring contract.

Let `T*` denote the selected search trial after application of the search-trial tie rule.

`T*` advances to the final internal-test phase if and only if:

`mean validation ST-RAE(T*) < mean validation ST-RAE(C0)`

Lower is better.

An exact tie does not advance.

If `T*` ties or performs worse than C0, **D006 terminates at validation**. The 736-compound internal test is not accessed for D006, C0 remains the scientific baseline, and no search trial receives final evaluation.

Passing this advancement gate does **not** establish that `T*` has demonstrated superiority over C0. It only authorizes the preregistered final comparison.

## Compute benchmark

Before the width ceiling or search trial count is frozen, D006 requires a compute-only benchmark.

The benchmark is performed interactively outside SLURM using the preserved Chemprop 2.3.1 environment.

The benchmark uses a small predetermined set of computationally stressful configurations spanning the prospective upper boundary, including:

- maximum message-passing depth;
- large message hidden width;
- large FFN hidden width;
- maximum FFN layer count;
- relevant batch-size extremes.

The native width boundary `2400` may be benchmarked for feasibility without thereby becoming the approved production ceiling.

Benchmark configuration selection is based solely on computational stress coverage. Validation performance from the benchmark has no search or model-selection authority.

For each benchmark fit, record actual per-fit wall time and relevant resource behavior.

Before search execution, report side by side:

- benchmark-derived per-fit planning time;
- proposed number of trials;
- two fits per trial;
- arithmetic extrapolated total compute time;
- requested execution wall time.

The extrapolated total and requested wall time must be shown separately and must not be conflated.

Historical C5 timing may be reported as prior context but does not substitute for the large-configuration benchmark.

No numerical search budget is authorized from historical timing alone.

## Width ceiling and trial count

**Message-hidden-width ceiling: NOT APPROVED — pending benchmark.**

**FFN-hidden-width ceiling: NOT APPROVED — pending benchmark.**

**Search trial count: NOT APPROVED — pending benchmark.**

After the benchmark:

1. determine the computationally feasible width ceilings;
2. consider the seven-dimensional search space and available compute budget;
3. determine a bounded trial count;
4. freeze both width ceilings and the exact trial count before trial one.

The trial count must not change in response to observed validation performance.

## Width ceiling and trial count

The D006 compute benchmark completed interactively on gpu-dev1 using GPU 1 and the preserved CYP-002 environment with `PYTHONNOUSERSITE=1`. Validation scores from the benchmark had no model-selection authority.

The benchmark results were:

| Fit | Configuration | Batch size | Epochs | Wall time (s) | Seconds/epoch | Peak GPU memory (MiB) |
|---|---|---:|---:|---:|---:|---:|
| B1 | depth 6; message width 2400; FFN width 2400; FFN layers 2 | 16 | 32 | 180.966458345 | 5.655201823 | 1587 |
| B2 | depth 6; message width 2400; FFN width 2400; FFN layers 2 | 256 | 34 | 197.555466600 | 5.810454900 | 9563 |
| B3 | depth 2; message width 300; FFN width 300; reference configuration | 64 | 50 | 85.189836988 | 1.703796740 | 757 |

All three fits completed. B1 and B2 early-stopped; B3 reached the 50-epoch cap. No fit was retried.

GPU 0 had substantial memory allocated by another process during the benchmark, but all three D006 benchmark fits ran on GPU 1. The GPU-0 allocation therefore does not qualify the benchmark timing.

For conservative production planning, B2 is the slowest observed configuration. Its measured rate is:

`5.8104549 seconds/epoch`

Extrapolated to the frozen 50-epoch cap:

`5.8104549 × 50 = 290.522745 seconds/fit`

D006 therefore freezes:

- message-hidden-width search range: `300–2400` in increments of `100`;
- FFN-hidden-width search range: `300–2400` in increments of `100`;
- search trial count: `N = 64`;
- training fits per trial: `2`;
- total planned search fits: `128`;
- conservative planning time per fit: `290.522745 seconds`;
- conservative serial search-time extrapolation: `37,186.91136 seconds = 10.3296976 hours`;
- requested execution wall time: `12 hours`.

The 12-hour requested wall time is an execution allowance, not a search stopping criterion. D006 stops after exactly 64 search trials regardless of unused wall time. Exhaustion of the requested wall time does not authorize additional trials, substitution of incomplete trials, or alteration of the search space.

With `N = 64`, the frozen controller initialization is:

`HyperOptSearch(n_initial_points=32, random_state_seed=20261016)`

The first 32 points are therefore the initial-random portion specified by the frozen Chemprop-compatible `N // 2` rule, followed by the remaining search trials under the HyperOpt/TPE search state.

The benchmark closes the D006 width-ceiling and trial-count decisions.

## Final training seeds

If and only if `T*` passes the validation advancement gate, train both the frozen selected configuration and C0 using the same five fresh training seeds:

`20261019`

`20261020`

`20261021`

`20261022`

`20261023`

These seeds are distinct from:

- prior training seeds `20261001–20261005`;
- D006 search training seeds `20261017–20261018`;
- search RNG seed `20261016`;
- prior relevant analysis RNG identities.

No final seed may be replaced after outcomes are observed.

## Final internal-test comparison

For each final training seed `s`, evaluate the tuned configuration and C0 on the identical frozen 736-compound internal-test partition using the identical scoring contract.

Define:

`A_s = test macro ST-RAE(C0,s) - test macro ST-RAE(tuned,s)`

Positive values favor the tuned configuration.

Define training-seed noise as:

`SD_seed = sample SD(A_1, A_2, A_3, A_4, A_5), ddof=1`

D006 retains the D005 materiality principle:

**the tuned configuration demonstrates improvement over C0 only if the preregistered lower confidence bound of the paired test advantage exceeds `SD_seed`.**

In plain text:

`LCB(paired test advantage) > SD_seed`

Otherwise:

**no demonstrated improvement over C0 under D006.**

Failure to clear the rule does not establish equivalence or intrinsic inferiority.

### Final D006 execution-contract amendment — approved 2026-10-21

#### Confidence-bound construction

The D006 final scientific comparison uses the five frozen paired training seeds:

`20261019, 20261020, 20261021, 20261022, 20261023`.

For each seed `s`:

`A_s = test macro ST-RAE(C0,s) - test macro ST-RAE(tuned,s)`

Positive values favor the tuned configuration.

The training-seed noise scale is:

`SD_seed = sample SD(A_1, A_2, A_3, A_4, A_5), ddof=1`

The final lower confidence bound is constructed by a paired-seed nonparametric bootstrap:

- bootstrap RNG seed: `20261024`;
- bootstrap draws: `10,000`;
- bootstrap unit: paired training seed;
- observations per draw: `5`;
- sampling: with replacement;
- statistic: mean paired test advantage;
- RNG: `np.random.default_rng(20261024)`;
- index generation: `rng.integers(0, 5, size=(10000, 5))`;
- confidence bound: one-sided 95% lower bound;
- LCB percentile: `5.0`;
- percentile implementation: `np.percentile(bootstrap_means, 5.0, method="linear")`;
- seed-noise implementation: `np.std(paired_advantages, ddof=1)`.

The same sampled indices are applied to the paired-advantage vector; C0 and tuned results are never bootstrapped independently.

D006 has exactly one final tuned-versus-C0 comparison, so no multiplicity adjustment is applied.

The final rule is:

`LCB_95_one_sided(mean paired test advantage) > SD_seed`

An exact equality does not pass.

If the rule does not pass, the frozen scientific verdict is:

`no demonstrated improvement over C0 under D006`

Failure does not establish equivalence or intrinsic inferiority.

The `10,000`-draw percentile-bootstrap design follows the established CYP bootstrap precedent. D006 prospectively freezes its own paired-seed implementation, RNG, one-sided confidence level, and percentile calculation.

No alternative confidence level, bootstrap seed, draw count, interpolation method, uncertainty estimator, or post hoc analysis may replace this construction after internal-test outcomes are accessed.

## Artifact and output contract

The already-completed D006 compute benchmarks remain canonical at:

`cyp/artifacts/cyp_002/runs/D006-BENCH-B1/`

`cyp/artifacts/cyp_002/runs/D006-BENCH-B2/`

`cyp/artifacts/cyp_002/runs/D006-BENCH-B3/`

They are not moved, copied, or duplicated into the new D006 namespace.

Their canonical paths, configurations, completion states, timing/resource summaries, and SHA-256 identities of decision-bearing artifacts are recorded in the frozen D006 search specification.

All new post-benchmark D006 artifacts live under:

`cyp/artifacts/cyp_006/`

with:

`cyp/artifacts/cyp_006/search/`
- `search_specification.json`
- `controller_manifest.json`
- `controller_state/`
- `trials/`
- `search_history.jsonl`
- `search_summary.json`
- `SHA256SUMS.txt`

`cyp/artifacts/cyp_006/selection/`
- `selected_configuration.json`
- `selection_manifest.json`

`cyp/artifacts/cyp_006/advancement/`
- `c0/`
- `advancement_result.json`

`cyp/artifacts/cyp_006/final/`
- `c0/`
- `tuned/`
- `analysis/`

### Search-trial artifacts

Each search trial lives at:

`cyp/artifacts/cyp_006/search/trials/trial_NNN/`

and contains:

- `trial_config.json`;
- `seed_20261017/`;
- `seed_20261018/`;
- `trial_summary.json`;
- `SHA256SUMS.txt`.

`trial_config.json` is written before either fit begins and records the controller-proposed seven-parameter configuration and predetermined trial index.

A trial counts as complete only when both frozen seed fits complete successfully and a valid two-seed mean validation objective has been written.

After successful completion, `trial_summary.json` records both validation macro ST-RAE values and their arithmetic mean. That mean is the sole objective returned to the controller.

### Failed or incomplete trial rule

A failed or incomplete trial stops the D006 search immediately.

The failed or incomplete trial and every artifact produced before failure are preserved.

The trial is:

- not substituted;
- not silently rerun;
- not renumbered;
- not deleted;
- not replaced by an additional proposal.

No subsequent trial may be proposed until the failure has been reported and separately adjudicated.

The frozen `N=64` budget does not authorize compensatory trials.

### Mid-search interruption and resume rule

The controller state is persisted after every successfully completed trial/objective update under:

`cyp/artifacts/cyp_006/search/controller_state/`

A controller, process, machine, or connection interruption occurring between completed scientific trial states resumes from the preserved controller state.

The search must never restart from trial 1 or from a fresh HyperOpt state after any proposal or objective has been consumed.

Before resume, the implementation must verify:

- controller-state integrity;
- controller-state hash;
- search-history consistency;
- last completed trial index;
- frozen search specification;
- frozen RNG/search configuration.

If an interruption occurs during an in-progress seed fit and leaves the trial incomplete, the failed/incomplete-trial rule applies: the search stops and the incomplete trial is reported rather than silently rerun.

### Search history and selection

`search_history.jsonl` is append-only and records in trial-index order:

- proposed configuration;
- proposal time;
- frozen training seeds;
- completion state;
- two validation scores when complete;
- mean validation score when valid;
- objective returned to HyperOpt;
- relevant artifact hashes.

After all 64 trials complete under the frozen contract:

`cyp/artifacts/cyp_006/selection/selected_configuration.json`

and

`cyp/artifacts/cyp_006/selection/selection_manifest.json`

freeze `T*`, its seven-parameter configuration, trial index, two-seed validation score, search-history hash, and controller-state hash.

### Advancement artifacts

C0 advancement runs live under:

`cyp/artifacts/cyp_006/advancement/c0/seed_20261017/`

`cyp/artifacts/cyp_006/advancement/c0/seed_20261018/`

The advancement decision is frozen at:

`cyp/artifacts/cyp_006/advancement/advancement_result.json`

It records:

- selected `T*` two-seed mean validation macro ST-RAE;
- C0 two-seed mean validation macro ST-RAE;
- strict comparison result;
- `advance` or `stop`;
- hashes of all decision inputs.

If the result is `stop`, no D006 final directory may be created and D006 terminates at validation.

### Final-evaluation artifacts

If and only if the advancement result is `advance`, final evaluation uses:

`cyp/artifacts/cyp_006/final/c0/seed_20261019/`

through:

`cyp/artifacts/cyp_006/final/c0/seed_20261023/`

and:

`cyp/artifacts/cyp_006/final/tuned/seed_20261019/`

through:

`cyp/artifacts/cyp_006/final/tuned/seed_20261023/`

Each final seed directory preserves:

- run manifest;
- frozen model configuration;
- best checkpoint;
- internal-test metrics;
- per-compound internal-test predictions;
- integrity hashes.

Final statistical analysis lives at:

`cyp/artifacts/cyp_006/final/analysis/`

with:

- `d006_final_analysis.py`;
- `d006_final_results.json`;
- `d006_bootstrap_means.csv`;
- `d006_final_provenance.txt`;
- `SHA256SUMS.txt`.

`d006_final_analysis.py` must be the actual executable analysis source.

`d006_bootstrap_means.csv` preserves all 10,000 bootstrap mean paired advantages.

`d006_final_results.json` records:

- five C0 test macro ST-RAE values;
- five tuned test macro ST-RAE values;
- five paired advantages;
- mean paired advantage;
- median paired advantage;
- `SD_seed`;
- one-sided 95% LCB;
- frozen-rule result;
- scientific verdict.

### Manifest and integrity requirements

Every D006 manifest records:

- `PYTHONNOUSERSITE=1`;
- `site.ENABLE_USER_SITE=False`;
- absence of user site from `sys.path`;
- approved package versions and resolved import paths appropriate to that environment;
- frozen dataset/split identity where applicable;
- exact training seed;
- exact configuration;
- start/end timestamps;
- execution status;
- relevant input/output SHA-256 hashes.

The controller manifest additionally records:

- Python `3.12.14`;
- Ray `2.56.1`;
- HyperOpt `0.3.0`;
- NumPy `2.5.4`;
- Pydantic `2.14.1`;
- setuptools `81.0.0`;
- `idna==3.20`;
- `click==8.5.0`;
- search RNG `20261016`;
- trial count `64`;
- `n_initial_points=32`;
- exact frozen search-space definitions.

Scientific CYP-002 manifests record the approved CYP-002 runtime and resolved paths for at least Chemprop, PyTorch, Lightning, NumPy, pandas, RDKit, and SciPy.

Integrity manifests hash all decision-bearing configuration, source, JSON, metrics, prediction, search-history, controller-state, and analysis artifacts required to reproduce the D006 result.

A file's own SHA-256 is not stored inside that file.

No existing D001-D005 artifact or D006 benchmark artifact may be overwritten, moved, deleted, or repurposed.

Intermediate, incomplete, and failed artifacts are preserved.

## Pre-execution closure

Before trial one, one D006 preflight must assert:

- canonical benchmark paths are exactly `D006-BENCH-B1`, `D006-BENCH-B2`, and `D006-BENCH-B3` under `cyp/artifacts/cyp_002/runs/`;
- benchmark decision-bearing artifacts match their recorded hashes;
- frozen molecular universe and split identity;
- Chemprop `2.3.1`;
- stock masked multitask loss;
- four frozen CYP endpoints;
- frozen seven-parameter search space;
- message and FFN width ranges `300–2400`;
- trial count `64`;
- search fits per trial `2`;
- search seeds `{20261017, 20261018}`;
- search RNG `20261016`;
- `n_initial_points=32`;
- final seeds `{20261019, 20261020, 20261021, 20261022, 20261023}`;
- final-analysis RNG `20261024`;
- final bootstrap draws `10,000`;
- final LCB is one-sided 95%, percentile `5.0`, `method="linear"`;
- seed-noise SD uses `ddof=1`;
- `PYTHONNOUSERSITE=1` for controller and CYP-002 execution;
- frozen D006 artifact paths are collision-free;
- failed/incomplete trials stop rather than substitute;
- controller state is persisted after every completed trial;
- resumed searches use preserved controller state and never restart after search state has been consumed;
- search cannot consume internal-test outcomes;
- final evaluation cannot execute without a frozen `advance` artifact;
- challenge data and challenge feedback are excluded.

Expected endpoint:

`D006 PREFLIGHT PASS — NO TRAINING OR EVALUATION PERFORMED`

Any failed assertion stops execution before trial one.

## Final execution and closure amendment — 2026-10-27

D006 completed the frozen search, validation advancement, five-seed paired final training, disclosed reused-internal-test evaluation, and preregistered final statistical analysis.

This amendment records the executed result. It does not alter the prospectively frozen D006 methodology or retroactively change any selection, advancement, evaluation, or statistical rule.

### Production search result

The frozen 64-trial HyperOpt/TPE search completed all 64 trials.

The selected configuration was trial 12:

- message-passing depth: `5`;
- message hidden dimension: `900`;
- FFN hidden dimension: `1400`;
- FFN layers: `1`;
- dropout: `0.15`;
- batch size: `32`;
- maximum learning rate: `0.004351853828824332`.

Its frozen two-seed validation results were:

- seed `20261017`: `0.6737485938348882`;
- seed `20261018`: `0.6599336141126925`;
- mean validation macro ST-RAE: `0.6668411039737903`.

The selected-configuration artifact SHA-256 is:

`8f9a7a91a9a831ceb5f80ca8fdb72c4271f6c506480212226f91aec1591264a8`

The selection-manifest SHA-256 is:

`010b2fd52531148a38252d681163dc571791c004f7471164a9ff35fd4c88fdec`

The frozen search-history SHA-256 is:

`2587ac31fa85dc63702b423aba143b30dd8f2d33f92787d33a6267dc7e5db294`

The frozen search-summary SHA-256 is:

`c95911398ab6cc58b961c3814e862990d7562ea07fd016d8a7e4d556bbc90a4a`

### Validation advancement result

C0 was evaluated at the same two frozen search seeds.

Its validation macro ST-RAE values were:

- seed `20261017`: `0.694521853753266`;
- seed `20261018`: `0.689300375140654`;
- mean: `0.691911114446960`.

The frozen advancement comparison was therefore:

`0.6668411039737903 < 0.691911114446960`

and trial 12 passed the preregistered validation advancement gate.

The authoritative advancement artifact has SHA-256:

`bb822c75d66cf38b236d1eb535fb0cc98dccade43fc22e8e73c80fbff7f3ac6b`

Passing this gate authorized the final comparison only; it did not establish superiority over C0.

### Final five-seed training

C0 and the frozen trial-12 configuration were each trained at the five prospectively frozen final training seeds:

`20261019, 20261020, 20261021, 20261022, 20261023`

All ten fits completed successfully.

The final-training audit established:

- `5/5` C0 fits complete;
- `5/5` tuned fits complete;
- exact frozen seed identities;
- stock masked multitask objective throughout;
- exact frozen trial-12 configuration for every tuned fit;
- checkpoint and metrics hashes consistent with their manifests;
- no internal-test evaluation during final training.

### Final internal-test execution

The disclosed reused-internal-test comparison was subsequently performed once for all ten frozen final checkpoints.

All ten evaluations completed successfully on the same frozen 736-compound internal-test partition.

The integrity audit established:

- `10/10` evaluations completed;
- `10/10` prediction matrices contained 736 rows;
- exact C0/tuned checkpoint identities;
- prediction hashes verified;
- score hashes verified;
- provenance hashes verified;
- frozen evaluator, dataset, and split identities verified;
- zero incomplete evaluations.

No configuration selection or methodological adaptation occurred from these internal-test results.

### Paired final results

For each final training seed:

`A_s = test macro ST-RAE(C0,s) - test macro ST-RAE(tuned,s)`

with positive values favoring the tuned configuration.

The paired advantages, derived directly from the frozen score artifacts at their stored precision, were:

- seed `20261019`: `-0.030287878144410918`;
- seed `20261020`: `0.0002551160079967696`;
- seed `20261021`: `0.0009163331800771113`;
- seed `20261022`: `-0.030601358415503155`;
- seed `20261023`: `0.01425235100408162`.

The frozen Phase-C analysis produced:

- mean paired advantage: `-0.009093087273551714`;
- `SD_seed`, using `ddof=1`: `0.020275673714827715`;
- bootstrap RNG: `20261024`;
- bootstrap draws: `10,000`;
- bootstrap unit: paired training seed;
- one-sided 95% lower confidence bound;
- percentile: `5.0`;
- percentile method: `linear`;
- bootstrap LCB: `-0.024172427987950208`.

The preregistered final gate was:

`LCB_95_one_sided(mean paired test advantage) > SD_seed`

Observed:

`-0.024172427987950208 > 0.020275673714827715`

Result:

**FALSE**

The frozen D006 scientific verdict is therefore:

**no demonstrated improvement over C0 under D006.**

This result does not establish equivalence between the tuned configuration and C0 and does not establish intrinsic inferiority of Chemprop hyperparameter optimization.

### Final scientific-core provenance

The qualified checkpoint evaluator is:

`cyp/scripts/cyp006_checkpoint_evaluation.py`

SHA-256:

`73d708bb1c0d47a91ecce44dac79e4e2a16efce24581af0f5b2c13e9ac659b48`

Its regression test is:

`cyp/tests/test_cyp006_checkpoint_evaluation.py`

SHA-256:

`b71076f08c80c40f76a98b28f5b42952a4ecd4c1eb735ca348f672b6cfc15634`

The final statistical-analysis implementation is:

`cyp/scripts/cyp006_final_analysis.py`

SHA-256:

`b87fbfbb9d5110ebebe3d3009cea6bd13c0526fe3c1c29070e66389409fe8a66`

Its regression test is:

`cyp/tests/test_cyp006_final_analysis.py`

SHA-256:

`f384a456d4845d3ff71d7c584c6a06e11fb514687900eecea693e8fa5eed359e`

All final-analysis regression tests passed before closure.

### Execution-path reconciliation

The prospective artifact contract declared final artifacts under:

`cyp/artifacts/cyp_006/final/`

During qualified execution, the final workflow was separated into lifecycle-specific roots rather than written to that prospective combined root.

Final training was executed and preserved under:

`cyp/artifacts/cyp_006/final_training/`

The one-time internal-test evaluation was executed and preserved under:

`cyp/artifacts/cyp_006/phase_b_internal_test/attempt_001/`

Qualification and production-wrapper evidence was preserved separately under the corresponding Phase-B qualification and production-wrapper directories.

This is an execution-path deviation from the prospectively named final artifact layout. It does not change the frozen molecular population, split, configurations, seeds, scoring contract, advancement rule, internal-test evaluation procedure, bootstrap procedure, or scientific verdict.

The actual executed paths are retained as canonical provenance. The prospective path declarations above are not rewritten or silently replaced.

One Phase-B submission, Slurm job `2772687`, failed before creation of `attempt_001` because the production wrapper attempted to create the attempt directory before its parent existed. No `STARTED.json` was created and no internal-test evaluator call began. The failure evidence was preserved.

The repaired wrapper retained `attempt_001` as the first scientific attempt. Slurm job `2773318` subsequently completed all ten internal-test evaluations successfully.

### Post-D006 development boundary

D006 is now closed.

Its internal-test outcomes may not be used to:

- rerank the 64 D006 trials;
- substitute another D006 configuration;
- alter the D006 search space;
- change the D006 statistical rule;
- add seeds to rescue the D006 result;
- perform a result-driven D006 retry;
- change the D006 scientific verdict.

Further Chemprop development is permitted only under a separate prospectively defined decision record.

Such development may use the completed D006 training and validation evidence, search history, training diagnostics, computational evidence, and implementation experience.

The revealed D006 internal-test outcomes, including aggregate, per-seed, per-task, and per-compound results, have no model-selection or methodological-adaptation authority for that subsequent development.

Blinded OpenADMET challenge feedback remains excluded from model development under the existing D003 boundary.

### Final analysis artifact closure

The prospectively required final statistical-analysis artifact set was completed under:

`cyp/artifacts/cyp_006/final/analysis/`

The artifacts were generated exclusively from the already-frozen and integrity-audited Phase-B score artifacts. No checkpoint loading, model inference, internal-test re-execution, or new methodological choice occurred during artifact serialization.

Final artifact SHA-256 identities are:

- `d006_final_analysis.py`: `b0c98ef2eead02f60bdc853bffce868068f0c85ae0813c114d6b146eeac2fc26`
- `d006_final_results.json`: `ebdcfd8a5b4aebf8f5b0367bbdf4ec3226e8816b5f180284f726d913dc50478b`
- `d006_bootstrap_means.csv`: `8ef37e0f74f3cf16457a9aa179a5c599332cb1b0856d44518aad1cc5aee782da`
- `d006_final_provenance.txt`: `b1c949dd31d015d936a675a6a69bc054cf5e160e4ad623c17793820b95bf20d9`
- `SHA256SUMS.txt`: `7b610a14439beb8c3337ce7912d8872cb61f6b093754d963889576d292bac1e9`

The final artifact-producing `d006_final_analysis.py` includes the previously qualified Phase-C calculations plus deterministic result serialization. Its final SHA-256 therefore supersedes the earlier pre-serialization source hash for identification of the executable source that produced the canonical final artifact set; the earlier source hash remains part of the historical implementation provenance.

The canonical D006 final artifact set is complete.

## Governing principle

D006 tested whether one prospectively frozen joint Chemprop hyperparameter search could identify a configuration that demonstrated robust improvement over C0 under the preregistered final rule.

The selected configuration passed the validation advancement gate but failed the final frozen scientific gate.

That negative scientific result is preserved independently of subsequent Chemprop development or eventual submission choice.

## Revisit when

D006 is closed.

Do not reopen D006 for additional hyperparameter search, trial substitution, additional training seeds, alternative internal-test analyses, alternative confidence bounds, or result-driven model development.

Revisit this record only to correct a demonstrated provenance, transcription, or artifact-identity error. Any new Chemprop optimization belongs to a separate decision record.

# D007 — Expanded Joint Chemprop Optimization

**Decision date:** 2026-10-27  
**Status:** Approved/Frozen

## Decision

D007 will run a new joint Chemprop 2.3.1 hyperparameter search intended to identify a better development-validation configuration than C0.

D006 remains closed and unchanged. D007 uses training/validation evidence only; the disclosed internal test and blinded challenge have no model-development or selection authority.

## Rationale

D006 searched architecture, dropout, batch size, and `max_lr`, but held the remainder of Chemprop's native NoamLR trajectory fixed.

D007 therefore retains the complete seven-dimensional D006 search space and adds:

- `init_lr_ratio`;
- `final_lr_ratio`;
- `warmup_epochs`.

Because all ten dimensions are searched jointly, D007 can identify a better configuration but cannot attribute any improvement specifically to schedule tuning.

## Search space

Retain the frozen D006 ranges for:

- message-passing depth: `2–6`;
- message hidden dimension: `300–2400`;
- FFN hidden dimension: `300–2400`;
- FFN layers: `{1,2}`;
- dropout: frozen D006 range;
- batch size: `{16,32,64,128,256}`;
- `max_lr`: log-uniform `1e-4–1e-2`.

Add the Chemprop-native NoamLR dimensions:

- `init_lr_ratio`: log-uniform `1e-2–1`;
- `final_lr_ratio`: log-uniform `1e-2–1`;
- `warmup_epochs`: integer `1–25`.

Adam, NoamLR, stock masked multitask MSE, 50 maximum epochs, patience 20, and validation macro ST-RAE remain unchanged.

## Development resampling

D007 reuses the existing frozen molecular `cluster_id` assignments and the CYP-003 repeated clustered 10-fold precedent.

The development universe is exactly the original train + validation population:

`4,169 molecules`

The original 736-molecule internal test is excluded.

Use:

- 5 clustered 10-fold repetitions;
- 50 development folds total;
- 3 prospectively declared training seeds per fold;
- identical folds and seeds for every configuration and C0.

Each configuration therefore receives:

`50 × 3 = 150 fits`.

## Objective

For configuration `j`, let `V(j,r,f,s)` be validation macro ST-RAE for repetition `r`, fold `f`, and training seed `s`.

First average the three seeds within each fold, then average the 50 fold means:

`O(j) = mean_(r,f)[mean_s V(j,r,f,s)]`

Because every fold has three seeds, this equals the arithmetic mean of all 150 fit-level macro ST-RAE values.

The same `O(j)` is used for both TPE optimization and final candidate selection.

### Amendment — reduced-fidelity search objective

**Amendment date:** 2026-10-29  
**Status:** Approved/Frozen

This amendment supersedes only the existing D007 requirement that all 128 configurations receive the full 150-fit objective during search and that the same `O(j)` directly determines selection across all 128 configurations. All other D007 provisions remain unchanged.

During search, each configuration is evaluated on a frozen 30-cell subset comprising 10 split manifests × all 3 training seeds. The 10 manifests were selected outcome-blind before scoring by choosing, within each of the five repetitions, the two frozen manifest files with the lowest SHA-256 hashes. The frozen subset is:

- repetition 1: folds `1, 9`;
- repetition 2: folds `2, 10`;
- repetition 3: folds `2, 7`;
- repetition 4: folds `1, 3`;
- repetition 5: folds `2, 10`.

Frozen subset artifact SHA-256:

`6da42fbfb24a3bc3425bddb12ac2fb65c90b999aab3a981a62b4153d094331ea`

Define the reduced search objective `O30(j)` as the arithmetic mean of the 30 corresponding fit-level validation macro ST-RAE values. This uses the same cell-level measurement and aggregation semantics as `O(j)`; only split coverage is reduced from 50 to 10 manifests. `O30(j)` has search-ranking authority only.

Existing-data qualification on trials 1–14 showed strong but imperfect agreement between `O30(j)` and `O(j)`: Spearman `ρ = 0.947`, Kendall `τ = 0.846`; the full-objective winner remained reduced-objective rank 1, and 2 of the full-objective top 3 remained in the reduced-objective top 3. This explicitly does not establish equivalent ranking among later TPE proposals. Reduced-fidelity screening therefore accepts the risk that a genuinely strong configuration may be excluded from full evaluation and cannot subsequently be rescued.

Existing trials 1–15 retain all completed 150-cell evidence. Their frozen 30-cell subsets supply the amended search observations; no completed scientific work is discarded. A fresh HyperOpt reconstruction using these reduced observations reproduced all 15 already-issued random-startup proposals exactly. The pre-amendment HyperOpt state is preserved as superseded and must not be continued as the amended search state.

The search retains `128` total configurations, consisting of `32` random-startup and `96` sequential TPE configurations, with the existing search space and controller RNG unchanged. Every configuration receives exactly `O30(j)` before the next configuration may be proposed.

After all 128 configurations complete, the three configurations with the lowest `O30(j)` advance to the original full 150-cell objective `O(j)`. Existing valid cells are reused: trials already possessing 150 valid cells require no additional fitting, while later finalists require only their 120 missing cells.

The final D007 configuration is selected solely by the lowest full `O(j)` among these three finalists. Exact full-objective ties retain the existing lower-trial-index rule. `O30(j)` has no authority to override the final 150-cell result.

This amendment preserves the 128-configuration search breadth, sequential TPE behavior, frozen search space, all three training seeds, cell-level scientific procedure, protected-test exclusion, and full 150-cell final-selection authority. Its accepted tradeoff is increased search-ranking uncertainty from reduced split replication.

## Search controller

Use a fresh HyperOpt/TPE search state.

- total configurations: `128`;
- random startup configurations: `32`;
- adaptive TPE configurations: `96`;
- fresh prospectively frozen controller RNG;
- no pruning;
- D006 trials are not imported as TPE observations.

TPE receives only the completed aggregate `O(j)` for each configuration.

## Selection

After all 128 configurations complete:

`T* = argmin_j O(j)`

C0 is evaluated on the identical 50-fold × 3-seed matrix.

T* replaces C0 as the preferred Chemprop development configuration iff:

`O(T*) < O(C0)`.

Exact ties are resolved by lower D007 trial index.

This establishes preference under the D007 development procedure, not independent external generalization.

## Execution contract

Before training:

- freeze the 50 cluster-aware split manifests;
- freeze the three training seeds and controller RNG;
- qualify all ten hyperparameters through the actual Chemprop training path;
- verify internal-test exclusion;
- verify the 150-fit aggregation and TPE interface;
- establish artifact, overwrite, failure/resume, and compute-execution contracts.

No D007 scientific fit is authorized until that qualification is reviewed and approved.

## Implementation qualification

D007 implementation qualification passed before scientific execution.

Frozen prospective RNG identities:

- training seeds: `20261101`, `20261102`, `20261103`;
- HyperOpt/TPE controller RNG: `20261107`.

Qualified implementation:

- `cyp/scripts/cyp007_infrastructure.py` — SHA-256 `521469efc448af749a0849921d903d7c96e8e162ac8efbbc3e278abc367576fd`;
- `cyp/tests/test_cyp007_infrastructure.py` — SHA-256 `7cd510c84a7ad72cb2f1e02cc6f68d3e56ee1880f622d0e9d23a759d89519297`;
- split-manifest `FREEZE_RECORD.json` — SHA-256 `9c6b292b8ca58ae83057cda157a338c0954b18b6f9253f040b0ca7344d6a2a85`.

Qualification result:

`10 passed`

The qualification established the frozen 10-dimensional search space, 50 deterministic common cluster-aware development splits, zero protected internal-test molecules in D007 partitions, three common training seeds, exact 150-cell objective aggregation, fresh 128-trial controller contract with 32 random startup trials and 96 TPE trials, no pruning, no imported D006 observations, and overwrite/failure guards.

No D007 scientific training was performed during qualification.

Production scientific execution remains blocked until the production execution wrapper, resource topology, resume/failure behavior, and preflight are qualified and reviewed.

### Completion amendment — 2026-11-04

**Status:** Approved and frozen — D007 complete

This amendment records the completed D007 execution, final development-selection result, and post-deadline blind-prediction freeze. It does not retroactively change the prospectively frozen D007 methodology, reduced-fidelity amendment, finalist-selection rule, C0 comparison rule, or challenge non-adaptivity boundary.

#### Completed reduced search

The amended D007 search completed all `128/128` configurations under the frozen O30 search objective.

The frozen top three were:

1. trial 121 — `O30 = 0.698191004621`;
2. trial 62 — `O30 = 0.698862474494`;
3. trial 125 — `O30 = 0.698893654706`.

These three configurations advanced to authoritative 150-cell evaluation.

Search-controller state SHA-256 at freeze:

`bc32e72e73a2e276ff8a14863c07a466f3cc4105aad09e786428eed61db99016`

HyperOpt searcher SHA-256 at freeze:

`835a87015dc2e911ce54bea7cb7fbea924eb6d1ad713094ce0951eb16734caa9`

No additional TPE proposal is authorized.

#### Authoritative finalist result

All three finalists completed the exact frozen 150-cell matrix with zero failed cells.

| Rank | Trial | O30 | O150 |
|---|---:|---:|---:|
| 1 | **121** | 0.698191004621 | **0.701212576796** |
| 2 | 125 | 0.698893654706 | 0.702315231168 |
| 3 | 62 | 0.698862474494 | 0.702505363217 |

The frozen D007 search winner is:

**D007-T121**

O30 rank 1 remaining O150 rank 1 is retrospective evidence about this completed search only. It does not establish general equivalence between O30 and O150.

#### C0 comparison and final D007 selection

C0 was evaluated on the identical 50-fold × 3-seed development matrix.

Authoritative comparison:

- O150(T121): `0.701212576796`
- O150(C0): `0.718103374388`
- C0 minus T121: `+0.016890797592`

The frozen rule requires T* to replace C0 iff O150(T*) is strictly lower than O150(C0).

The rule passes.

**D007-T121 replaces C0 as the preferred Chemprop development configuration under D007.**

Authoritative selection record:

`cyp/artifacts/cyp_007/finalist_completion_v1/C0_COMPARISON.json`

SHA-256:

`48bd619ebd42b30b0c8862f915b7696e2156e822f48e220789b1563eb46817a8`

D007 selection is closed. Future internal-test results, challenge labels, challenge scores, ranks, leaderboard results, or post-deadline external evaluation may not reopen or rerank D007.

#### OpenADMET deadline consequence

The official OpenADMET CYP challenge submission deadline passed before the completed D007 model-selection and prediction workflow was ready.

No official final OpenADMET submission was made from the completed D007-T121 model.

Accordingly, the project does not claim an official prospective OpenADMET challenge result from D007.

The missed deadline does not alter the completed D007 development result.

#### Post-deadline blind-inference amendment

After D007 selection closed, a separate inference-only amendment froze an ensemble containing exactly all 150 T121 `(repetition, fold, seed)` checkpoints.

The inference contract is fail-closed:

- exactly 150 members are required;
- no missing checkpoint may be ignored;
- no checkpoint may be substituted, excluded, or reweighted;
- every checkpoint must match its frozen cell identity and training-fitted target transformation;
- predictions are on the original pIC50 scale;
- authoritative prediction = equal-weight arithmetic mean across exactly 150 members;
- checkpoint SD uses `ddof=1` and is descriptive only;
- no training, fine-tuning, calibration, model adaptation, checkpoint reselection, or ensemble-weight adaptation is permitted.

Qualification established:

- 150/150 canonical members present;
- zero checkpoint/identity failures;
- 150/150 training-only target transformations reconstructed;
- all checkpoint hashes unchanged;
- 150/150 strict checkpoint loads passed.

#### Blind-inference attempt history

Authoritative blinded-input SHA-256:

`a342f8444a8dcb531ca12f3685293f0bd6c36ae9073f491e44a9bc1cc4b741f9`

**Attempt 001 — Slurm job `2886913`**

The run failed before challenge access because the blinded CSV had not yet been staged to CoreHPC. No prediction artifact was created.

**Attempt 002 — Slurm job `2887724`**

The blinded molecular input was accessed, but the initial adapter incorrectly reused a target-requiring training/evaluation dataset constructor. The run stopped before the first checkpoint prediction because the correctly blinded file lacked CYP target columns.

No labels, scores, ranks, or leaderboard results were accessed and no predictions were generated.

A narrowly scoped mechanical amendment replaced the target-requiring construction with target-free Chemprop `MoleculeDatapoint.from_smi(smiles)` construction.

No model, checkpoint, ensemble, weighting, aggregation, prediction-scale, or scientific-selection rule changed.

**Attempt 003 — Slurm job `2889407`**

The amended frozen inference implementation completed:

- 150/150 checkpoint predictions;
- all 750 challenge molecules;
- all four direct-inhibition pIC50 endpoints.

No model adaptation occurred after challenge access.

No challenge labels, scores, ranks, or leaderboard results were accessed.

#### Frozen blind predictions

Authoritative ensemble prediction artifact:

`cyp/artifacts/cyp_007/t121_blind_inference_v1/prediction_attempt_003/ensemble_predictions.csv`

SHA-256:

`51002c6dbe75041bf4c874f1a4dce4d59f293e82d9d8e4771a2132160da7e7ca`

Complete 150-member prediction matrix:

`cyp/artifacts/cyp_007/t121_blind_inference_v1/prediction_attempt_003/member_predictions.csv`

SHA-256:

`f7e683c7ab8573762d19231e092fe7d48e708c9e572d526db12a4c502c02e8cb`

The complete prediction artifact contains 150 checkpoints × 750 molecules × 4 CYP endpoints.

The successful prediction artifact was frozen before authoritative challenge-label access in:

`cyp/artifacts/cyp_007/t121_blind_inference_v1/BLIND_PREDICTION_FREEZE.json`

At D007 closure:

- authoritative OpenADMET challenge labels have not been released;
- no blind scoring has occurred;
- no challenge-performance claim is authorized.

If authoritative labels are released later, the scoring contract must be frozen before labels are opened against the predictions.

Any resulting evaluation is a **post-deadline blind evaluation, not an official prospective OpenADMET challenge result**.

#### D007 closure

D007 is complete.

No additional D007 hyperparameter search, TPE proposal, training seed, finalist, C0 comparison, checkpoint selection, calibration, ensemble adaptation, or result-driven retry is authorized.

The next CYP development task is implementation of a stable production inference interface around the already-selected T121 model.

External blind scoring remains parked until authoritative labels are released.

## Governing principle

D007 expands Chemprop optimization while addressing both training-seed variability and dependence on a single molecular validation split. All configurations receive the same development evidence, and previously disclosed test results cannot influence the search.

## Revisit when

Revisit if the frozen Chemprop version, molecular cluster assignments, development universe, search space, split design, objective, or controller implementation changes.

Otherwise, freeze D007 before the first scientific fit.

# D008 — Post-Deadline Blind External Evaluation of Frozen D007-T121

**Decision date:** 2026-11-06

**Status:** Approved and frozen before external label/prediction scoring

## Purpose and claim boundary

D008 governs the one-shot post-deadline blind external evaluation of the already-frozen D007-T121 ensemble against the organizer-released OpenADMET CYP direct-inhibition test labels.

D007 is complete and closed. D008 does not reopen D007 and has zero model-development or model-selection authority.

This evaluation is not an official prospective OpenADMET challenge result. The challenge deadline passed before the completed D007-T121 workflow was ready for submission.

D008 results may not be used to retrain, recalibrate, rerank, select, replace, or otherwise adapt D007-T121; alter the 150-member ensemble; alter preprocessing or target transformations; regenerate predictions; or change any D007 development decision.

The evaluation uses the already-frozen 750 x 4 ensemble prediction artifact. Inference may not be rerun merely because authoritative labels are now available.

## Frozen external evidence

Before any label/prediction scoring, the organizer-released OpenADMET unblinded release was preserved verbatim under:

`cyp/data/openadmet_unblinded_release_2026-11-06/`

The authoritative direct-inhibition label artifact is:

`cyp/data/openadmet_unblinded_release_2026-11-06/cyp-challenge-TEST-UNBLINDED_inhibition.csv`

SHA-256:

`6551eba506c90cf51434bc1764424e928cfa19b45854148d692247b8eb49f74c`

Provenance: organizer-released OpenADMET CYP Challenge unblinded dataset downloaded from the OpenADMET Hugging Face dataset repository and preserved verbatim before label/prediction scoring.

The frozen D007-T121 ensemble prediction artifact is:

`cyp/artifacts/cyp_007/t121_blind_inference_v1/prediction_attempt_003/ensemble_predictions.csv`

SHA-256:

`51002c6dbe75041bf4c874f1a4dce4d59f293e82d9d8e4771a2132160da7e7ca`

The prediction artifact was generated and frozen before authoritative test labels were released.

## Primary external-performance estimand

The primary external evaluation is the absolute performance of the frozen D007-T121 ensemble on the released OpenADMET CYP direct-inhibition test set.

The primary metric is the project's already-qualified ST-RAE implementation, which directly wraps the preserved upstream OpenADMET `rae_soft_threshold_absolute_error` implementation.

No alternative ST-RAE definition is introduced for D008.

ST-RAE is calculated independently for:

- CYP1A2 direct-inhibition pIC50;
- CYP2C9 direct-inhibition pIC50;
- CYP2D6 direct-inhibition pIC50;
- CYP3A4 direct-inhibition pIC50.

For each endpoint, the authoritative released test labels and corresponding released assay confidence bounds are supplied to the frozen ST-RAE implementation together with the already-frozen ensemble predictions.

The primary macro ST-RAE is the unweighted arithmetic mean of the four endpoint ST-RAE values.

Lower ST-RAE is better.

The primary reported external-performance quantities are:

1. CYP1A2 ST-RAE;
2. CYP2C9 ST-RAE;
3. CYP2D6 ST-RAE;
4. CYP3A4 ST-RAE; and
5. arithmetic-mean macro ST-RAE.

These full-test-set values are the project's primary post-deadline blind external-performance estimates.

## Relationship to prior project bootstraps

The project-specific 10,000-draw bootstrap procedures previously used in the CYP arm are not transferred to D008.

Those procedures were prospectively designed for paired model-comparison questions, including scaffold/analog-cluster resampling for stock-versus-task-balanced comparisons and paired-training-seed resampling for tuned-versus-C0 comparisons.

D008 instead measures the absolute external performance of one already-frozen ensemble on one newly released external test cohort.

Accordingly, no prior paired cluster-bootstrap or paired-seed confidence interval is presented as the primary uncertainty procedure for D008.

This does not amend, supersede, or reinterpret any previously frozen bootstrap analysis.

## Organizer-compatible bootstrap characterization

A secondary analysis reproduces the OpenADMET organizer-compatible bootstrap reporting procedure for the same frozen ensemble predictions.

This analysis is descriptive and secondary to the full-test-set primary ST-RAE estimates.

For each of 1,000 bootstrap iterations:

1. test observations are sampled with replacement using the organizer-compatible sampling procedure;
2. ST-RAE is recomputed from the resampled observations using the same preserved OpenADMET scoring implementation;
3. the four endpoint ST-RAE values are calculated; and
4. macro ST-RAE is calculated as the unweighted arithmetic mean of the four endpoint values.

The bootstrap uses:

`np.random.default_rng(seed=0)`

The secondary report preserves the mean and standard deviation across the 1,000 bootstrap iterations for each endpoint and for macro ST-RAE.

These quantities are explicitly reported as organizer-compatible bootstrap characterizations. They do not replace the primary full-test-set ST-RAE estimates and are not interpreted as the project's historical cluster-bootstrap confidence intervals.

## Missing-label and identity handling

Evaluation is endpoint-specific.

Only observations possessing an authoritative released label for a given endpoint may contribute to that endpoint's score.

No missing ground-truth label may be imputed.

Predictions and released labels must be joined using the authoritative molecule identifier shared by the frozen prediction artifact and released test artifact.

Before scoring, the implementation must establish that identifiers are unique where required and that every scored released-label observation has exactly one corresponding frozen prediction.

Unexpected duplicate identifiers, missing required predictions, unexpected endpoint/schema changes, or identity mismatches are fail-closed integrity errors.

Such errors do not authorize ad hoc row removal, prediction regeneration, inference reruns, or altered matching rules.

The number of scored observations for each endpoint must be recorded.

## Additional metrics

No additional metric receives primary or model-selection authority through D008.

MAE, R2, Spearman correlation, Kendall correlation, endpoint residual analyses, rank analyses, subgroup analyses, or other descriptive statistics are not part of the one-shot primary scoring operation unless separately frozen before authoritative labels are opened against predictions.

They may not be added retrospectively in response to the observed ST-RAE result and represented as preregistered evidence.

## Implementation qualification

The D008 evaluator must be qualified before it is permitted to access the authoritative unblinded labels together with the frozen predictions.

Qualification must use synthetic or already-disclosed non-external data and establish at minimum:

- exact agreement with the already-qualified project ST-RAE implementation;
- correct endpoint-wise scoring;
- correct arithmetic macro aggregation;
- correct confidence-bound routing;
- correct identifier alignment independent of input row order;
- correct endpoint-specific missing-label handling;
- fail-closed behavior for duplicate identifiers and missing required predictions;
- deterministic organizer-compatible bootstrap behavior under the frozen RNG contract;
- exactly 1,000 organizer-compatible bootstrap iterations; and
- correct calculation of bootstrap mean and standard deviation.

Qualification must not inspect external performance.

The executable evaluator and qualification tests must be frozen and hashed before the one-shot label/prediction evaluation.

## One-shot execution

After successful qualification and implementation freeze, the evaluator may access the preserved authoritative inhibition-label artifact and already-frozen D007-T121 ensemble prediction artifact together for the first time.

The primary and secondary analyses are executed in the same frozen evaluation run.

No result-driven retry, alternate scorer, changed random seed, changed bootstrap procedure, altered endpoint set, changed identity rule, recalibration, prediction modification, or alternative aggregation is authorized after external performance is observed.

An operational failure before valid performance results are produced may be repaired only if the failure and repair are documented and the scientific scoring contract remains unchanged.

## Reporting

The result must be described as a:

**post-deadline blind external evaluation of the frozen D007-T121 ensemble on the released OpenADMET CYP direct-inhibition test set.**

It must not be described as an official OpenADMET challenge submission, official challenge score, or prospective leaderboard result.

Reporting must distinguish:

- primary full-test-set per-endpoint and macro ST-RAE;
- secondary organizer-compatible 1,000-bootstrap mean +/- standard deviation;
- integrity and sample-count diagnostics; and
- any operational deviations encountered during execution.

External results have no authority to modify D007-T121 or any earlier development decision.

## Governing principle

The released labels are used once to measure external generalization of a model and prediction artifact whose development and inference were already frozen before those labels became available.

Evaluation methodology is frozen before performance is exposed. External performance is evidence about the frozen model, not feedback for adapting it.

## Revisit when

Revisit D008 only if an integrity failure demonstrates that the preserved authoritative label artifact or frozen prediction artifact cannot be evaluated under this contract, or if a factual error is discovered in the documented organizer scoring procedure before external performance is exposed.

Observed external performance is not grounds for revision.

### D008 completion amendment — 2026-11-06

**Status:** Completed and frozen

D008 completed the preregistered post-deadline blind external evaluation of the frozen D007-T121 150-checkpoint ensemble against the organizer-released OpenADMET CYP direct-inhibition test labels.

This amendment records the executed result. It does not alter the prospectively frozen D008 methodology or grant the external result any model-development or model-selection authority.

#### Frozen production inputs

Authoritative released direct-inhibition labels:

`cyp-challenge-TEST-UNBLINDED_inhibition.csv`

SHA-256:

`6551eba506c90cf51434bc1764424e928cfa19b45854148d692247b8eb49f74c`

Frozen D007-T121 ensemble predictions:

`cyp/artifacts/cyp_007/t121_blind_inference_v1/prediction_attempt_003/ensemble_predictions.csv`

SHA-256:

`51002c6dbe75041bf4c874f1a4dce4d59f293e82d9d8e4771a2132160da7e7ca`

The prediction artifact was generated and frozen before authoritative test-label release.

#### Qualified D008 implementation

The original pre-exposure D008 evaluator and test suite were frozen before external scoring at:

- evaluator SHA-256: `ad2f38a60bc8ba620a4db94d23b83e6691201059c2da147d2dee4cad4543ebbb`
- tests SHA-256: `e812481978bb907d3e4d100b56a19b199dbe0fd4573bbcffe072344317ed225a`
- qualification: `58 passed`

Production Attempt 001 completed the frozen scientific calculation in memory but the ad hoc output wrapper failed during JSON serialization because the returned evaluation object contained pandas `DataFrame` objects. No external-performance value was printed or inspected from Attempt 001. The incomplete serialization artifact was preserved and not treated as a valid D008 result.

A serialization-only reporting layer was subsequently added without changing molecular alignment, endpoint routing, ST-RAE calculation, macro aggregation, bootstrap calculation, input artifacts, or any other scientific computation.

The serialization-recovery implementation was frozen at:

- evaluator SHA-256: `bdb934b03a2ece685aea7c021e3d4d1221c4f28c6e51a2acc4e8d408bd52ccde`
- tests SHA-256: `68d4853897a46935090a90021bcf8a3c1f39f4c3c84170a452f655e8f16efbb9`
- local qualification: `59 passed`
- CoreHPC qualification under the production D008 environment: `59 passed`

The recovery execution reran the identical deterministic frozen scientific calculation solely to persist its outputs through the qualified serialization layer.

#### Primary post-deadline blind external result

The preregistered full-test-set ST-RAE results were:

| Endpoint | n scored | n missing | ST-RAE |
|---|---:|---:|---:|
| CYP1A2 | 748 | 2 | `0.7728950609716935` |
| CYP2C9 | 750 | 0 | `0.5558588275060217` |
| CYP2D6 | 748 | 2 | `1.217061477884744` |
| CYP3A4 | 748 | 2 | `0.5078206616488673` |

The preregistered unweighted four-endpoint macro ST-RAE was:

`0.7634090070028317`

Lower ST-RAE is better.

The result demonstrates heterogeneous external performance across endpoints. CYP2C9 and CYP3A4 produced the lowest external ST-RAE values, CYP1A2 was intermediate, and CYP2D6 was the weakest endpoint and exceeded `1.0`.

No causal explanation for the endpoint heterogeneity is assigned by D008.

#### Organizer-compatible bootstrap characterization

The preregistered secondary organizer-compatible characterization used:

- bootstrap iterations: `1000`;
- RNG: `np.random.default_rng(seed=0)`;
- reporting: mean and population standard deviation across bootstrap iterations.

Results:

| Endpoint | Bootstrap mean | Bootstrap SD |
|---|---:|---:|
| CYP1A2 | `0.7745453137726171` | `0.02728147930356748` |
| CYP2C9 | `0.5571939927014358` | `0.020433515126421893` |
| CYP2D6 | `1.2172319746112334` | `0.05332503578021169` |
| CYP3A4 | `0.5084294889718826` | `0.02156381142675119` |
| Macro | `0.7643501925142921` | `0.016520750512073138` |

These bootstrap quantities remain secondary organizer-compatible characterizations. They do not replace the primary full-test-set ST-RAE values and are not interpreted as the project's historical cluster-bootstrap confidence intervals.

#### Frozen result artifact

The authoritative serialized D008 result is:

`d008_external_evaluation_v1/D008_EXTERNAL_EVALUATION.json`

SHA-256:

`b9f9beeaaa36b6e9bedd65740f966b67bd1958e9c09299c05926dbb6558e3b30`

This artifact is the authoritative D008 external-evaluation result.

#### Claim boundary

The D008 result is described as a:

**post-deadline blind external evaluation of the frozen D007-T121 ensemble on the released OpenADMET CYP direct-inhibition test set.**

It is not an official OpenADMET challenge submission, official challenge score, or prospective leaderboard result.

D008 does not reopen D007.

The external result may not be used to retroactively recalibrate, rerank, replace, or otherwise adapt D007-T121, its 150-member ensemble, its frozen predictions, or any D007 development decision.

No residual analysis, subgroup analysis, alternative metric, recalibration, endpoint-specific rescue analysis, or other result-driven post-hoc investigation was performed under D008.

The D007 development objective and D008 external macro ST-RAE are different estimands produced under different evaluation structures and are not interpreted as a paired generalization-gap statistic.

#### D008 closure

D008 is complete.

The frozen external evidence establishes heterogeneous external generalization of D007-T121, including a marked weakness on CYP2D6. That observation is preserved as external evidence rather than used to alter the frozen model.

Any future investigation motivated by the D008 result must be explicitly prospective, separately scoped, and unable to change the D008 result or retrospectively acquire D008 validation authority.

Observed D008 performance is not grounds for revision of D007 or D008.

# D009 — P1 Pairwise CYP Development Candidate

**Decision date:** 2026-11-07

**Status:** Complete / frozen

## Decision and scope

D009 is complete and frozen. P1 was implemented, qualified, benchmarked, run once across the 150 frozen development cells, characterized against the recovered D007-T121 comparator evidence, and closed without advancement.

The frozen final result is:

- P1 O150: `0.7074933757653159`
- T121 O150: `0.701212576796`
- P1 minus T121: `+0.006280798969315882`
- P1 advances: `false`
- preferred configuration: **D007-T121**

No P1 rerun, rescue, endpoint veto, alternative aggregation, recalibration, external rescoring, or result-driven scientific modification is authorized.

## Original decision and scope

Approve P1 as the first prospective pairwise CYP development candidate for Tripwire-CYP.

P1 tests whether a shared four-endpoint Chemprop D-MPNN trained to predict pairwise differences in CYP direct-inhibition pIC50 can improve held-out absolute-pIC50 prediction relative to frozen D007-T121.

This approval covers methodology design and this decision record only.

It does **not** authorize:

- implementation;
- production pair generation;
- the all-reference cost benchmark;
- model training;
- performance evaluation;
- modification of D007, T121, the frozen T121 ensemble, or D008.

D008 may motivate future scientific questions, including new prospective model designs, but D008 has no architecture-selection, hyperparameter-selection, reference-selection, stopping, validation, or advancement authority for P1.

## Scientific question

On the identical frozen D007 molecule-level development matrix, does the approved P1 pairwise package achieve lower held-out absolute-pIC50 macro ST-RAE than D007-T121?

P1 is a controlled **package comparison**, not a parameter-matched ablation.

It does not presume that pairwise learning will repair CYP2D6 or that the cause of D008's endpoint heterogeneity has been established.

## T121 comparator and authoritative development quantity

P1's comparator is the **single-model D007-T121 development procedure**, not the later frozen 150-checkpoint blind-inference ensemble.

For development cell `c`, T121 trained one model on that cell's frozen training partition. Checkpoint selection and early stopping used held-out **validation macro ST-RAE**, defined as the unweighted macro across CYP1A2, CYP2C9, CYP2D6, and CYP3A4. The retained checkpoint was the checkpoint with the lowest validation macro ST-RAE for that fit.

Let:

```latex
S_c(M)
=
\frac{1}{4}
\sum_{t=1}^{4}
\operatorname{ST\!-\!RAE}_{c,t}(M)
```

denote the retained single model's held-out validation macro ST-RAE in development cell `c`.

The authoritative full-fidelity D007 objective is:

```latex
O_{150}(M)
=
\frac{1}{150}
\sum_{c=1}^{150} S_c(M).
```

The 150 cells are the frozen:

```latex
50\ \text{repetition/fold partitions}
\times
3\ \text{training seeds}.
```

Equivalently, D007 described this as averaging the three seed-level cell scores within each of 50 folds and then averaging those 50 fold values.

The authoritative frozen comparator is:

```latex
O_{150}(\mathrm{T121})
=
0.701212576796.
```

### Source artifact

The existing D007 selection record is:

`cyp/artifacts/cyp_007/finalist_completion_v1/C0_COMPARISON.json`

SHA-256:

`48bd619ebd42b30b0c8862f915b7696e2156e822f48e220789b1563eb46817a8`

The completed D007 record independently documents T121's full-fidelity O150 as `0.701212576796` and defines O150 as the arithmetic mean of the 150 fit-level validation macro ST-RAE values.

This quantity is **not** the score of the later frozen 150-checkpoint ensemble. The blind ensemble was created only after D007 development selection had closed.

P1 must reproduce the intended comparable development scoring procedure: one P1 fit per corresponding development cell, checkpoint selection using held-out absolute-pIC50 validation macro ST-RAE, and one retained cell-level validation macro score entering O150.

## Frozen T121 configuration inherited where specified

Recovered T121 configuration:

- message-passing depth: `4`
- message hidden dimension: `600`
- FFN hidden dimension: `2000`
- FFN layers: `1`
- dropout: `0.4`
- batch size: `16`
- maximum epochs: `50`
- early-stopping patience: `20` validation checks
- warmup epochs: `10`
- initial LR: `1.4283739994469765e-05`
- maximum LR: `0.0008245400010426866`
- final LR: `0.00020141638331344468`

T121 uses stock Chemprop MSE rather than the previously evaluated task-balanced loss.

The existing pipeline fits per-endpoint target standardization using the training partition only.

D007-T121 remains frozen regardless of P1 outcome.

## P1 architecture

P1 uses a two-component shared Chemprop 2.3.1 D-MPNN.

For molecules `A` and `B`:

```latex
h_A=E_\theta(A),
\qquad
h_B=E_\theta(B),
```

where each embedding has dimension `600` and the same encoder parameters are used for both molecules.

The pair function `G` receives ordered concatenation:

```latex
[h_A,h_B]\in\mathbb{R}^{1200}.
```

The approved pair head is:

- input dimension: `1200`;
- one `2000`-unit hidden layer;
- T121 activation;
- dropout `0.4`;
- four endpoint outputs;
- the same `G` parameters for both orientations.

The reported delta is:

```latex
\widehat{\Delta z}_t(A,B)
=
\frac{
G_t(h_A,h_B)-G_t(h_B,h_A)
}{2}.
```

No additional width search or parameter-matching experiment is authorized for P1.

### Deterministic symmetry guarantees

In deterministic evaluation mode:

```latex
\widehat{\Delta z}_t(A,B)
=
-\widehat{\Delta z}_t(B,A)
```

and:

```latex
\widehat{\Delta z}_t(A,A)=0
```

are required architecture invariants, subject only to ordinary floating-point arithmetic.

Training-mode stochastic symmetry is not guaranteed. Dropout is `0.4`, and ordinary dropout masks are not assumed to be coupled between ordered evaluations.

Batching both orientations does not imply shared dropout masks.

No coupled-dropout machinery is introduced solely to impose training-time symmetry.

Cycle/transitivity residuals are diagnostic only. The unrestricted antisymmetric head does not guarantee:

```latex
\widehat{\Delta}(A,B)
+
\widehat{\Delta}(B,C)
=
\widehat{\Delta}(A,C).
```

## Parameter accounting

Before training authority is considered, qualification must record:

- T121 total parameter count;
- T121 trainable parameter count;
- P1 total parameter count;
- P1 trainable parameter count.

P1 is expected to have more head parameters because the pair-head input is 1200-dimensional rather than the pointwise model's 600-dimensional molecular representation.

Parameter counts are transparency measures.

P1 is a controlled package comparison, **not a parameter-matched ablation**.

No width search or parameter-matching experiment is required for P1.

## Molecule-level splits

P1 uses the identical frozen D007 molecule-level development partitions.

Pair construction occurs only after molecule assignment.

No molecule outside a cell's training partition may contribute to that cell's pairwise training.

No new split generation is authorized.

## Pair eligibility and missing labels

For endpoint `t`, pair `(A,B)` has an eligible delta target only when both training labels are observed.

Define:

```latex
M_{ABt}
=
\begin{cases}
1,& y_{A,t}\text{ and }y_{B,t}\text{ are both observed},\\
0,& \text{otherwise}.
\end{cases}
```

For `M_{ABt}=1`:

```latex
\Delta y_t(A,B)
=
y_{A,t}-y_{B,t}.
```

No endpoint label is imputed.

No missing target is replaced by a self-pair, prediction, surrogate value, validation label, protected-test label, or D008 label.

If `n_t<2` in a training partition, endpoint `t` has no valid within-partition pairwise supervision and must be explicitly reported.

Existing-artifact accounting found zero such cases across the 50 frozen D007 partitions.

## Pair sampling

Pairs are sampled on-the-fly from the corresponding training partition.

Sampling is uniform over ordered distinct pairs:

```latex
A\ne B.
```

The full `N(N-1)` pair universe is not materialized or represented as independent experimental evidence.

A sampled pair may contain zero to four eligible endpoint targets.

Pairs with zero eligible endpoints are classified as:

`no_supervision`

and:

- produce no optimizer update;
- are rejected and resampled;
- are counted explicitly.

Generated pairs are dependent transformations of the original molecular measurements, not independent new measurements.

## Fold-specific pair weighting

For training-partition size `N` and endpoint-specific observed-label count `n_t`, uniform ordered-distinct pair sampling gives:

```latex
q_t
=
\frac{n_t(n_t-1)}{N(N-1)}.
```

The approved endpoint weight is:

```latex
w_t
=
\frac{N-1}{n_t-1},
\qquad n_t\ge2.
```

Therefore:

```latex
q_t w_t
=
\frac{n_t}{N}.
```

This identity supports matching the **endpoint label mixture in the population limit**.

It does **not** establish equivalence of:

- finite-minibatch weighting;
- stochastic gradients;
- molecule exposure;
- pair dependence;
- optimization trajectories;
- or the complete pointwise and pairwise objectives.

### Recovered ranges across the 50 frozen partitions

Training-label counts:

- CYP1A2: `1062–1101`
- CYP2C9: `965–1008`
- CYP2D6: `1123–1157`
- CYP3A4: `1766–1815`

Approved `w_t` ranges:

- CYP1A2: `3.41–3.53628652215`
- CYP2C9: `3.72492552135–3.89107883817`
- CYP2D6: `3.24480968858–3.3431372549`
- CYP3A4: `2.06780595369–2.12521246459`

Uniform-pair eligibility ranges:

- CYP1A2: `0.0800199925348–0.0860538113788`
- CYP2C9: `0.0660989336745–0.072124050502`
- CYP2D6: `0.089528790901–0.0950345011053`
- CYP3A4: `0.221475410395–0.233939748263`

Weights are derived from training-partition membership and training-label availability only.

Performance cannot alter them.

## Approved P1 loss

P1 uses:

```latex
L_{\mathrm{P1}}
=
\frac{
\displaystyle
\sum_{j,t}
M_{jt}w_t
\left(
\widehat{\Delta z}_{jt}
-
\Delta z_{jt}
\right)^2
}{
\displaystyle
\sum_{j,t}M_{jt}w_t
}.
```

The denominator is explicitly:

```latex
\sum M w.
```

This deliberately differs from stock Chemprop MSE's observed-entry-count denominator.

The normalized weighted loss is intended to control relative endpoint contribution without allowing overall loss scale to change merely because a differently weighted endpoint appears in a particular minibatch.

P1 loss and T121 pointwise training loss are different objectives.

Their numerical training-loss values must not be compared as though they measured the same quantity.

## Target transformation and delta inversion

For each training partition and endpoint `t`, fit the training-only scaler:

```latex
z_t
=
\frac{y_t-\mu_t}{s_t}.
```

The pairwise training target is:

```latex
\Delta z_t(A,B)
=
z_{A,t}-z_{B,t}
=
\frac{y_{A,t}-y_{B,t}}{s_t}.
```

The training mean cancels.

At inference, convert the predicted standardized delta back to original pIC50 difference by:

```latex
\widehat{\Delta y}_t(A,B)
=
s_t\widehat{\Delta z}_t(A,B).
```

No scaler mean is added to a delta.

No validation, protected-test, or D008 label contributes to scaler fitting.

## Optimization and LR budget

Recovered D007 training-partition sizes are:

- `3751`: 1 partition;
- `3752`: 43 partitions;
- `3753`: 6 partitions.

At batch size `16`, every partition produces exactly:

```latex
235
```

T121 optimizer updates per molecule epoch.

P1 therefore defines one **pseudo-epoch** as exactly:

```latex
235\ \text{optimizer updates}.
```

A pseudo-epoch is an optimization-budget unit, not exhaustive traversal of the pair universe.

### Frozen schedule

- pair-row batch size: `16` initially;
- validation cadence: every `235` optimizer updates;
- warmup: `2350` optimizer updates;
- maximum schedule: `11750` optimizer updates;
- maximum validation opportunities: `50`;
- early-stopping patience: `20` validation checks;
- initial LR: `1.4283739994469765e-05`;
- maximum LR: `0.0008245400010426866`;
- final LR: `0.00020141638331344468`.

The Noam-like LR trajectory is mapped to the same optimizer-update breakpoints as T121.

Equal epoch counts are not claimed to establish equal training exposure.

### Required budget reporting

Every P1 cell must preserve:

- `N`;
- each `n_t`;
- each `q_t`;
- each `w_t`;
- pair attempts;
- accepted pair rows;
- `no_supervision` rejections;
- eligible target contributions by endpoint;
- weighted target contribution by endpoint;
- physical and effective batch size;
- optimizer updates;
- warmup updates;
- maximum scheduled updates;
- actual updates completed;
- validation checks;
- early-stopping state.

These quantities do not convert pairs into independent experimental observations.

## Reference-based absolute reconstruction

For held-out query `Q` and endpoint `t`, references are exactly the endpoint-labeled molecules in that cell's training partition:

```latex
R_t^{\mathrm{train}}.
```

No validation, protected-test, or D008 molecule may serve as a reference for development evaluation.

For training reference `R_j`:

```latex
\widehat{\Delta y}_t(Q,R_j)
=
s_t\widehat{\Delta z}_t(Q,R_j).
```

Then:

```latex
\widehat y_t(Q\mid R_j)
=
y_{j,t}
+
\widehat{\Delta y}_t(Q,R_j).
```

The approved P1 absolute estimator is:

```latex
\widehat y_t(Q)
=
\frac{1}{|R_t^{\mathrm{train}}|}
\sum_{R_j\in R_t^{\mathrm{train}}}
\widehat y_t(Q\mid R_j).
```

The resulting prediction is in original pIC50 units before qualified ST-RAE scoring.

Reference-derived dispersion may be recorded only as:

**uncalibrated reference-prediction dispersion.**

It has no calibrated-uncertainty, attrition, or independent selection authority.

## All-reference validation-cost benchmark

Before any long P1 development run, a bounded operational benchmark must measure all-reference validation cost on the intended execution hardware.

It must report at minimum:

- held-out molecule count;
- endpoint-specific training-reference counts;
- total pair evaluations;
- wall time;
- peak accelerator memory;
- throughput.

The benchmark is operational only.

It may establish that the approved estimator is computationally infeasible and motivate a separately approved prospective approximation.

It cannot silently alter the estimator.

D009 does **not** authorize or launch this benchmark.

## Comparable validation and checkpoint selection

P1 uses the same scientific validation quantity as T121:

**held-out absolute-pIC50 macro ST-RAE across the four CYP endpoints.**

At each validation check:

1. P1 produces held-out absolute-pIC50 predictions using training references only;
2. those predictions are scored through the existing qualified ST-RAE path;
3. the four endpoint ST-RAEs are averaged without endpoint weighting;
4. the checkpoint with the lowest validation macro ST-RAE is retained;
5. early stopping monitors that same validation macro quantity.

The retained single-model cell score `S_c(P1)` enters O150.

The pairwise training loss does not enter O150.

## Prospective advancement rule

The endpoint-veto question is closed:

**P1 has no endpoint-harm veto.**

Per-endpoint results are mandatory reporting but do not override the primary macro rule.

The sole advancement rule is:

```latex
P1\text{ advances over T121}
\iff
O_{150}(P1)
<
0.701212576796.
```

where:

```latex
O_{150}(P1)
=
\frac{1}{150}
\sum_{c=1}^{150}S_c(P1).
```

Any **strictly lower** O150 qualifies.

There is no minimum effect-size requirement.

### Meaning of advancement

This is a **development-selection rule**.

A P1 advancement means only that P1 achieved a lower mean validation macro ST-RAE than T121 under the frozen D007 150-cell development procedure.

It does **not** by itself establish:

- statistical significance;
- a practically meaningful effect size;
- unbiased generalization performance;
- fresh external validation;
- superiority on D008;
- or correction of CYP2D6 external behavior.

The 150 cells are correlated because they reuse the same finite development population across overlapping folds and seeds.

T121 was itself selected using this development matrix.

Therefore the P1-versus-T121 O150 comparison is not presented as fresh unbiased validation.

Per-cell paired differences and per-endpoint results must be preserved and reported as characterization, but they do not replace the frozen advancement rule.

### No endpoint veto

No endpoint-harm veto applies.

The rationale is continuity with D007's established macro development objective.

This rationale does not assert that D008 cannot motivate new prospective scientific designs. D008 may motivate new questions, but its observed labels and performance cannot select, validate, stop, or advance P1.

## Evaluation boundary

The disclosed internal test cannot become fresh validation.

D008 labels are already observed and cannot be used for:

- P1 architecture selection;
- pair sampling;
- loss or weighting selection;
- reference selection;
- hyperparameter selection;
- checkpoint selection;
- early stopping;
- advancement;
- recalibration.

No retrospective D008 rescoring is authorized by D009.

A new prospective external-generalization claim requires new unseen evidence.

## Diagnostic-integrity readiness

The post-D008 Check-1 result remains:

- member-artifact identity: verified;
- ensemble-artifact identity: verified;
- exact 150-member membership: **PASS**;
- molecule coverage across all 150 members and 750 molecules: **PASS**;
- required endpoint schema: **PASS**;
- numerical member-to-ensemble consistency: **UNRESOLVED**.

No numerical tolerance was manufactured.

Therefore:

- Check 1 is a **partial pass**;
- numerical consistency remains unresolved;
- I1 remains **NOT CLEARED**;
- no residual-risk waiver is implied by D009;
- design approval does not constitute acceptance of that unresolved numerical risk for training.

A subsequently demonstrated material technical defect requires correction and adjudication before model interpretation.

## Result-driven changes

Observed P1 results cannot retroactively change:

- the architecture;
- loss;
- sampler;
- weights;
- target transformation;
- update/LR budget;
- reference estimator;
- validation quantity;
- checkpoint-selection rule;
- or advancement rule defined here.

Results may motivate a **separately specified prospective future candidate**.

Such a candidate must receive its own methodology and evaluation boundary and cannot rewrite P1's completed comparison.

A demonstrated technical defect is different from a disappointing scientific result: a genuine defect may require correction, adjudication, and an explicitly documented disposition.

## Historical implementation-readiness gates

D009 initially authorized design only.

Before implementation authority was considered, the record required:

1. preserve the recorded Check-1 partial result and unresolved numerical limitation;
2. specify and qualify exact T121 and P1 total/trainable parameter counting;
3. review the implementation plan for the shared multicomponent encoder, antisymmetric pair head, normalized weighted loss, and sampler;
4. preregister synthetic qualification tests for:
   - molecule-level split isolation;
   - pair eligibility;
   - fold-specific `n_t,q_t,w_t`;
   - `no_supervision` handling;
   - training-only target scaling;
   - delta inversion;
   - deterministic evaluation antisymmetry;
   - deterministic evaluation self-zero;
   - train-mode finite forward/backward behavior without symmetry claims;
   - training-reference-only reconstruction;
   - all-reference arithmetic averaging;
   - absolute-pIC50 ST-RAE routing;
5. specify the bounded all-reference validation-cost benchmark;
6. verify that no D008 information enters implementation qualification or advancement logic.

The subsequent D009 implementation and compute evidence closed these gates without reopening the scientific design or advancement rule.

Implementation approval did not by itself constitute production-training approval.

Production execution and closure are recorded below as frozen evidence.

### Implementation record — representative P1 runtime benchmark

**Record date:** 2026-11-08

The accepted D009 P1 training-runtime benchmark artifact is:

`/scratch/user/mhuang8/p1_training_runtime_rep01_fold01_seed20261101_warm10_measured100.json`

SHA-256:

`f918775490b054de548f8596cb7c68155b105e91f3c12a9bf05eaf79ebfd32df`

The benchmark used one frozen D007 development cell on one NVIDIA L40S and ran 10 warmup optimizer updates followed continuously by 100 measured optimizer updates. Warmup was excluded from the measured timing and optimizer/scheduler state was not reset between warmup and measured updates.

The complete measured-region training timing was:

`0.05273915853991639` seconds per optimizer update.

The representative extrapolation for the frozen P1 training-update budget is:

`11,750 updates/cell × 150 cells = 1,762,500 training updates`

which projects to approximately:

`25.82` GPU-hours for measured training-update work.

The separately closed D009 all-reference validation-inference projection is approximately:

`4.40` GPU-hours.

The combined approximately `30.22` GPU-hours is recorded only as a **representative measured-component subtotal** for training updates plus validation inference. It is not a complete experiment-runtime measurement, not a proven upper bound, and has no validation-performance, checkpoint-selection, stopping, model-selection, calibration, or scientific advancement authority.

The runtime benchmark excludes loading, caller-side preprocessing, checkpoint/artifact serialization, and validation scoring where those operations were not part of the measured region. The one-cell / one-L40S / 30-minute execution layout remains prospective only and is not itself a production submission authorization.

Implementation gates qualified to date:

- all-reference validation-cost readiness: **PASS**;
- P1 training/orchestration synthetic qualification: **PASS**;
- bounded P1 training-runtime benchmark: **accepted as representative compute evidence**;
- checkpoint save/reload/inference and artifact/failure qualification: **PASS**;
- production cell wrapper, 150-cell preflight/orchestration, and completion aggregation synthetic qualification: **PASS**.

This implementation record did not itself authorize production. The subsequent D009 production execution is recorded below and is now frozen.

## Production execution and integrity closure

D009 P1 production ran on CoreHPC as Slurm array job `2958137`.

The execution covered exactly the 150 frozen D007 development cells:

- 5 repetitions;
- 10 folds per repetition;
- 3 training seeds per repetition/fold cell;
- one P1 cell per task;
- one NVIDIA L40S per cell.

Transferred production log evidence contains 150 `2958137_*.out` task logs with task IDs `0..149`; each records `NVIDIA L40S` and `=== CELL COMPLETE ===`.

The post-production integrity gate is:

`artifacts/d009_closure_workspace/p1_d009_postproduction_preflight_20261108.json`

SHA-256:

`9ea445ecdabf07f13884a89ddb8d2dd9854b2d3ba9657055e123999f421adbd3`

Frozen state:

- 150 expected cells;
- 150 complete;
- 0 absent;
- 0 incomplete/failed;
- protected internal test excluded;
- D008 excluded;
- performance-driven scheduling `false`.

The transferred local closure package intentionally contains lightweight per-cell evidence only: 150 `manifest.json`, 150 `metrics.json`, 150 `run_cell.json`, and 150 `SHA256SUMS.txt`. It contains 0 local `best.ckpt` payloads by design.

## Final P1 versus T121 result

The authoritative final P1 O150 artifact is:

`artifacts/d009_closure_workspace/p1_d009_o150_result_20261108.json`

SHA-256:

`b277f4ccd9138b688ff20bfaf2378ebfcb66bc118ab5943df48027168adc0e2b`

It preserves the frozen advancement result:

| Quantity | Value |
| --- | ---: |
| P1 O150 | `0.7074933757653159` |
| T121 O150 | `0.701212576796` |
| P1 minus T121 | `+0.006280798969315882` |
| P1 advances | `false` |

The final decision is that **P1 does not advance** and **D007-T121 remains preferred**.

Characterization has no advancement authority. It cannot alter the frozen macro O150 rule or create an endpoint-level veto or rescue criterion.

## Required closure characterization

The D009 closure characterization artifact is:

`artifacts/d009_closure_workspace/d009_p1_closure_characterization_20261109.json`

SHA-256:

`611ec29969b675fa46de710ca14ec206c6ca3fff8006f5b199efced1e79a50cd`

The recovered D007-T121 comparator package is:

`artifacts/d009_closure_workspace/d009_t121_comparator_20261109/`

Its transfer archive is:

`artifacts/d009_freeze_transfer/d009_t121_comparator_20261109.tar.gz`

SHA-256:

`580b44955b170a4e30647b537ffe54940374d7e4fc945565f1ec4d5ba002ae60`

The comparator package contains 150 `result.json`, 150 `cell_plan.json`, and 150 `provenance.json` files. Cells were paired by explicit `(repetition, fold, training_seed/seed)` identity, not by directory order. No duplicate, missing, or extra identities were detected.

As a direct internal consistency check, the arithmetic mean of the recovered 150 T121 cell macro ST-RAE values is:

`0.7012125767956957`

The direct difference from the frozen scalar `0.701212576796` is:

`-3.043121310497554e-13`

No new numerical tolerance is introduced and this check is not a new gate.

The identity-matched paired macro difference summary, P1 minus T121, is:

| Statistic | Value |
| --- | ---: |
| n | `150` |
| mean | `0.0062807989696201825` |
| median | `0.007745555153990058` |
| sample SD | `0.017458604390571973` |
| minimum | `-0.03154866274296275` |
| maximum | `0.056337123105406506` |
| P1 lower count | `56` |
| P1 equal count | `0` |
| P1 higher count | `94` |

The four identity-matched per-endpoint paired comparisons are:

| Endpoint | P1 mean | T121 mean | Mean P1 minus T121 | Median diff | P1 lower | P1 higher |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CYP1A2 | `0.8155572297028921` | `0.8039443572593442` | `0.01161287244354784` | `0.010018096511007213` | `62` | `88` |
| CYP2C9 | `0.6158902956632285` | `0.6098174041358858` | `0.006072891527342696` | `0.0027106702077795974` | `73` | `77` |
| CYP2D6 | `0.9119082278829614` | `0.9183171939206107` | `-0.006408966037649143` | `-0.00915635314767771` | `83` | `67` |
| CYP3A4 | `0.48661774981218114` | `0.4727713518669417` | `0.013846397945239352` | `0.013565696223148294` | `50` | `100` |

Lower ST-RAE is better. This characterization records that P1 is higher on average for macro ST-RAE and for CYP1A2, CYP2C9, and CYP3A4, while lower on average for CYP2D6. No mechanism is assigned.

## Evidence inventory and provenance

The repository-side D009/P1 evidence inventory is:

`artifacts/d009_closure_workspace/d009_p1_evidence_inventory_20261109.json`

SHA-256:

`116e39fc3289832450c3122f7a38dee0bbe1e6e93d392b387bdafc39b852568c`

The inventory records local SHA-256 hashes for the lightweight closure evidence, including:

- all 150 transferred P1 cell manifests;
- all 150 P1 metrics files;
- all 150 P1 run-cell records;
- all 150 P1 per-cell `SHA256SUMS.txt` files;
- all 150 T121 comparator result files;
- all 150 T121 comparator cell plans;
- all 150 T121 comparator provenance files;
- checkpoint identities recorded by those cell artifacts;
- final production source/test identities;
- qualification evidence preserved in `p1_corehpc_stage_20261107/`;
- validation-cost benchmark;
- training-runtime benchmark;
- initial production preflight;
- production sbatch wrapper;
- transferred production logs/accounting evidence;
- post-production preflight;
- authoritative O150 artifact;
- final characterization artifact;
- lightweight transfer archive SHA-256;
- T121 comparator transfer archive SHA-256;
- full CoreHPC checkpoint-bearing freeze path and SHA-256.

The lightweight P1 transfer archive is:

`artifacts/d009_freeze_transfer/d009_p1_closure_20261108.tar.gz`

SHA-256:

`ffeb387da7f3ab746bf61db7661855b29bf93a3eb97b9cac366f79478e2f3243`

The full checkpoint-bearing CoreHPC freeze remains:

`/scratch/user/mhuang8/d009_p1_freeze_20261108.tar.gz`

SHA-256:

`f77e6815b131da5caf69886e367a538f896e0aa7ee6e42076ae84a1ed3dc8d3e`

The inventory distinguishes local lightweight evidence from checkpoint payloads. It does not claim local checkpoint-byte verification because checkpoint bytes are not present in the local closure package.

## Compute evidence preserved

The accepted bounded training-runtime benchmark remains:

`artifacts/d009_closure_workspace/p1_training_runtime_rep01_fold01_seed20261101_warm10_measured100.json`

SHA-256:

`f918775490b054de548f8596cb7c68155b105e91f3c12a9bf05eaf79ebfd32df`

It preserves:

- complete measured timing: `0.05273915853991639` seconds per optimizer update;
- approximately `25.82` GPU-hours projected training;
- approximately `4.40` GPU-hours separately projected validation inference;
- approximately `30.22` GPU-hours representative measured-component subtotal;
- subtotal is not complete experiment runtime and not a proven upper bound.

The accepted all-reference validation-cost benchmark remains:

`artifacts/d009_closure_workspace/p1_real_benchmark_rep01_fold01_seed20261101_chunk8192.json`

It remains operational compute evidence only and has no validation-performance, checkpoint-selection, stopping, model-selection, calibration, or advancement authority.

## Post-D008 I1 reconciliation

The existing post-D008 diagnostic/I1 record remains:

- member identity/membership: **PASS**;
- molecule coverage: **PASS**;
- endpoint schema: **PASS**;
- numerical member-to-ensemble consistency: **UNRESOLVED**;
- I1: **NOT CLEARED**.

No existing later artifact or record was found that resolves numerical member-to-ensemble consistency. No numerical tolerance was invented. No new external evaluation was performed. D008 labels were not reopened.

## Artifact preservation status

The full checkpoint-bearing freeze currently remains at:

`/scratch/user/mhuang8/d009_p1_freeze_20261108.tar.gz`

SHA-256:

`f77e6815b131da5caf69886e367a538f896e0aa7ee6e42076ae84a1ed3dc8d3e`

The repository/session record does not unambiguously identify a persistent backed-up destination for that full freeze. This is an operational item requiring human confirmation.

No CoreHPC freeze was moved or deleted by this closure record.

## Limitations

P1 does not establish the cause of D008 endpoint heterogeneity.

A P1 development win would establish only that the approved pairwise package achieved the lower frozen D007 development objective.

It would not establish that:

- pairwise learning alone caused the difference;
- generated pairs created additional independent experimental information;
- CYP2D6 external generalization was repaired;
- external distribution shift caused D008;
- D008 would have improved prospectively;
- reference dispersion is calibrated uncertainty;
- or the O150 difference is statistically significant or practically important.

## Governing principle

Change the learning formulation while preserving the strongest available controls: identical molecule-level development partitions, training-only transformations and references, prospectively fixed pair sampling and weighting, matched optimizer-update/LR budget, identical held-out absolute-pIC50 validation quantity, and the existing qualified ST-RAE metric.

Generated pairs increase training representations, not experimental information.

D007 and D008 remain frozen evidence.

## Revisit when

Revisit D009 only if a demonstrated technical or integrity defect requires adjudication, correction, and an explicitly documented disposition.

Do not revisit D009 merely because P1 lost scientifically, because an endpoint-level characterization is disappointing, or because a future candidate design is desired.

The frozen result may not be changed by rerun, rescue, endpoint veto, alternative aggregation, recalibration, result-driven modification, or external rescoring.

Any future model concept must be specified prospectively outside D009 and cannot rewrite this closure.

# D010 — P2 Four-Isoform Exact-ANIL Meta-Regression

**Decision date:** 2026-11-09

**Status:** Complete / frozen

## Purpose

D010 is complete and frozen. P2 was implemented, qualified, benchmarked, run once across the 150 frozen D007 development cells, characterized against the recovered D007-T121 comparator evidence, and closed without advancement.

The frozen final result is:

- P2 O150: `0.7106082085193788`
- T121 O150: `0.701212576796`
- P2 minus T121: `+0.0093956317233788`
- P2 advances: `false`
- preferred configuration: **D007-T121**

No P2 rerun, first-order fallback, endpoint rescue, checkpoint reselection, rescoring, split generation, or post-result modification is authorized.

D010 governs P2, a prospective four-isoform exact-ANIL meta-regression candidate evaluated against the frozen D007-T121 comparator.

P1 is closed under D009 and is not modified, rerun, rescued, or incorporated into P2.

P2 tests whether a shared molecular representation and task-head initialization, meta-learned specifically so that one support-gradient step adapts an isoform's output mapping, improves new-compound prediction across the four known CYP isoforms relative to frozen D007-T121.

The four tasks are exactly:

- CYP1A2 direct-inhibition pIC50;
- CYP2C9 direct-inhibition pIC50;
- CYP2D6 direct-inhibition pIC50;
- CYP3A4 direct-inhibition pIC50.

P2 concerns prediction for new compounds within these four known isoforms. It does not test or claim few-shot generalization to a previously unseen isoform.

## Development evidence and comparator

P2 reuses the exact frozen D007 development procedure:

- 50 frozen repetition/fold molecule partitions;
- three training seeds: `20261101`, `20261102`, and `20261103`;
- exactly 150 development cells.

The sole comparator is frozen D007-T121:

```latex
O_{150}(\mathrm{T121}) = 0.701212576796.
```

The 150 D007 cells are reused development evidence. They are not untouched confirmation data, and their repeated use does not make them independent external evidence.

No additional model baseline or automatic ablation campaign is introduced by D010.

## Data firewall

For every P2 cell, the frozen compound-level training/validation boundary applies across all endpoints.

Validation molecules and validation labels may not enter:

- meta-training;
- episode construction;
- target-scaler fitting;
- support adaptation.

Held-out validation labels may be used only for the specified:

- ST-RAE scoring;
- checkpoint selection;
- early stopping;
- prospective P2 development-advancement rule.

No validation molecule or validation label may contribute to an inner adaptation step.

The protected internal test cannot enter any P2 procedure.

D008 evidence cannot enter any P2 procedure, including model construction, training, adaptation, checkpoint selection, stopping, advancement, or post-result rescue.

New partitions of molecules already used in development do not create independent confirmation. Any future claim of independent external generalization requires genuinely untouched compounds or assays.

## Model architecture

Each P2 cell is trained from scratch. Trained T121 weights are not imported.

P2 reuses the T121 Chemprop 2.3.1 architecture where applicable:

- BondMessagePassing;
- message-passing depth 4;
- molecular representation dimension 600;
- normalized aggregation;
- aggregation norm 100;
- ReLU;
- no batch normalization;
- shared `600 -> 2000` hidden layer;
- ReLU;
- dropout 0.4;
- final `2000 -> 4` linear regression output.

Let:

- `\theta` denote the molecular encoder parameters;
- `\psi` denote the shared `600 -> 2000` hidden-layer parameters;
- `w_t,b_t` denote the final linear output weight vector and scalar bias for isoform `t`.

The shared encoder and hidden layer are meta-learned across the four isoform tasks.

## Inner-adaptation boundary

For task `t`, inner adaptation changes only:

- `w_t`, the selected isoform's final output weight vector;
- `b_t`, the selected isoform's final output bias.

Exactly one inner gradient step is taken:

```latex
(w'_t,b'_t)
=
(w_t,b_t)
-
0.01\nabla_{w_t,b_t}L^{S}_t.
```

The inner learning rate is therefore fixed at:

```latex
\alpha = 0.01.
```

No inner update is permitted to:

- encoder parameters `\theta`;
- shared hidden-layer parameters `\psi`;
- final-output parameters belonging to the other three isoforms.

Final-output-only adaptation and exact-versus-first-order differentiation are separate methodological choices. D010 freezes final-output-only adaptation together with exact differentiation through that adaptation.

## Episode construction

Every outer optimizer update contains exactly four episodes:

1. one CYP1A2 episode;
2. one CYP2C9 episode;
3. one CYP2D6 episode;
4. one CYP3A4 episode.

There is no independent stochastic task selection and no task-frequency weighting.

For each task `t`, an episode contains:

- 13 support molecules;
- 3 query molecules.

Eligible molecules must:

- belong to that cell's training partition;
- have an observed label for the selected isoform.

Support and query molecules are molecule-disjoint.

Compound identity defines the support/query boundary across endpoints. A compound assigned to one side of an episode cannot supply information across that boundary through another endpoint.

Only the selected isoform's label is consumed by that task episode. Missing task labels are not imputed.

Each outer update therefore contains:

- four task episodes;
- 52 support-molecule appearances;
- 12 query-molecule appearances;
- 64 sampled molecule appearances in total.

The 13-support/3-query construction is the frozen operationalization of the proposed approximately 80:20 support/query ratio at the inherited 16-molecule scale.

## Target transformation and support loss

P2 reuses the existing cell-specific training-only target-scaling machinery.

For task `t`, the support objective is the arithmetic mean squared error over its 13 observed standardized support labels:

```latex
L^{S}_t
=
\frac{1}{13}
\sum_{i\in S_t}
(\hat z_{i,t}-z_{i,t})^2.
```

No validation information participates in scaler fitting.

Exactly one inner step at learning rate 0.01 is taken from this support objective.

## Meta-training dropout

Dropout 0.4 remains active during both:

- meta-training support forward passes;
- meta-training query forward passes.

Ordinary dropout behavior is used.

D010 introduces no coupled-dropout-mask machinery or other mask-control mechanism.

## Exact-ANIL outer objective

Following the one-step support adaptation for task `t`, query loss is the arithmetic mean standardized MSE over its three molecule-disjoint query compounds:

```latex
L^{Q}_t
=
\frac{1}{3}
\sum_{i\in Q_t}
(\hat z'_{i,t}-z_{i,t})^2.
```

The four task query losses contribute equally:

```latex
L_{\mathrm{outer}}
=
\frac{1}{4}
\left(
L^{Q}_{1A2}
+
L^{Q}_{2C9}
+
L^{Q}_{2D6}
+
L^{Q}_{3A4}
\right).
```

P2 uses exact ANIL.

Differentiation is retained through the support-gradient calculation. The support gradient must not be detached or replaced with a first-order approximation.

Consequently, the outer gradient includes the dependence of the adapted `w'_t,b'_t` on:

- their meta-initialization;
- the support features produced by `\theta` and `\psi`.

Therefore:

- `\theta` receives no inner update but receives exact through-adaptation outer query gradients;
- `\psi` receives no inner update but receives exact through-adaptation outer query gradients;
- `w_t,b_t` receive the one-step inner update and corresponding exact meta-gradient;
- the other three task outputs are not inner-adapted by task `t`.

## Rationale for exact ANIL

Exact ANIL is selected for fidelity to P2's defined post-support-adaptation query objective, not because exact ANIL has been demonstrated to outperform first-order ANIL for CYP regression.

P2 explicitly defines one support-gradient step as the mechanism by which an isoform conditions its predictor. Exact ANIL retains the derivative through that defined adaptation operation when optimizing subsequent query performance.

Collins et al. provide precedent that both exact and first-order ANIL variants can learn shared representations. That work does not establish superiority of exact ANIL for the present four-isoform CYP regression problem.

First-order ANIL therefore remains an unrejected alternative. Under D010 it has no:

- automatic fallback authority;
- automatic comparison-campaign authority;
- post-result rescue authority.

D010 does not assume that the 13-molecule support size or dropout favors exact over first-order ANIL. It does not assume that an inner learning rate of 0.01 makes the omitted first-order term negligible. It also makes no claim about the incremental runtime or memory burden of exact differentiation before that cost is measured.

## Outer optimization

The four task episodes jointly constitute exactly one outer optimizer update.

The task episodes may execute sequentially for memory efficiency. If they do, each task contributes exactly one quarter of its query objective to accumulated outer gradients.

There is:

- no optimizer step between task episodes;
- no scheduler step between task episodes;
- exactly one Adam optimizer step after all four task episodes;
- exactly one NoamLR scheduler step after all four task episodes.

Sequential execution is a computational implementation of the frozen equal four-task objective and may not change task weighting.

## Training budget and learning-rate schedule

One P2 pseudo-epoch is defined as:

```latex
235
```

outer optimizer updates.

Because each outer update contains four task episodes, one pseudo-epoch contains:

```latex
235\times4=940
```

task episodes.

The frozen schedule is:

- validation every 235 outer updates;
- warmup through outer update 2,350;
- maximum 11,750 outer updates;
- maximum 50 validation opportunities;
- early-stopping patience 20 validation checks;
- `min_delta = 0`.

The outer optimizer is Adam.

The outer NoamLR trajectory is:

- initial learning rate `1.4283739994469765e-05`;
- maximum learning rate `0.0008245400010426866`;
- maximum reached at outer update 2,350;
- final learning rate `0.00020141638331344468`;
- final schedule point at outer update 11,750.

These values preserve T121's optimizer-update and learning-rate breakpoints. They do not assert equivalent molecule exposure between T121 and P2.

The inner learning rate remains fixed at 0.01 and is not controlled by NoamLR.

## Evaluation-time adaptation

Dropout is disabled during:

- evaluation-time support adaptation;
- validation prediction.

At every validation check, each isoform begins from a separate fresh copy or equivalent fresh state of the checkpoint's unadapted meta-parameters.

Adapted parameters may not carry:

- from one isoform to another;
- from one validation check to another.

For task `t`:

1. use all cell-training molecules having an observed label for `t`;
2. compute the exact arithmetic-mean standardized MSE over that complete training-support population;
3. take exactly one inner gradient step at learning rate 0.01;
4. update only `w_t,b_t`;
5. predict endpoint `t` for every held-out validation molecule;
6. invert the existing training-only scaler to original pIC50.

If the full support population must be processed in minibatches for computational reasons, the implementation must accumulate the complete support squared-error sum and observation count and divide by the complete support count so that the single adaptation gradient corresponds to the arithmetic mean over the entire support population.

Computational minibatching may not become multiple sequential adaptation steps.

No held-out validation molecule or validation label participates in support adaptation.

A validation molecule's four endpoint predictions therefore arise from four independently task-adapted versions of the same unadapted checkpoint state.

## Validation scoring, checkpoint selection, and stopping

The four original-pIC50 validation predictions pass through the existing qualified ST-RAE evaluation machinery.

For development cell `c`:

```latex
S_c(P2)
=
\frac{1}{4}
\sum_{t=1}^{4}
ST\!-\!RAE_{c,t}(P2).
```

The retained checkpoint is the checkpoint with the strictly lowest validation macro ST-RAE.

Early stopping monitors exactly the same quantity with:

- patience 20 validation checks;
- `min_delta = 0`.

Validation labels have authority only for this specified scoring, checkpoint-selection, early-stopping, and subsequent prospective development-advancement procedure.

The meta-training objective has no direct advancement authority.

## Prospective advancement rule

After exactly the frozen 150 development cells:

```latex
O_{150}(P2)
=
\frac{1}{150}
\sum_{c=1}^{150}S_c(P2).
```

The sole comparator is:

```latex
O_{150}(\mathrm{T121})=0.701212576796.
```

P2 advances if and only if:

```latex
\boxed{
O_{150}(P2)<0.701212576796
}
```

An exact tie does not advance.

There is no:

- endpoint veto;
- minimum effect-size requirement;
- secondary model comparator;
- automatic ablation campaign;
- first-order fallback;
- D008 criterion;
- post-result rescue.

Per-cell and per-isoform results are characterization only and cannot override the advancement rule.

## Claim boundary

If P2 advances, the supported claim is limited to:

> P2 achieved lower mean validation macro ST-RAE than frozen D007-T121 under the reused frozen D007 150-cell development procedure.

Advancement does not establish:

- independent external generalization;
- independence of the 150 development cells;
- a causal mechanism;
- correction of the previously observed D008 CYP2D6 behavior.

D008 is already-observed evidence and cannot validate P2.

Independent confirmation requires genuinely untouched future compounds or assays.

## Connected implementation and qualification

After D010 is frozen in the repository, one connected P2 implementation/qualification package is authorized.

Qualification is a single connected unit rather than a sequence of helper-by-helper scientific approvals.

It must demonstrate at minimum:

1. exact frozen four-task identity and order;
2. exactly one episode per task per outer update;
3. exact 13-support/3-query accounting;
4. molecule-disjoint support/query membership;
5. compound-level support/query boundary across endpoints;
6. training-partition-only episode eligibility;
7. training-only target-scaler fitting;
8. exclusion of validation data from meta-training, episode construction, scaler fitting, and support adaptation;
9. exclusion of the protected internal test and D008 from all P2 procedures;
10. no missing-label imputation;
11. only the selected task's `w_t,b_t` change during inner adaptation;
12. encoder, shared hidden layer, and other task outputs receive no inner update;
13. the support-gradient calculation remains differentiable;
14. outer gradients include the dependence of adapted output parameters on support features and their initialization;
15. encoder and shared hidden-layer parameters receive finite exact outer meta-gradients;
16. all four query losses contribute exactly one quarter to the outer objective;
17. dropout is active during meta-training support and query passes;
18. dropout is disabled during evaluation adaptation and prediction;
19. no dropout-mask coupling is introduced;
20. exactly one optimizer step and one scheduler step occur per four task episodes;
21. the `235 / 2,350 / 11,750` NoamLR update mapping is exact;
22. evaluation starts from fresh unadapted checkpoint state independently for every isoform;
23. full-training-support evaluation adaptation implements the exact arithmetic-mean support objective, including when computationally minibatched;
24. validation labels are used only for authorized scoring, checkpoint selection, early stopping, and development advancement;
25. strict-best macro-ST-RAE checkpoint behavior;
26. save/reload/inference equivalence;
27. deterministic frozen 150-cell routing;
28. strict synthetic O150/T121 advancement arithmetic;
29. malformed, nonfinite, incomplete, or mismatched inputs fail closed.

Qualification does not authorize production training.

## Bounded exact-ANIL runtime and memory benchmark

If the connected qualification package passes, a bounded real-workload exact-ANIL runtime/memory benchmark is authorized on the intended L40S outside SLURM.

The benchmark has compute-planning authority only. It has no model-performance or scientific-selection authority.

It must measure:

- complete four-task exact-ANIL outer-update timing, including support forward passes, differentiable inner-gradient calculations, query forward passes, exact meta-backward, Adam update, and NoamLR update;
- timing stability after warmup;
- peak allocated GPU memory;
- peak reserved GPU memory;
- complete four-isoform evaluation-time full-training-support adaptation plus validation-input prediction cost;
- sufficient accounting to project training through 11,750 outer updates per cell;
- sufficient accounting to project validation through at most 50 validation checks per cell;
- the complete 150-cell measured-component workload.

Warmup and measured updates must form one continuous optimizer/scheduler trajectory; benchmark state may not be reset between them.

The benchmark may use held-out validation molecule inputs solely to measure prediction cost. It may not access validation labels or calculate validation performance.

Timing drift must be reported descriptively. D010 establishes no invented drift threshold.

The benchmark must state which costs are measured and which remain excluded, including as applicable:

- data loading;
- preprocessing;
- checkpoint loading;
- checkpoint serialization;
- artifact writing;
- validation scoring;
- other caller-side or orchestration overhead.

Any extrapolation is a representative measured-component projection, not a measured full experiment or a proven runtime upper bound.

Before any production submission, the following must be shown together:

- projected training workload per cell;
- projected validation workload per cell;
- projected total measured-component workload across 150 cells;
- projected per-job workload;
- proposed requested production wall time;
- measured versus unmeasured cost boundary.

P1's production wall time is not automatically inherited by P2.

## Production authority

### Implementation record — complete-model bounded benchmark and production-readiness integration

**Record date:** 2026-11-09

The accepted corrected D010 complete-model bounded benchmark artifact is:

`cyp/artifacts/cyp_010/p2_d010_complete_model_benchmark_rep01_fold01_seed20261101_warm10_measured100.json`

SHA-256:

`b44457583ab37b14a0f36b38b458cf4874f6fe2da7f742c5f81af4f80bf7b9f4`

Artifact type:

`D010_P2_exact_anil_complete_model_bounded_benchmark_v2`

This corrected benchmark supersedes the earlier head-only diagnostic benchmark for runtime projection. The prior head-only benchmark timed `P2MetaHead` over synthetic 600-dimensional embeddings, did not instantiate or optimize the Chemprop encoder, and has no D010 runtime-projection authority.

The accepted corrected benchmark used one NVIDIA L40S and ran 10 continuous warmup outer updates followed by 100 measured outer updates without resetting optimizer or scheduler state.

Parameter accounting:

- complete P2 model total/trainable parameters: `2,025,404`;
- encoder total/trainable parameters: `815,400`;
- meta-head total/trainable parameters: `1,210,004`.

Measured timing and memory:

- mean complete four-task outer update: `0.04574970336048864` seconds;
- early-window mean: `0.045825388645894374` seconds;
- late-window mean: `0.04577984815731532` seconds;
- late-minus-early drift: `-0.00004554048857905585` seconds;
- peak allocated GPU memory: `9,301,794,304` bytes;
- peak reserved GPU memory: `9,500,098,560` bytes;
- four-isoform validation adaptation/prediction: `2.6993121129926294` seconds per check.

Representative measured-component projections:

- projected training: `537.5590144857415` seconds per cell;
- projected <=50 validation checks: `134.96560564963147` seconds per cell;
- combined measured components: `672.524620135373` seconds per cell, approximately `11.21` minutes;
- 150-cell measured-component projection: `100878.69302030595` seconds, approximately `28.02` GPU-hours.

These are representative measured-component projections only. They are not complete experiment runtime measurements and not proven upper bounds.

Excluded costs include one-time loading, SMILES parsing, static graph featurization/cache construction, checkpoint I/O, artifact writing, validation scoring/ST-RAE, checkpoint-selection/early-stopping overhead, and orchestration.

The prospective production topology is one cell per one NVIDIA L40S. The proposed requested wall time is 20 minutes per cell. This requested wall time is prospective and not a demonstrated upper bound.

The connected local production-readiness integration implements and synthetically qualifies:

- complete P2 production cell runner;
- deterministic 150-cell wrapper/preflight;
- checkpoint/artifact layout with manifest, `best.ckpt`, metrics, and `SHA256SUMS.txt`;
- completed/absent/incomplete-failed cell semantics;
- integrity-verified aggregation to the frozen O150 rule;
- synthetic toy-scale production-wrapper qualification.

This implementation record does not authorize real P2 production training, Slurm submission, or development-performance exposure.

### Closure record — production result and characterization

**Closure date:** 2026-11-09

D010 P2 production evidence is frozen from existing artifacts only. No training, inference, rescoring, checkpoint reselection, split generation, scientific amendment, first-order fallback, endpoint rescue, or post-result modification was performed during closure.

Authoritative local D010 artifacts are under:

`cyp/artifacts/cyp_010/`

Verified SHA-256 values:

- corrected complete-model benchmark: `b44457583ab37b14a0f36b38b458cf4874f6fe2da7f742c5f81af4f80bf7b9f4`
- postproduction preflight: `593b77b9b757c80d58af74d9dbdc45eb20df552a43b3b4468c30b89d08c34fbc`
- frozen 150-cell metrics: `8cf466eff7e123356f085f75b8559b40b6f29154c9fed72c23ebb7a08b70fa55`

The requested separate O150 result SHA-256 `07362bb006e6130de436945493f0ec2479c00fa2ca582671f67ed5db35c1c1be` was not physically present as a local file under `cyp/artifacts/cyp_010/` at closure time. The final O150 value is reconstructed directly from the verified frozen 150-cell metrics artifact.

Production integrity evidence records:

- CoreHPC Slurm job `2968876`;
- `150/150` tasks completed;
- 150 `CELL COMPLETE` markers;
- 0 nonempty error logs;
- postproduction preflight: 150 complete, 0 absent, 0 incomplete/failed;
- protected internal test excluded;
- D008 excluded;
- performance-driven scheduling `false`.

The closure characterization artifact is:

`cyp/artifacts/cyp_010/d010_p2_closure_characterization_20261109.json`

SHA-256:

`0cf25012223d31673e9a82dd89334124c24dcd6400da494aeded0abd53aeaf81`

The evidence inventory is:

`cyp/artifacts/cyp_010/d010_p2_evidence_inventory_20261109.json`

SHA-256:

`432a7012fb70985df91441dc78b5999af739059ec3451615efc19cfd59ec8270`

P2 cells were paired to D007-T121 cells only by explicit `(repetition, fold, training_seed/seed)` identity. The characterization verified 150 P2 identities, 150 T121 identities, exact set equality, and zero duplicate, missing, or extra identities.

The final frozen advancement result is:

| Quantity | Value |
| --- | ---: |
| P2 O150 | `0.7106082085193788` |
| T121 O150 | `0.701212576796` |
| P2 minus T121 | `+0.0093956317233788` |
| P2 advances | `false` |

The final decision is that **P2 does not advance** and **D007-T121 remains preferred**.

Per-endpoint paired characterization, using each model's already-selected macro-ST-RAE checkpoint, is:

| Endpoint | T121 mean | P2 mean | Mean P2 minus T121 | P2 improved | P2 worsened | Exact ties |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CYP1A2 | `0.8039443572593442` | `0.8099969589372771` | `+0.006052601677932758` | `63` | `87` | `0` |
| CYP2C9 | `0.6098174041358858` | `0.6210036227472333` | `+0.011186218611347542` | `67` | `83` | `0` |
| CYP2D6 | `0.9183171939206107` | `0.9206907011843659` | `+0.002373507263755171` | `66` | `84` | `0` |
| CYP3A4 | `0.4727713518669417` | `0.49074155120863866` | `+0.01797019934169697` | `44` | `106` | `0` |

All four endpoint mean differences favor T121. CYP3A4 has the largest mean degradation, followed by CYP2C9, CYP1A2, and CYP2D6. This is characterization only; no mechanism is assigned and no endpoint criterion or rescue rule is created.

Checkpoint bytes are not preserved locally by this closure. The checkpoint-bearing production root is recorded as:

`/scratch/user/mhuang8/p2_d010_production_20261109`

The repository/session record does not unambiguously identify a persistent backed-up destination for the checkpoint-bearing production tree. This is an operational preservation item requiring human confirmation.

D010 does not authorize production P2 training or submission.

Production training requires separate human approval after:

1. the connected implementation/qualification package passes; and
2. the bounded exact-ANIL L40S runtime/memory benchmark and full workload projection have been reviewed.

A qualification failure or operational benchmark problem does not authorize silent scientific modification.

## Governing principle

P2 must test the prospectively frozen exact-ANIL hypothesis as written.

Implementation may realize the frozen methodology but may not silently alter:

- data authority;
- task definition;
- episode construction;
- adaptation boundary;
- exact through-adaptation differentiation;
- task weighting;
- dropout policy;
- optimization budget;
- evaluation adaptation;
- checkpoint-selection quantity;
- advancement rule;
- evidence or claim boundary.

First-order ANIL remains an unrejected alternative, but D010 gives it no fallback, comparison, or rescue authority.

## Revisit when

Revisit D010 only if:

- a demonstrated technical or integrity defect invalidates an assumption required by the frozen design;
- a required frozen dependency changes before production;
- the bounded exact-ANIL benchmark demonstrates an operational infeasibility requiring explicit human adjudication before any approximation is considered;
- or a future separately approved scientific decision supersedes D010.

A disappointing P2 result is not grounds to alter or rerun D010.

First-order ANIL is not an automatic fallback or post-result rescue.

# D011 — Bounded Exact-ANIL Inner-Adaptation Tuning Study

**Decision date:** 2026-11-09

**Status:** Approved — prospective tuning design frozen; implementation and production not yet authorized.

## Purpose

D011 is a separately declared tuning study downstream of closed D010.

D010 remains closed. P2 did not advance, and D007-T121 remains the preferred configuration.

D011 asks one comparative question:

> Does any configuration in the predeclared exact-ANIL inner-adaptation grid achieve lower O150 than frozen D007-T121?

D011 does not test or establish that D010's original one-step, inner-LR-0.01 adaptation setting caused D010's loss.

## Frozen candidate grid

D011 varies exactly two quantities:

- inner adaptation learning rate: `{0.001, 0.003, 0.01, 0.03}`;
- number of inner adaptation steps: `{1, 2, 3}`.

The full factorial grid therefore contains exactly 12 configurations.

No other D010 scientific parameter changes.

The LR range and spacing are prospective bounded tuning choices around D010's `0.01` setting; they are not claimed CYP-specific optima.

The 1–3-step range is a prospective bounded test of adaptation depth. It does not imply that additional steps are expected to improve performance.

## D010 anchor reuse

The configuration:

- inner LR = `0.01`;
- inner steps = `1`;

is exactly the frozen D010 adaptation configuration.

Its existing frozen 150-cell D010 results are reused as the D011 anchor rather than retrained, provided implementation preparation confirms that the D011 candidate protocol is identical to D010 for this configuration with respect to data partitions, architecture, training procedure, adaptation procedure, checkpoint selection, scoring, and aggregation.

If a concrete protocol incompatibility is identified before execution, it must be documented and adjudicated before any anchor rerun. The anchor may not be silently rerun for symmetry.

Subject to that compatibility check:

- configurations compared = 12;
- newly trained configurations = 11;
- frozen cells per configuration = 150;
- new production cells = 1,650.

## Candidate protocol

For candidate `c=(\alpha,K)`, the same inner learning rate `\alpha` and number of adaptation steps `K` are used during both meta-training and evaluation-time adaptation.

During each meta-training task episode, exactly `K` sequential exact-ANIL inner steps are taken on the selected isoform's final output weight vector and bias only.

Differentiation is retained exactly through all `K` adaptation steps.

During evaluation, each isoform begins from a fresh unadapted selected checkpoint state and receives exactly `K` full-training-support adaptation steps at the same candidate-specific inner learning rate.

No adapted state carries between isoforms or validation checks.

All other D010 methodology remains frozen, including:

- four known CYP isoforms as tasks;
- complete Chemprop encoder and shared hidden layer;
- final-output-only inner adaptation;
- exact through-adaptation differentiation;
- 13 support / 3 query molecules per task episode;
- one episode per isoform per outer update;
- equal four-task outer weighting;
- dropout policy;
- Adam and NoamLR outer optimization;
- optimizer-update budget and validation schedule;
- frozen 150 development cells;
- training-only scalers;
- data firewall;
- macro ST-RAE checkpoint selection;
- early-stopping rule;
- T121 comparator.

No architecture change, first-order branch, additional baseline, endpoint veto, or secondary advancement criterion is introduced.

## Candidate scoring and selection

For every candidate `c`:

```latex
O_{150}(c)
=
\frac{1}{150}
\sum_{i=1}^{150} S_i(c),
```

where each `S_i(c)` is the retained macro ST-RAE from that cell's already-defined macro-selected checkpoint.

After all 12 declared configurations have complete eligible results, select the configuration with the strictly lowest O150.

If two or more configurations have exactly equal O150, break the tie deterministically by:

1. fewer inner adaptation steps;
2. then smaller inner learning rate.

No numerical tolerance is introduced for candidate ties.

Candidate evaluation order has no selection authority, and the study does not stop when a candidate first beats T121.

## Final comparison and advancement

The sole comparator remains frozen D007-T121:

```latex
O_{150}(\mathrm{T121}) = 0.701212576796.
```

After candidate selection, the selected D011 configuration advances if and only if:

```latex
O_{150}(\mathrm{selected}) < 0.701212576796.
```

An exact tie does not advance.

There is no:

- endpoint veto;
- minimum effect-size requirement;
- secondary comparator;
- post-result candidate refinement;
- first-order fallback;
- architecture rescue;
- extension of the declared LR or step grid.

## Study endpoint and stopping rule

D011 ends after the complete declared 12-configuration grid has been adjudicated under the frozen selection rule.

If no selected configuration beats T121, D011 closes negative and T121 remains preferred.

If the selected configuration beats T121, D011 also ends. No additional tuning around the winner is authorized by D011.

The search may not be expanded after observing results.

## Evidence and claim boundary

D011 reuses the frozen D007 150-cell development procedure.

The D010 `(0.01, 1)` anchor is already-observed development evidence.

The remaining 11 configurations will also be evaluated on the same reused development cells.

Consequently, the selected configuration's O150 is tuning-selected development performance.

A D011 win supports advancement of that tuned configuration for subsequent work. It does not constitute untouched confirmation or independent external evidence that the selected configuration is superior to T121.

New partitions of already-used molecules do not create independent confirmation.

Protected internal-test evidence and D008 evidence remain excluded from D011 tuning, selection, and advancement.

## Runtime qualification

Before any D011 production authorization, the changed multi-step exact-ANIL workload must receive a bounded complete-model real-graph runtime/memory benchmark on one NVIDIA L40S outside SLURM.

Benchmark the worst planned adaptation depth:

- `K = 3`.

The benchmark must execute the complete D010 molecular graph encoder, aggregation, meta-head, exact through-adaptation computation through all three inner steps, outer backward, optimizer, scheduler, and the corresponding three-step full-support evaluation adaptation/prediction path.

The D010 runtime benchmark may not be automatically inherited because changing `K` changes the exact differentiation and evaluation workload.

The benchmark must report:

- synchronized complete outer-update timing after warmup;
- timing stability;
- peak allocated and reserved GPU memory;
- three-step four-isoform validation adaptation/prediction cost;
- projected training and validation workload per cell;
- projected workload for 150 cells per newly trained configuration;
- projected total workload for exactly 1,650 new cells;
- measured versus excluded costs;
- proposed requested wall time per one-cell/one-L40S job.

The production wall-time request is set only after this benchmark.

## Production authority

D011 does not authorize implementation, candidate evaluation, training, or production submission merely by approving this scientific record.

The next authorized preparation step, after this record is frozen, is a connected implementation/qualification package that:

- parameterizes only inner LR and inner-step count;
- verifies exact differentiation through `K=1,2,3`;
- verifies matched candidate settings during meta-training and evaluation;
- proves D010 `(0.01,1)` protocol compatibility for anchor reuse;
- implements deterministic 12-candidate selection and tie-breaking;
- preserves all D010 firewall and artifact contracts;
- prepares the bounded `K=3` complete-model benchmark.

Production remains separately approval-gated after qualification and runtime projection.

## Governing principle

D011 is a bounded tuning study of the exact-ANIL adaptation operator, not a reopening of D010 or an unrestricted meta-learning search.

Only inner learning rate and inner-step count may vary. Results cannot authorize extension of the search space or modification of the frozen selection and advancement rules.

## Revisit when

Revisit D011 only if:

- a concrete protocol incompatibility prevents valid reuse of the frozen D010 `(0.01,1)` anchor;
- a demonstrated technical or integrity defect invalidates a required assumption;
- the `K=3` runtime qualification demonstrates an operational infeasibility requiring explicit human adjudication;
- or a separately approved future decision supersedes D011.

A disappointing tuning result is not grounds to extend the grid, add candidates, change architecture, introduce first-order ANIL, or otherwise modify D011 after results are observed.


# D012 — Assay-Resolved CYP Transfer Study

**Decision date:** 2026-11-10

**Status:** Complete / frozen

## Decision and scope

D012 replaces D011 as the CYP meta-learning development study. D011 remains superseded and incomplete; its artifacts are preserved and its partial scores do not inform D012.

D012 tests whether assay-episodic ANIL pretraining on routed, assay-resolved CYP IC50 measurements improves prediction of the four OpenADMET direct-inhibition pIC50 endpoints beyond conventional multitask transfer trained on the same auxiliary information. It is a whole-method comparison: it does not isolate feature reuse, make a few-shot claim, or establish why the D010/D011 formulation performed as it did.

The frozen final result is:

- Arm B O150: `0.7965659341568319`
- Arm C O150: `1.0292234351463552`
- D007 T121 O150: `0.7012125767956957`
- B − T121 mean over 150 paired cells: `+0.09535335736113623`
- C − B: `+0.23265750098952334`
- C − T121: `+0.3280108583506596`

Lower ST-RAE is better. T121 beat B, B beat C, and T121 beat C in 150/150 cells. Both transfer arms show negative transfer; Arm C substantially more.

No post-hoc tuning, rescue, resumption of the dropout diagnostic to produce a replacement O150, or follow-up meta-learning experiment is authorized. A follow-up requires its own literature-backed alternatives pass and preregistration.

## Arms

- **A — target-only control:** frozen T121, reused without retraining; `O150(T121) = 0.701212576796`.
- **B — conventional transfer:** assay-preserving auxiliary multitask Chemprop training, then full-network target fine-tuning with validation-driven early stopping and checkpoint selection under the T121 target schedule.
- **C — meta-learning:** exact through-adaptation ANIL on the scalar head (inner LR `0.01`, `K=1`), then one frozen-encoder, full-support, head-only adaptation step with no target fine-tuning or checkpoint selection.

The primary comparison is C versus B; B and C versus T121 are secondary. B and C use the same auxiliary information, the same frozen target-training observations and the same 50 auxiliary epochs with no auxiliary early stopping or selection. Both use Adam/NoamLR with the T121 LR anchors (initial `1.4283739994469765e-05`, maximum `0.0008245400010426866`, final `0.00020141638331344468`), warmup over the first 10 auxiliary epochs. Exposure is equalized in objective-bearing label exposure, not computation: each retained label contributes once per epoch to B's objective and once as a C query.

## Data and identity

Auxiliary labels are exact ChEMBL IC50 values converted to `pIC50 = -log10(IC50_M)`, represented per `(isoform, assay task, full Standard InChIKey)` by the median. Assay identity is retained. Identity is the full Standard InChIKey under Python 3.12.14, RDKit 2026.03.6 and InChI 1.07.3 with no added standardization. Identities matching OpenADMET validation, internal test or the original blinded challenge are protected and unavailable to auxiliary training; OpenADMET-training overlaps remain available but flagged. Public/unblinded challenge labels were not accessed.

The routed population has 176 candidate assay tasks. One pair, CYP3A4 / CHEMBL2448771 and CYP3A4 / CHEMBL3137501 (same `assay_src_id=14`, `assay_src_assay_id=1034082`), has duplicate authority and forms `D012_CONSOLIDATED_CYP3A4_CHEMBL2448771_CHEMBL3137501` (63 identities). The frozen population is 175 task units (CYP1A2 22, CYP2C9 33, CYP2D6 40, CYP3A4 80), 4,664 task-identity instances and 4,795 source observations, with task sizes of 15–160 identities and no minimum-size filter. Task units are not claimed to be independent. Artifacts: `qualification/cyp_external_task_qualification_20261109/d012_auxiliary_population/` (`SHA256SUMS.txt`).

## Development matrix and firewall

D012 uses the frozen D007 matrix: 50 split manifests (5 repetitions × 10 folds) × training seeds `20261101`, `20261102`, `20261103` = 150 cells. For each manifest, auxiliary instances whose full Standard InChIKey occurs among that manifest's target-validation identities are removed, with no access to validation potency labels; missing or ambiguous identity fails closed. The same mask applies to B, C and all three seed cells of the manifest. The mask removes 0–14 instances per manifest (mean 4.9), leaves all 175 tasks present, and has a minimum post-mask task size of 14.

## Evaluation

Report all 150 paired cell differences with mean, sample standard deviation, median, range and win count. C outperforms B only if `O150(C) < O150(B)`. No significance threshold and no favorable seed selection.

## Claim boundary

B and C receive different target-side optimization. D012 therefore does not claim matched target optimization, isolation of feature reuse or of the adaptation operator, or a few-shot result. Both use all target-training observations.

## Post-result addendum (2026-11-12)

The corrected matrix and its aggregation were complete before these findings and are not altered by them. Authoritative aggregation: `artifacts/d012_corrected_final_aggregation/` (`d012_final_aggregate_summary.json` SHA-256 `3f2479f47ac794f6c357335fbc3b497a537caec6988b2973fab9a7948db03175`; `d012_cell_level_joined_results.tsv` `1585acc9ac4202a192274c8418d200c000b188c6fe40215e4af162fe119fdcbb`; `SHA256SUMS.txt` `c136dbc03876359e54d81e23de176f7a55f287394cb40856a14149835a38ae57`).

- **Defect.** In corrected Arm C target transfer the new `D012ScalarHead` (`Dropout(0.4)`) was never set to `eval()`, so dropout stayed active during the K=1 adaptation and validation prediction. It affects only target transfer downstream of `arm_c_auxiliary_final.pt`, not the 50-epoch meta-training.
- **Deterministic K0/K1 diagnostic** (`rep_01_fold_01 / seed 20261102`, heads in eval mode): macro ST-RAE `11.888744` unadapted, `1.044312` after K=1 (production `1.060972`). The K=1 operator is effective but the result remained far worse than T121 and B.
- **Partial matrix diagnostic.** Stopped after 59 of 150 cells: 58/59 improved over production, generally modestly relative to the C-versus-B and C-versus-T121 deficits. It is descriptive only and implies no replacement O150. Location: `artifacts/d012_postresult_dropout_diagnostic/`.
- **Interpretation.** The dropout defect is real and directionally harmful but does not explain the Arm C deficit. The remaining evidence is consistent with poor transfer of the episodically trained representation, a hypothesis not isolated by this whole-method design. B also underperformed T121. No claim is made that meta-learning, ANIL or one-step adaptation fails in general.

Production artifacts, the preserved `arm_c_auxiliary_final.pt` checkpoints and the diagnostic artifacts are preserved. K, inner LR, architecture, episode construction, dropout and target fine-tuning are not tuned post hoc.

## Governing principle

D012 compares two methods for exploiting the same qualified auxiliary evidence under the frozen OpenADMET target and evaluation framework. Algorithmic computation may differ; information access, protected-data access and undeclared tuning opportunity may not. Post-result analysis may identify defects and constrain future hypotheses but may not turn the study into post-hoc optimization.

# D013 — ActFound-CYP Whole-Package Study on a Firewalled ChEMBL32 Foundation Corpus

**Decision date:** 2026-11-15

**Status:** Approved with Amendments 1–4. Execution and results: `notes/Tripwire_CYP_005.md`.

## Decision and scope

Approve a prospective ActFound-CYP whole-package study: ActFound architecture + firewalled ChEMBL32 corpus → frozen foundation checkpoint → native upstream target adaptation on each frozen D007 cell → identical D007 150-cell evaluation → frozen T121 comparator. Both architecture and pretraining corpus differ from T121, so any result is a whole-package result; no component is claimed to be the cause.

D013 does not by itself authorize production training or the 150-cell evaluation. D012 is background only. The architecture selection is not reopened.

## Scientific question and comparator

On the frozen D007 development matrix, does the ActFound-CYP package achieve lower held-out absolute-pIC50 validation macro ST-RAE than D007-T121? The comparator is the D009 single-model T121 development procedure, `O150(T121) = 0.701212576796`, untouched. A strictly lower O150 favors the package; there is no minimum effect size. This is a development-selection comparison, not unbiased validation.

## Foundation corpus and firewall

1. **Base corpus:** the authors' `chembl_processed_chembl32.csv` (SHA-256 `a5b562d4cd237f94f80b1d6a85031825bc1b0b1157e734f76bc3315f256c5e20`) with the pinned split `chembl_split.json` (`7f3cd598…`).
2. **Prohibited identities:** all 5,655 OpenADMET CYP structures (audit `c0881d8f…`): development 4,169, internal test 736, blinded challenge 750.
3. **Identity rule:** full Standard InChIKey under the frozen D012 identity environment. In addition, every molregno whose largest-fragment full Standard InChIKey equals a protected structure's is excluded, from train and validation alike (protective, not an identity claim). First-block matches are report-only. Exclusion list v2 is 517 molregnos.
4. **Removal:** matching rows are removed before training; assays left below 20 usable molecules are ineligible and logged.
5. **Route C:** the assay universe is the authors' file; input rows are the rebuilt pre-graph population (`43dfd672…`); excluded molecules are removed and the unchanged graph stage is rerun. A reproduction run without exclusion must PASS against the authors' file in the train and valid splits before the firewalled build may run.
6. **Acceptance:** recomputing identities on the built corpus must show no full-key or largest-fragment match in train or validation.
7. **Freeze:** the corpus is built once, hashed and logged with full attrition counts.

## Foundation training and freeze rule

Upstream ActFound at commit `c96f0559ea7a2504e797b9d65b9f1af1aa899ddd`, environment `actfound_c96f055`, config `actfound_chembl32_production_config_v1.json` (60 epochs, cosine schedule), no tuning, pinned split after attrition. The checkpoint is `model_best.pt` by upstream validation score on the firewalled `valid` split, fixed before any CYP data is touched, with no epoch reselection.

## Target adaptation and evaluation

For each of the 150 cells and four endpoints, the cell's training molecules are the complete support set and validation molecules are evaluation-only. Adaptation uses the native upstream pathway (not actfound_transfer, KNN-MAML fusion or full fine-tuning). Absolute pIC50 predictions are scored by the unchanged frozen ST-RAE scorer. The protected internal test, blinded challenge and D008 enter no procedure.

## Job 3066823

Job 3066823 was trained without a firewall and contained 203 development, 44 internal-test and 7 blinded molecules. It is not usable as the study checkpoint; its artifacts are preserved.

## Not authorized

- the stock ActFound checkpoint or job 3066823's checkpoint for the comparison;
- hyperparameter, architecture or adaptation-path changes;
- any published-fidelity pass/fail gate;
- post-result tuning, reselection or rescue;
- BindingDB or other ChEMBL releases.

## Governing principle

One firewalled corpus, one frozen checkpoint chosen by a pre-stated rule, then a single prospective 150-cell comparison against untouched T121, with whole-package claims only.

## Amendments

**Amendment 1 (2026-11-15) — Route C and conservative exclusion.** Upstream graph eligibility depends on pre-graph assay size, which the authors' post-graph file does not retain, so the graph step cannot be rerun on it after removal; and ActFound featurizes whole SMILES without salt stripping, so salt forms of protected structures pass a full-key firewall. Adds items 3 (largest-fragment exclusion), 5 (route C, reproduction gate) and 6 (acceptance) above.

**Amendment 2 (2026-11-15) — Reproduction-gate scope.** The first reproduction run (job 3073155) differed only in `record_id_unused` (provenance column upstream does not consume), `standard_value` text precision and `graph_pair_count` (metadata reaching no training path; 69 assays, attributed by elimination to a different RDKit build). The gate compares all training-defining fields exactly, declares `record_id_unused` and `graph_pair_count` non-comparable but reported, and still fails if any retained molecule set or `count_scratch` differs. The corpus is the output of the pinned route-C pipeline, not byte-identical to the authors' file.

**Amendment 3 (2026-11-15) — `standard_value` tolerance.** Job 3075157 failed on 4 rows straddling a 15-significant-figure rounding boundary (maximum relative difference 4.35e-15). `standard_value` is now compared with relative tolerance 1e-14 (unparseable values compared as text), replacing Amendment 2's 15-significant-figure rule; the manifest reports the largest difference and the count agreeing only under the tolerance.

**Amendment 4 (2026-11-16) — Open items settled.** Authorizes no run.

1. **Seeds.** The 150-cell design is kept. Adaptation consumes no seed and predictions were bit-identical across seeds in all three qualification cells, so O150 is computed from 200 unique cell-endpoint adaptations (50 partitions × 4 endpoints), each recorded as a replicate in its three seed slots. This is an execution shortcut, not a claim of 150 independent adaptations.
2. **Label scale.** pIC50 with no conversion; the learned quantity is a label difference, so the offset to the pretraining scale cancels (measured 1.19e-5 to 1.34e-5 against a 1e-3 threshold).
3. **Support size.** Complete support, no cap or subsampling (965–1,815 molecules per cell).
4. **Thin target adapter.** Two stages, frozen settings in a hashed config, upstream adaptation path unchanged, per the approved brief. Implementation is not authorized by this amendment.
5. **Separate processes.** `references/cyp_upstream/custom_scoring_functions.py` (`c0ee287c…`) requires Python ≥ 3.10 and cannot be imported in the pinned environment (Python 3.9.18). Adaptation runs in the pinned environment and writes a hash-pinned predictions artifact; the unchanged scorer runs in a Python ≥ 3.10 environment.
6. **Comparator.** `O150(T121) = 0.701212576796` and its citation `cyp/artifacts/cyp_007/finalist_completion_v1/C0_COMPARISON.json` (`48bd619e…`) stand. That file is not in this checkout; `artifacts/d009_closure_workspace/p1_d009_o150_result_20261108.json` (SHA-256 `b277f4ccd9138b688ff20bfaf2378ebfcb66bc118ab5943df48027168adc0e2b`) records the same value and is corroborating only. The cited artifact must be located or accounted for before the comparison is final.

# D014 — PXR Primary Internal Evaluation Holdout: Bemis-Murcko Scaffold Holdout

**Decision date:** 2026-11-15

**Status:** Approved with Amendments 1–4. Holdout frozen as `pxr/artifacts/pxr001_split/pxr001_split_assignments.csv`.

## Decision and scope

The primary internal PXR evaluation holdout is a Bemis-Murcko scaffold holdout (standard scaffolds, chirality excluded): whole scaffold groups are assigned to exactly one partition. Rejected alternatives: Butina analog-cluster, generic-framework and SIMPD-style difficulty-matched holdouts. Butina clustering is near-degenerate on this data (4,103 clusters from 4,139 molecules at Tanimoto ≥ 0.7).

Binding constraints:

1. Whole scaffold groups never cross a partition boundary.
2. The four InChIKey connectivity-block near-duplicate groups found in the PXR-001 audit stay intact (required by Rev 3 line 109).
3. Group assignment is stratified on group-median pEC50.
4. A single fixed seed, with the assignment frozen as a CSV artifact carrying its own SHA-256, keyed on PXR's `Molecule Name` (OADMET ids), not CYP's `Molecule_Name` (OCNT ids).

Partitions are train / validation / holdout at 70 / 15 / 15 with seed `20261115`. The primary metric is MAE of predicted pEC50 on the holdout, with Spearman correlation for ranking quality (Rev 3 line 117). Model selection uses validation only; the holdout is not an iterative tuning target.

Any internal holdout here is a conservative, pessimistic proxy for the official test set: 85% of 4,139 training molecules are in singleton scaffolds, and the 513 blinded test molecules sit closer to train (median nearest-neighbour Tanimoto 0.523) than train molecules do to each other (0.391).

D014 does not authorize PXR model training, tuning or evaluation.

## Amendments

**Amendment 1 (2026-11-15) — Reconciliation with Project Proposal Rev 3** (`Tripwire_Project_Proposal_Rev3.md`, September 30, 2026; not a repository artifact). Rev 3 fixes the split type, the near-duplicate check, the three-way structure and the metrics but no algorithm or proportions; option A is its operational instantiation. Scaffold-only grouping is adequate because no meaningful analog-series structure exists to group by, and the near-duplicate check discharges the "series" obligation.

**Amendment 2 (2026-11-15) — Constraints 1, 3 and 4 bind.** Constraint 4 binds the requirement of a fixed seed and hashed artifact, not its value.

**Amendment 3 (2026-11-15) — Proportions and seed.** 70/15/15 with seed `20261115` (the project's date-shaped seed convention). 80/10/10 was not chosen because validation becomes too thin for model selection. The confirmation named the proportions only, so the seed value rests on acceptance of the proposal as put and is amended if a different seed is intended.

**Amendment 4 (2026-11-15) — Ringless molecules.** RDKit returns an empty scaffold string for ringless molecules, which grouped all 30 together and placed them all in validation. Each ringless molecule now forms its own group, subject to the connectivity-block merge, and the split is regenerated on the same seed. The first artifact (train 2,897 / validation 621 / holdout 621) is superseded.

## Frozen artifact

| Item | Value |
|---|---|
| Split assignment | `pxr/artifacts/pxr001_split/pxr001_split_assignments.csv`, SHA-256 `c6028f1b7216ab2ea4bab96616fc02b95ce011be20b1b96f807d1e7d582ece46` |
| Generator and tests | `pxr/scripts/pxr001_split.py`; `pxr/tests/test_pxr001_split.py` (19 passed) |
| Provenance and hashes | `pxr/artifacts/pxr001_split/PROVENANCE.txt`, `SHA256SUMS` |
| Input | `pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TRAIN.csv`, SHA-256 `fdc2252bb5763ab5742e78cb1ba692bebe131a972cf83aa1bd45e43d8c5bc223` |

Realized partitions (4,139 molecules, 3,699 groups): train 2,897 (69.99%), validation 621 (15.00%), holdout 621 (15.00%). Independent recomputation from the raw CSV found no scaffold, connectivity block or group spanning partitions, the four near-duplicate blocks all in train, no shared names with TEST_BLINDED, and byte-identical regeneration. Committed locally as `fabec38`.

# D015 — Updated T121 and ActFound Comparison Plan

**Decision date:** 2026-11-17

**Status:** Approved as a plan. **This record authorizes no run.**

## Decision and scope

1. **Comparison.** Compare frozen T121 against updated T121 and ActFound, preserving full O150, protected identities and the existing scoring and comparator-provenance checks, including non-final status if unresolved.
2. **ActFound foundation.** A fresh, seeded foundation initialization with the corrected inner-loop learning-rate penalty, then selected foundation → screening → pIC50 adaptation. No historical penalty-omitting checkpoint and no epoch-49 search.
3. **ActFound screening.** 80 epochs on the existing schedule, eight fixed validation episodes, checkpoint at minimum native query WMSE, no full-screen refit.
4. **T121 screening.** 50 epochs, warmup 10; approved validation, selection and transfer rules preserved.
5. **Weighting.** The approved uncertainty and harmonic pair weighting is preserved from qualified code and session evidence, not recreated from defaults.
6. **Execution.** No training, model runs or SLURM submissions are authorized. Runtime benchmarking is waived for this comparison only, not correctness checks.

D013 and Amendments 1–4 remain in force. The epoch-51 checkpoint (SHA-256 `4db29a04f69ecc1ef6ec2f058aa0335e132394a2a0bbe36c14bd27d54a49de2b`) and job 3076848 are preserved. Whether item 2 supersedes D013's foundation-training and checkpoint-freeze terms is not decided.

## Not authorized

- any training, model run, GPU job or SLURM submission;
- calling the comparison final while the comparator-provenance requirement (D013 Amendment 4 item 6) is unresolved.

## Amendments

**Amendment 1 (2026-11-17) — Item 2 and D013 artifacts.** Item 2's fresh, corrected-penalty ActFound foundation initialization is permitted for this comparison and writes new, separate artifacts. The D013 epoch-51 checkpoint (SHA-256 `4db29a04f69ecc1ef6ec2f058aa0335e132394a2a0bbe36c14bd27d54a49de2b`), job 3076848 and the D013 results remain frozen and unmodified; nothing historical is modified or replaced. This settles the question left open in the final paragraph of Decision and scope, to that extent. It authorizes no training, model run, GPU job or SLURM submission.

# D016 — Evaluation-Phase Adaptation Weighting: Screening Validation Only

**Decision date:** 2026-11-17

**Status:** Approved. **This record authorizes no run.**

## Decision and scope

Evaluation adaptation is weighted for screening validation only. The pIC50 evaluator stays unweighted, with no uncertainty input. D016 fixes the weights' scope and no formula; D015 item 5 governs which weighting applies.

D013 and Amendments 1–4 are unchanged; D013's unweighted pIC50 evaluation is consistent with this decision.

## Basis

`run_task` in `cyp/scripts/actfound_production_train_v2.py` built observation weights only when `is_training_phase=True`, so screening-validation adaptation ran unweighted (`notes/Tripwire_CYP_006.md` §2). A `use_observation_weights` keyword now exists and the screening-validation call passes `True` (§3); it has had no GPU check.

## Not authorized

- any training, model run, GPU job or SLURM submission;
- weighting the pIC50 evaluator or introducing a weight source for it;
- recreating weighting formulas from defaults.

# D017 — PXR Modeling Direction: Multitask Chemprop with Auxiliary log2FC Heads

**Decision date:** 2026-11-17

**Status:** Approved as a modeling direction only. **This record authorizes no run, code or configuration edit, package installation or training.**

## Decision and scope

The PXR modeling direction is a multitask Chemprop model with one primary pEC50 head and auxiliary heads for the four single-concentration log2FC readouts, informed by component 1 of the winning matcha-croissant entry in the openadmet_pxr_model_report (a sign-in-gated Google Doc, not a repository artifact). It is not a reproduction of that entry's full ensemble.

The ECFP4 gradient-boosting/random-forest tree-baseline ladder and a stock-Chemprop-first run are skipped. This supersedes the mandatory ECFP4 + gradient-boosting-first baseline sequence of Rev 3 line 90 as carried in `notes/Tripwire_PXR_001.md` ("Next step"). `Tripwire_Project_Proposal_Rev3.md` is not a repository artifact and is not amended by this record.

The D014 holdout (`pxr/artifacts/pxr001_split/pxr001_split_assignments.csv`, SHA-256 `c6028f1b7216ab2ea4bab96616fc02b95ce011be20b1b96f807d1e7d582ece46`), the metrics (MAE of predicted pEC50 primary, Spearman correlation) and the evaluation discipline are preserved. CYP's staged-training and uncertainty-weighting recipe is not transferred automatically.

## Pending, not decided

- auxiliary-data eligibility and leakage rules;
- inputs and descriptors;
- loss and task weighting;
- tuning plan and budget;
- standardization;
- the numerical improvement bar (Rev 3 line 129).

## Not authorized

- any training, tuning, evaluation, model run, GPU job or SLURM submission;
- any code or configuration edit or package installation;
- reproducing the full matcha-croissant ensemble;
- treating any item under "Pending, not decided" as approved.

## Amendments

**Amendment 1 (2026-11-17) — Head count.** The reference to four single-concentration log2FC auxiliary heads is an error carried from the handoff. The data contain three library concentrations (8.25, 33 and 99 µM). The model has one primary pEC50 head and three auxiliary log2FC heads, four outputs in total. Positive-control rows (27 rows at 0.98 µM, compound_class Positive Control) are excluded. The 99 µM readout occurs only in experiment OPA_PXR-030, so concentration and experiment effects cannot be disentangled for that head. Items listed as pending above are resolved or left pending as set out in D018.

# D018 — PXR Multitask Chemprop Design: Eligibility, Weighting, Inputs and Tuning

**Decision date:** 2026-11-17

**Status:** Approved as a design only. **This record authorizes no run, code or configuration edit, package installation, training or job submission.**

## Decision and scope

This record resolves the auxiliary-data eligibility and leakage rules, inputs, loss and task weighting, and tuning plan left pending in D017, under D017 Amendment 1 (one primary pEC50 head, three auxiliary log2FC heads at 8.25, 33 and 99 µM; positive-control rows excluded).

1. **Eligibility and evaluation.** Auxiliary labels are the released library-compound single-concentration measurements (`single_concentration_TRAIN.csv`, `log2_fc_estimate`, keyed on OCNT_ID). Counter-assay, crude HT-chem and semi-pure data are left out of this recipe. Auxiliary labels on primary validation and holdout molecules are kept out of training. Auxiliary-only molecules are included only if they pass the existing D014 scaffold and connectivity-group exclusions against validation, holdout and official-test structures. The frozen D014 split and grouping are preserved and no new similarity cutoff is introduced. Checkpoints are selected on primary-head validation MAE, not pooled multitask loss. The holdout is untouched until final evaluation, and official-test labels are not used for selection.
2. **Weighting.** The nominal primary : combined-auxiliary allocation is fixed at 65:35 and is not tuned. The three auxiliary heads carry equal coefficients, giving count-proportional nominal allocation among them. The auxiliary coefficient is calibrated relative to the primary from verified eligible label counts and the actual loss reduction of Chemprop 2.3.1 (sum(L × task_weight × mask) / sum(mask), with task weights scaling only the numerator); raw weights 0.65 and 0.35 are not entered directly. These are nominal coefficient allocations, not guaranteed shares of loss values or gradients. Train-only target scaling is preserved.
3. **Inputs.** Molecular graph plus `v1_rdkit_2d_normalized` descriptors. This is the descriptor-set choice for this model and is not a claim that it matches the descriptor set of the winning entry, which is undocumented.
4. **Tuning.** Full grid of hidden size {300, 600} × message-passing depth {3, 4, 5} × FFN layers {1, 2} × dropout {0, 0.1, 0.2}, 36 configurations, with one common seed. The top three configurations are compared across three seeds and selected by mean primary-head validation MAE. Maximum 100 epochs; early stopping with patience 20 on primary-head validation MAE.

## Pending, not decided

- the auxiliary-off ablation and its interpretation rule;
- final ensemble size (an earlier suggested five-seed ensemble is not adopted);
- any statistical improvement threshold;
- the numerical improvement bar (Rev 3 line 129);
- standardization, which remains unchanged (released SMILES).

## Not authorized

- any training, tuning, evaluation, model run, GPU job or SLURM submission;
- any code or configuration edit or package installation;
- reproducing the full matcha-croissant ensemble;
- changing the D014 split, grouping or similarity rules;
- treating any item under "Pending, not decided" as approved.

## Amendments

**Amendment 1 (2026-11-18) — One-molecule descriptor-eligibility exclusion.** Approved as design and preparation only; authorizes no training, tuning, GPU job or SLURM submission.

Molecule OADMET-0003727 (primary_train; SMILES containing Au, P and S) has non-finite values in four RDKit descriptors (MaxAbsPartialCharge, MaxPartialCharge, MinAbsPartialCharge, MinPartialCharge; positions 39, 41, 43, 45 of `v1_rdkit_2d_normalized`). The raw `v1_rdkit_2d` values are already non-finite, so the failure originates in the raw descriptor and not in the normalization transform. No other training or validation molecule has a non-finite descriptor. The `v1_rdkit_2d_normalized` input of item 3 cannot be computed for this molecule, and imputation is not adopted.

1. OADMET-0003727 is excluded from the descriptor-based training cohort. A versioned one-row eligibility amendment records the exclusion; no other molecule is moved.
2. The frozen artifact `pxr/artifacts/pxr002_aux` and the D014 split are unchanged.
3. The same eligible cohort is used in any comparison intended to isolate auxiliary-data effects. Any future auxiliary-off ablation, which remains pending and unapproved, uses this cohort.
4. The auxiliary coefficient of item 2 is recalculated from the amended eligible label counts, preserving the nominal 65:35 allocation. The previously computed value (0.0826099) is superseded by the recalculation.
5. Fixed descriptors are computed and cached once, before learned scaling. Learned preprocessing (target scaling and descriptor scaling) remains training-only.
6. The runtime pilot is rerun before any production training.

Not authorized by this amendment: any training, tuning or evaluation; imputation of descriptor values; any change to the D014 split or grouping; any other cohort change; treating any item under "Pending, not decided" as approved.

**Amendment 2 (2026-11-18) — Stage A launch.** The "Not authorized" bar on training, GPU jobs and SLURM submission is lifted for stage A only.

Stage A is a single serial job running all 36 configurations of the item 4 grid on the amended cohort (Amendment 1), with one common seed, selection on primary-head validation MAE, a maximum of 100 epochs, early stopping with patience 20 on primary-head validation MAE, and an 8 h wall-time request, through the L40S wrapper `pxr/scripts/pxr002_stage_a.slurm`. Execution record: `notes/Tripwire_PXR_002.md`, section 5c.

Not authorized by this amendment: stage B (comparison of the top three configurations across three seeds); the auxiliary-off ablation and its interpretation rule; final ensemble size; any holdout or official-test evaluation; any statistical improvement threshold or the Rev 3 line 129 bar; any other training or job; treating any item under "Pending, not decided" as approved. The remaining "Not authorized" items of this record stay in force.

**Amendment 3 (2026-11-18) — Stage B launch.** The "Not authorized" bar on training, GPU jobs and SLURM submission is lifted for stage B only.

Stage B compares the three best stage A configurations, ranked by primary-head validation MAE, across three seeds each: the stage A common seed 20261117, 20261118 and 20261119, giving six new runs (the two new seed values are fixed by this approval). The three configurations are selected by `pxr/scripts/pxr002_stage_b_runner.py` from the stage A `metrics.json` files. Configurations are ranked by mean primary-head validation MAE across the three seeds (item 4). The artifact, features, loss weights, 100-epoch maximum and patience 20 are those of stage A. The wall-time request is 1 h, through `pxr/scripts/pxr002_stage_b.slurm`, which requires `AUTHORIZE_STAGE_B=yes`. Execution record: `notes/Tripwire_PXR_002.md`, section 5e.

Not authorized by this amendment: the auxiliary-off ablation and its interpretation rule; final ensemble size; any holdout or official-test evaluation; retraining on train plus validation; any statistical improvement threshold or the Rev 3 line 129 bar; any other training or job; treating any item under "Pending, not decided" as approved. The remaining "Not authorized" items of this record stay in force.

**Amendment 4 (2026-11-18) — Auxiliary-off ablation.** Resolves the "Pending, not decided" item on the auxiliary-off ablation and its interpretation rule. The "Not authorized" bar on training, GPU jobs and SLURM submission is lifted for this ablation only.

1. **Runs.** The configuration ranked first in the stage B ranking (`stage_b_ranking.json`) is trained at seeds 20261117, 20261118 and 20261119 with the three auxiliary loss coefficients set to 0 and the primary coefficient set to 1. The v2 cohort, artifact, descriptors, batches, optimizer and stopping rule are those of stage A; the cohort is kept identical so that only the loss changes.
2. **Caveat.** Chemprop divides the loss by all observed labels, so with auxiliary coefficients at 0 the primary loss is scaled by n_primary / n_observed.
3. **Interpretation rule (descriptive; no statistical threshold).** The three-seed mean and range of primary-head validation MAE are compared for the multitask and auxiliary-off variants. The multitask design is supported only if its mean is lower and the two ranges do not overlap; otherwise the variants are reported as not distinguishable. The runner also reports a mirrored label when the auxiliary-off mean is lower and the ranges are disjoint, and reports fresh-seed-only means (seeds 20261118 and 20261119) for both variants because the stage A seed was the best of 36 candidates.
4. **Execution.** Wall-time request 1 h, through `pxr/scripts/pxr002_ablation.slurm`, which requires `AUTHORIZE_ABLATION=yes`. Preparation record: `notes/Tripwire_PXR_002.md`, section 5g.

Not authorized by this amendment: final ensemble size and protocol; any holdout or official-test evaluation; retraining on train plus validation; any statistical improvement threshold or the Rev 3 line 129 bar and its comparator; any other training or job; treating any other item under "Pending, not decided" as approved. The remaining "Not authorized" items of this record stay in force.

**Amendment 5 (2026-11-18) — Improvement criterion.** Resolves the "Pending, not decided" item on the numerical improvement bar (Rev 3 line 129) for the PXR multitask path.

The criterion is satisfied by reporting the final holdout MAE against the constant training-mean predictor as a floor, as a descriptive comparison. No numeric threshold and no statistical test is set; the "any statistical improvement threshold" item remains unset.

Clarifications: the constant predictor is the mean primary-train pEC50 of the v2 training cohort (2,896 labels); it is a floor and not a comparator method; it has no defined Spearman, so only MAE is compared. Rev 3 is not a repository file and is not amended by this record.

Not authorized by this amendment: the final ensemble size, the choice of variants evaluated on the holdout and the final-evaluation protocol (all remain pending); any holdout or official-test evaluation; final training; retraining on train plus validation; any numeric improvement threshold or statistical test.

**Amendment 6 (2026-11-18) — Final ensemble and holdout evaluation protocol.** Resolves the "Pending, not decided" items on final ensemble size and the final-evaluation protocol. Approved as a protocol; this amendment does not by itself authorize any run.

1. **Primary model.** The configuration ranked first in the stage B ranking (`stage_b_ranking.json`; by the recorded stage B results, multitask h600_d4_f2_p0.2), trained on the train split only (v2 cohort), with no refit on train plus validation. The ensemble is five fresh seeds, 20261120, 20261121, 20261122, 20261123 and 20261124, with predictions averaged.
2. **Secondary variant.** The auxiliary-off variant (auxiliary coefficients 0), same five seeds, is reported alongside the primary model.
3. **Selection.** No selection between variants or configurations on holdout numbers.
4. **Evaluation.** One holdout evaluation of the 621 D014 holdout molecules, reporting MAE and Spearman. The evidence class is internal-retrospective (Rev 3 line 53). The official test and its firewalled labels are not used.
5. **Improvement criterion.** As in Amendment 5: a descriptive comparison of the holdout MAE with the constant mean-pEC50 predictor.

Not authorized by this amendment: any final training, prediction or holdout evaluation run; reading any holdout label before the final evaluation step; retraining on train plus validation; any official-test evaluation; any numeric improvement threshold or statistical test; any change to the D014 split or grouping.

# D019 — PXR Classical Baselines: ECFP4 + LightGBM and ECFP4 + Random Forest

**Decision date:** 2026-11-18

**Status:** Approved as a design. Authorizes creation of the code and configuration files stated here and local execution. The baselines run in a new dedicated local conda environment `tripwire_pxr003` (Python 3.12, RDKit 2026.03.6 to match the PXR-001/PXR-002 featurization, numpy, pandas, scipy, scikit-learn, LightGBM, pytest, from conda-forge); no package is installed into `tripwire_cyp002` or `oadmet_cyp_tutorial`, because each environment serves one purpose and the existing environments are shared with Chemprop/CYP work (`tripwire_cyp002` lacks LightGBM; `oadmet_cyp_tutorial` lacks pytest). Authorizes no cluster submission without a recorded benchmark and wall-time check.

## Decision and scope

Two classical baselines are built for PXR pEC50: ECFP4 + LightGBM and ECFP4 + random forest, as required by the proposal (Rev 3 line 90). This supersedes the D017 skip of the ECFP4 gradient-boosting/random-forest tree-baseline ladder for these two baselines only. The stock-Chemprop-first run stays skipped and the D017 multitask direction is unchanged. The baselines are comparators to the completed neural work (D018 Amendments 1-6), not a restored baseline-first ordering. Rev 3 is not amended. Auxiliary-task improvement is a separate follow-up.

## Design

- **Features.** The existing ECFP4 helper (radius 2, 2048 bits, binary) on released SMILES; no standardization.
- **Data.** Training on all 2,897 primary-train molecules; model selection on the 621 validation molecules by validation MAE. Train, validation and holdout identities are distinct (three-way disjointness asserted).
- **Metrics.** MAE, Spearman and RMSE. The training-mean predictor is termed the constant baseline.
- **Selection.** Two stages as in D018: a seeded random search, then the top 3 configurations at 3 seeds each; the best mean validation MAE is selected, with ties resolved to the lowest trial number. Seeds: search 20261201; confirmation 20261211-20261213; final 20261220-20261224.
- **Final ensemble.** Five models per method, trained on the train split only (no retraining on train plus validation), predictions averaged, per-model results reported. CPU only.
- **LightGBM.** L2 objective; 60 trials. learning_rate log-uniform 0.01-0.1; num_leaves integer 7-63; min_child_samples integer 5-50; feature_fraction uniform 0.05-0.5; bagging_fraction uniform 0.5-1.0 with bagging_freq=1; lambda_l2 log-uniform 1e-3-10. n_estimators cap 3000; max_depth unlimited; early stopping patience 100 on validation MAE (l1); each final model uses its own validation early stopping; deterministic=True, force_row_wise=True; thread count recorded; trials reaching the cap are flagged.
- **Random forest.** Squared-error criterion with bootstrap; 40 trials. max_features fraction log-uniform 0.02-0.5; min_samples_leaf integer 1-8; max_samples uniform 0.5-1.0. 500 trees fixed (not tuned); max_depth None; no early stopping. Final: 5 forests of 500 trees.
- **Sizing.** The trial budgets, patience and seed counts are sizing choices, not Rev 3 requirements.

## Cohort reconciliation

D018 Amendment 1 item 3 requires the same eligible cohort only for comparisons that isolate auxiliary-data effects. This comparison does not, so OADMET-0003727 (auranofin, pEC50 2.54, train split) is included. The neural cohort has 2,896 primary-train labels and the baselines 2,897; the training-mean pEC50 is 4.32822 (neural) against 4.32761 (baselines), computed from the release table and the split file. Validation and holdout sets are identical to the neural runs (621 each). The constant baseline for the new models uses the 2,897-molecule mean; the neural constant baseline (0.92372) is unchanged. The comparison is not strictly identical-training-set; this is disclosed and no sensitivity re-run is made.

## Freeze and holdout

- Tuning uses train and validation only.
- A frozen configuration (selected configurations, validation scores, seeds, input and configuration hashes) is written and its SHA-256 recorded before any holdout scoring. Final models read no holdout labels.
- Both frozen ensembles are scored on the holdout once, for reporting only, in one script that also computes the neural holdout RMSE from the existing `holdout_predictions.csv` (SHA-256 `45c84c925b9dfc1c5c959e3a95c6b01961667dd19e2338470e8ae26655aa07aa`) and matched labels, locally. Neural validation predictions are not regenerated.
- Evidence class: internal-retrospective; the official test is not used. Neural holdout results were known before the baselines were configured. Holdout scores must not change any configuration or choose between random forest and LightGBM.
- No numeric threshold and no statistical test is set.

## Not authorized

- holdout-based tuning or selection;
- retraining on train plus validation;
- any official-test use;
- standardization;
- installation of any package into `tripwire_cyp002` or `oadmet_cyp_tutorial`;
- any SLURM submission without a recorded benchmark and wall-time check.

# D020 — PXR Sequential Auxiliary Pretraining: Two-Arm Scope (Tripwire-PXR-004)

**Decision date:** 2026-11-19

**Status:** Scope direction, amended in place on 2026-11-19 to record the approved pilot design, timing route, and production packaging and seeds. The pilot (three paired seeds, 20261125-20261127) has been run; results are descriptive only, with no threshold or test. No holdout or official-test use, and no further run is authorized.

## Decision and scope

Tripwire-PXR-004 studies sequential auxiliary pretraining with two arms. Both arms start from the same released CheMeleon encoder. Arm 1 fine-tunes directly on pEC50. Arm 2 first trains on the eligible single-concentration PXR responses and then fine-tunes on pEC50. The downstream setup is matched across the two arms so that the comparison isolates the value of the auxiliary-training step. This is the auxiliary-learning follow-up set aside as separate in D019. No earlier decision records the adoption of CheMeleon; this entry is the scope record for its use in PXR-004 and records no more than the scope above.

## Descriptor-free inputs

Both arms use descriptor-free inputs for the pilot: no atom, bond or molecule-level descriptors are supplied in either arm. This is a design choice and not a CheMeleon requirement. The Chemprop 2.3.1 foundation-model CLI (`chemprop/cli/train.py`) rejects atom-features, atom-descriptors and bond-features paths with CheMeleon and requires the V2 multi-hot atom featurizer; it does not reject molecule-level descriptors applied downstream of the encoder. Added molecule-level descriptors may be tested separately afterward; that test is not decided and not scheduled.

## Cohort condition

The cohort for both arms is the full 2,897 primary-train molecules. OADMET-0003727 (auranofin) is restored. The v1 frame (`pxr/artifacts/pxr002_aux/`: 2,897 primary-train plus 7,922 auxiliary-only molecules, 10,819 training molecules, and 621 validation molecules) is used with descriptor-free inputs. The 2,896 versus 2,897 question is closed. The consumed holdout was not used to make this choice.

Basis (read-only inspection, 2026-11-19, Chemprop 2.3.1, RDKit 2026.03.6, environment `tripwire_cyp002`): the SMILES parses as one fragment with 32 atoms and 32 bonds, retains its stereocentres and reproduces the input as canonical SMILES. The molecule is `primary_train`, eligible, D014 group 1620 (scaffold `C1CCOCC1`), train split, pEC50 2.54, with no auxiliary labels. Its only prior exclusion was the descriptor-based amendment (D018 record), which does not apply to descriptor-free inputs; no other eligibility rule excludes it. The V2 graph is finite (node features 32x72, edge features 64x14).

Disclosed caveat (not an exclusion): this molecule carries one atom outside the V2 explicit element list and a formal metal bond. The metal centre is encoded P(triethyl)=Au-S-(acetylated thioglucose). Au (Z=79) maps to the generic unknown-element bin (index 37; hybridization SP3D2), and RDKit treats P=Au as a double bond (Au valence 3, P valence 5), which is a formal-bond depiction and not a physically accurate bond order. Au is the only element outside the V2 list across the 10,819-molecule v1 training frame, so this molecule is the only one affected. CheMeleon pretraining coverage of the unknown-element bin was not checked.

Cohort history: neural PXR-002 used 2,896 primary-train molecules; the PXR-003 baselines used 2,897; PXR-004 uses 2,897 in both arms.

## Carried-forward boundaries

- The D014 split is unchanged.
- The D017 Amendment 1 and D018 item 1 eligibility and exclusion rules for single-concentration auxiliary data carry forward without modification; the stage-1 monitor below is an additional internal rule and does not change D018 item 1 eligibility.
- The 621-compound holdout is consumed and remains closed; it is not used for tuning or selection.
- The official test (513 blinded molecules) and its firewalled labels remain unused.
- Model selection remains on the 621-compound validation set.

## Pilot design (approved 2026-11-19)

Each setting is labelled by basis: executed project precedent, external source, or pilot convention (a disclosed choice of this pilot, not a literature-established optimum).

**Preserved.** Descriptor-free two-arm design, three paired seeds, and the evaluation firewall (621 holdout consumed and closed, official test unused, no train+validation retraining).

**1. Arms and data.**
- Arm 1: CheMeleon encoder plus a fresh FFN head, fine-tuned on pEC50. Arm 2: the same encoder, stage 1 on auxiliary log2FC labels (three heads: 8.25, 33 and 99 uM), then stage 2 identical to arm 1.
- The encoder is fully fine-tuned in both stages (external source: CheMeleon paper main text, section 3.1, end-to-end fine-tuning with a fresh task head).
- Three paired seeds. Frame: v1, `pxr/artifacts/pxr002_aux/` (2,897 primary-train plus 7,922 auxiliary-only; 10,819 training molecules; 621 validation). 9,847 of 10,819 training molecules carry at least one auxiliary label; per-head label counts 9,737 / 8,540 / 606; one value per molecule per concentration.

**2. Stage-1 monitor (pilot convention; internal rule serving this decision).**
- A fixed D014-group-held-out monitor is drawn from the training pool: whole D014 groups, seed 20261119, approximately 10% of auxiliary-labelled molecules. One draw is shared across all three training seeds and is saved as a hashed artifact.
- Trial draw during review (not an artifact): 951 groups, 997 molecules, 985 labelled; monitor labels 968 / 837 / 61 for the three heads; 179 monitor molecules are primary-train.
- Group 417 (278 molecules, 148 primary-train in the training pool) stays in training and is not eligible for the monitor, so that single series does not occupy roughly a quarter of the monitor. Tradeoff: the monitor does not assess that series.
- No search across draws for favourable results.
- Monitor molecules' auxiliary labels are excluded from stage-1 training; their available pEC50 labels remain in stage-2 training in both arms.
- Validation-molecule auxiliary labels are not used for the monitor (D018 item 1 keeps them out; using them would also couple stage 1 to the stage-2 selection set). The monitor does not touch validation labels or molecules beyond what the existing protocol allows, the holdout, or the official test.

**3. Stage-1 checkpoint selection.**
- Signal: pooled masked MSE in standardized units. Each head's scaler is fit on the post-split stage-1 training labels only (monitor labels excluded) and then frozen for the monitor. Per-head MAE and Spearman are reported but do not select.
- Limitations: the two larger heads (8.25 and 33 uM) dominate selection; the sparse 99 uM head (606 training labels, 61 monitor labels) remains experiment-confounded (single experiment OPA_PXR-030); auxiliary generalization does not guarantee downstream pEC50 transfer; 9,712 of 10,000 training-pool groups are singletons, so group-aware separation is close to molecule-level (scaffold-level at best); the monitor shares plates and experiments with training; one fixed draw, selection noise not quantified; about 10% of auxiliary labels are lost to stage 1; measurement stderr is not used.

**4. Epochs and stopping.**
- Maximum 100 epochs, patience 20, min_delta 0, for both stages.
- Stage 2 (executed project precedent): follows the verified PXR-002 protocol (D018 item 4 and Amendments 2-3; constants MAX_EPOCHS=100, PATIENCE=20, MIN_DELTA=0 in `pxr/scripts/pxr002_train.py`), selecting by primary-head validation MAE.
- Stage 1 (pilot convention): same constants, selecting by the pooled monitor MSE above.
- The maximum epoch count also sets the learning-rate decay schedule, so it is not merely an unused ceiling. Exact PXR-002 best checkpoints require the PXR-002 metrics files, which are not in the checkout; no best-epoch figure is recorded here.

**5. Optimisation.**
- Batch size 64 and the Chemprop stock learning-rate schedule (initial 1e-4, maximum 1e-3, final 1e-4, 2 warmup epochs). Basis: executed project precedent (PXR-002 runs used these stock defaults per `pxr/scripts/pxr002_train.py`; D018 does not list them), and they are also the Chemprop CLI generic defaults. They are not derived from CheMeleon.
- Stage 2 does not inherit stage-1 optimizer state: fresh optimizer state and a restarted scheduler and warmup at the start of stage 2, identical in both arms.

**6. Head and encoder.**
- Fresh FFN: 300 hidden units, 1 layer, dropout 0, an explicit library-default choice (Chemprop CLI defaults), not CheMeleon-derived.
- Mean aggregation and the encoder dimensions are forced by Chemprop's foundation-model path and the checkpoint; per the paper (external source, section 1.1): message-passing width 2048, depth 6, mean aggregation, 8.7M encoder parameters.
- The stage-2 protocol is matched across arms, including paired head initialization and paired downstream randomness per seed.

**7. External-source summary.**
- CheMeleon paper (Burns et al., arXiv 2506.15792 v2), main text: encoder fully fine-tuned with a fresh task head (section 3.1); no hyperparameter optimization (section 3.2); early stopping on a validation split (section 3.4) without a patience value. Downstream epochs, learning rate, schedule, batch size and FFN size are not stated in the main text; the paper points to a Supporting Information file that has not been read.
- Reported by the user as code precedent, not independently verified and not verified supplementary-text evidence: the CheMeleon authors' paper-era fine-tuning code specifies a 50-epoch maximum, patience 5 on validation loss and a fresh 256-unit head. The pilot deliberately does not reproduce these settings (100 epochs, patience 20 on primary validation MAE, 300-unit head).
- Chemprop CLI defaults (50 epochs, batch 64, same learning rates) are generic and are not a CheMeleon recipe.

**8. Reporting.**
- Validation MAE, Spearman and RMSE per seed and as the mean, with per-seed paired differences; descriptive only, with no threshold and no statistical test. RMSE requires primary-head validation predictions saved at the best epoch (a new output relative to PXR-002).
- Context points, not matched comparators: constant training mean 0.9218; ECFP4 + LightGBM 0.6049 validation MAE (D019); PXR-002 single-model validation mean about 0.546 (descriptor-based, 2,896 cohort).

**9. Timing.**
- Timing and smoke runs are feasibility checks only (speed, memory, weight loading), never evidence of learning; no hyperparameter, cap or budget is chosen from them. The timing route is a CoreHPC batch job (Timing route section below).
- Before any Slurm submission the standing practice is hash or diff verification of exact code and frames, measured interactive runtime with extrapolated total against requested wall time, and no benchmarking through Slurm. For the feasibility timing job only, the recorded bounded deviation is that it is run as a Slurm batch job because interactive gpu allocation fails, so its runtime is measured in that job and not interactively; hash verification and the extrapolated total against requested wall time still apply.

## Timing route (decided 2026-11-19)

The PXR-004 feasibility timing is run as a batch job on CoreHPC, using the Slurm wrapper `pxr/scripts/pxr004_timing.slurm` (sha256 `0a255a12e5054561b767beaca2b6117fe0820f3e26b5808d4378e7e6c92a1cf6`) against the staged package `pxr004_stage_20261119.tar.gz`. This is a deviation from the interactive-benchmark requirement and from the no-benchmarking-through-Slurm rule in section 9, made for the timing only because interactive allocation on the gpu partition fails (socket error "Insane message length"; same failure as PXR-002, `notes/Tripwire_PXR_002.md` section 5a). The deviation is limited to the feasibility timing.

The timing remains a feasibility check only: no learning evidence, no hyperparameter, cap or budget chosen from it, and no training run.

This entry does not authorize any training run, production training or any Slurm submission other than the timing job, and does not extend the batch deviation to any other benchmark or submission. The remaining pre-Slurm rules in section 9 (hash or diff verification of exact code and frames; extrapolated total against requested wall time) continue to apply.

## Production packaging and seeds (decided 2026-11-19)

The production pilot is packaged as three Slurm jobs, one per seed. Each job runs the direct arm and then the sequential arm for its seed on the same node, with a wall-time request of 1:00:00. The production wrapper is `pxr/scripts/pxr004_pilot.slurm`.

The three seeds are 20261125, 20261126 and 20261127. Both arms share each seed, so that head initialization and downstream randomness are paired per seed. The seeds are fixed before any result and are not searched. They are distinct from the PXR-002 seeds (20261117-20261119 and 20261120-20261124) and from the monitor draw seed 20261119.

Basis for the wall-time request: the worst-case p90 extrapolation of timing job 3132558 (`notes/Tripwire_PXR_004.md` section 8) is 0.096 h for the direct arm plus 0.375 h for the sequential arm, 0.47 h per seed; the 1:00:00 request is about 2.1 times that. The timing is a feasibility figure only; no epoch cap, patience or other hyperparameter derives from it.

This entry covers packaging, the seed values, preparation of the production wrapper and its hash list, and their documentation. It does not authorize any production training run or Slurm submission; a separate launch approval is required, and the pre-Slurm rules in Pilot design item 9 (hash or diff verification of exact code and inputs) continue to apply.

## Open (not decided)

- launch of any production training or submission;
- check of the CheMeleon Supporting Information or repository fine-tuning configuration;
- any numeric threshold or statistical test.

## Not authorized

- any installation, training or prediction;
- any SLURM submission other than the single feasibility timing batch job (`pxr/scripts/pxr004_timing.slurm`), which is authorized; every other run, submission and benchmark remains unauthorized;
- any use of the holdout for tuning, selection or evaluation;
- any official-test use;
- retraining on train plus validation;
- any change to the D014 split or grouping;
- any numeric improvement threshold or statistical test.

# D021 — Updated T121 plus Molecule-Level Descriptors versus Updated T121 (CYP Descriptor Comparison)

**Decision date:** 2026-11-19

**Status:** Approved as a plan. Authorizes local implementation (code and tests) of the components below and the descriptor cache build. **This record authorizes no training, screening run, cell run, GPU job or SLURM submission; each requires separate approval after the gates in item 8.**

## Decision and scope

1. **Question.** On the frozen D007 development matrix, does adding molecule-level RDKit descriptors to updated T121 give a lower aggregate O150 (item 6) than updated T121? This is a development-selection comparison, not unbiased validation. Updated T121 remains the reference (D015). No protected data are used: the 736-compound internal test and the 750-compound challenge set are not touched.
2. **Arms.** The design is replicated over screening seeds. Arm R is updated T121: its existing screening run (seed 20261101) with its 150 cells (O150 0.6769540372619428) is replicate 1 of R and is untouched; arm R gets two new screening runs (seeds 20261102 and 20261103) with 150 cells each. Arm D is updated T121 with descriptors in both the screening stage and the pIC50 stage (Design A), with three screening runs (seeds 20261101, 20261102 and 20261103), each feeding 150 cells. In total: 5 screening runs and 750 cells (R: 2 new screening runs and 300 new cells; D: 3 screening runs and 450 cells). Design B (descriptors in the pIC50 stage only) is not chosen.
3. **Descriptor input.** Chemprop 2.3.1 `v1_rdkit_2d_normalized` (200 columns) with positions 39, 41, 43 and 45 dropped for every molecule, leaving 196 descriptors. The dropped columns are the partial-charge descriptors MaxAbsPartialCharge, MaxPartialCharge, MinAbsPartialCharge and MinPartialCharge, which are non-finite for four metal-containing screening-only molecules: OCNT-2328639 (Au, P, S), OCNT-2328920 and OCNT-2328982 (Fe), and OCNT-2328924 (Bi). Values are fixed and bounded in [0, 1]. No molecule is excluded and nothing is imputed. Descriptors are computed once per molecule from the SMILES the stage actually uses, cached as a hashed, label-free artifact with the RDKit and Chemprop versions recorded, and not recomputed on CoreHPC.
4. **Integration and scaling.** Descriptors are concatenated to the aggregated molecule vector at readout (FFN input 600 + 196 = 796 for trial 121). Normalized values are fixed, with an identity transform and no additional learned descriptor scaler in either stage.
5. **Pipeline.** Each screening run uses the same screening data, exclusions, 50 epochs, warmup 10 and selection rule as the updated-T121 screening, with its own screening seed. Each screening seed s is run in both arms, paired by seed label only: matched labels do not eliminate training variation, and the descriptor arm's wider first layer consumes the random stream differently, so initializations are not matched. Every selected screening checkpoint feeds the same 150 D007 cells with the same split manifests and training seeds (matched potency evaluations), each fitting a fresh pIC50 model and training-fold target scaler and transferring all shared state except the final projection and output normalization (transfer rule unchanged), with the same CI-weighted training, weighting, fit horizon and callbacks, and the frozen scorer. Trial 121's tuned `sampled_config` is unchanged and is not retuned. The number of screening seeds, 3, is fixed in advance; adding seeds after seeing results would be a new decision.
6. **Evaluation.** O150(arm, s) is the mean macro ST-RAE over the 150 cells fed by screening checkpoint s; lower is better. Aggregation uses equal-weight arithmetic means over the three screening replicates: Obar(arm) is the mean over s of O150(arm, s); the per-replicate paired difference is delta_s = O150(D, s) − O150(R, s); the aggregate is delta_bar, the mean of delta_s, which equals Obar(D) − Obar(R). The D013 strict-lower principle is applied to the aggregate: D is favoured if and only if delta_bar < 0 strictly, with no minimum effect size; delta_bar equal to or above 0 is not favoured; no bootstrap requirement. Reported alongside, not as criteria: all three delta_s with their signs, the per-replicate O150 values, Obar(R) and Obar(D), and per-isoform values from the same scorer output. If delta_bar < 0 while some delta_s are not negative, the disagreement is stated with the result. The reference for this comparison is Obar(R); the earlier single-run O150 0.6769540372619428 is replicate 1 of R.
7. **Not changed or added.** No retuning, ensembling, screening seeds beyond the three fixed in item 2, data-driven descriptor selection, imputation, molecule exclusion, or CheMeleon in this comparison. CheMeleon is queued after this comparison and is not scoped here.
8. **Gates before any training or run.** Separate approval; a cache-time finiteness gate over every molecule to be featurized; a regression test that the graph-only path is unchanged; tests for descriptor-to-molecule alignment under shuffling and for strict screening-to-pIC50 transfer with the 796-input layer, including refusal of a graph-only checkpoint; package hash verification on CoreHPC; and an interactive runtime measurement of the screening stage and one cell before production; run roots are kept per (arm, screening seed). The Session 007 batch-benchmark deviation does not carry over; any new deviation requires separate approval.
9. **Interpretation limits.** The result is a whole-pipeline development-validation result. The three screening replicates of each arm feed the same 50 partitions and 3 training seeds, so the replicates share compounds and folds and are not independent replications; they sample screening-training variation only, not partition or compound sampling. No confidence interval or significance statement is made, and the spread across the three replicates is descriptive. Trial 121 was tuned graph-only, so a null result does not show that descriptors cannot help, and a positive result is conditional on that configuration. The 50 partitions are not independent and the three seeds share partitions. No challenger is selected. The D012 summary-versus-record discrepancy and the C0_COMPARISON.json provenance (D013 Amendment 4 item 6) remain separate and unresolved.

## Relation to existing records

D006 and the D007 search section exclude descriptors for those records only and are not amended. D015 (updated T121 as reference) and D013's improvement rule are referenced and unchanged. This record supersedes nothing.

## Evidence basis

Claude Code, 2026-11-19: T121 is graph-only (code and the D006/D007 exclusions; job 3120318 loaded all 150 checkpoints strictly into the graph-only model). The 200-column descriptor set is finite for all 4,169 development compounds; the four screening-only molecules named in item 3 are non-finite only in the four dropped columns. The earlier screening-side finiteness check covered all screening-file molecules except the 740 adjudicated protected-identity rows (10,727 molecules, a superset of the screening-stage set); the molecules the screening stage actually uses are the 6,947 in the descriptor cache, which passed the cache-time finiteness gate after the four-column drop. No exact decomposition of the difference between 10,727 and 6,947 is claimed. Literature read: Yang et al. 2019 (descriptor effect is dataset-dependent) and the Chemprop v2 documentation; Fang et al. 2023 only through secondary summaries.

Claude Code, read-only findings of 2026-11-19 on development compounds only (protected rows and the 740 adjudicated protected-identity screening rows not read; no representation changed): the frozen screening loader skips every identity-linked class, so the screening stage contains no development compounds (descriptor cache: 4,169 development plus 6,947 screening-stage molecules, disjoint, 11,116 in total); all 4,169 name-linked screening/development pairs have identical SMILES strings; one linked train screening molecule (OCNT-2328658) matches development compound OCNT-2328450 by InChIKey with only double-bond stereo notation differing and identical descriptors; three of the five kept first-block near matches have a development counterpart differing only in stereochemistry with identical descriptors, and two have no development counterpart. The descriptor cache was built at `cyp/artifacts/d021_descriptors/descriptor_cache_v1`: manifest SHA-256 `870188de60c0eca47d8b8af6eb4ba8529a589273965f2beca2c665fef5edf740`, `descriptors.npz` SHA-256 `03734bbe8f73fd6336754886d5c0cae60513eae908fc23311087b2bda7221a46`, 11,116 molecules, 196 columns, values in [0, 1], Chemprop 2.3.1, RDKit 2026.03.6.

## Not authorized

- any training, screening run, cell run, model run beyond local CPU tests, GPU job or SLURM submission;
- any change to the D007 split, to arm R's existing replicate-1 artifacts (its screening run and 150 cells), or to the frozen scorer; the new arm R replicate runs write separate artifacts;
- any use of protected data;
- imputation or molecule exclusion;
- treating the CheMeleon queue item as approved;
- adding or dropping screening seeds after results.

## Governing principle

The comparison isolates the effect of adding fixed molecule-level descriptors to the unchanged updated-T121 configuration, under the unchanged D013 improvement rule and the frozen scorer.

# D022 — Pretrained CheMeleon Encoder in the Updated-T121 Two-Stage Pipeline (CYP Design)

**Decision date:** 2026-11-21

**Status:** Approved as a design only. **This record authorizes no audit, redesign, implementation, training, screening run, cell run, GPU job or SLURM submission; each requires separate approval.**

## Decision and scope

1. **Encoder.** The pretrained CheMeleon encoder replaces the current encoder. It is fully fine-tuned through CYP screening and then through potency (pIC50). No frozen-encoder comparison is made.
2. **Recipe carried over.** The remaining recipe of updated T121 (D015), not frozen T121, is carried over: head width, depth and dropout; supervision; weighting; batch size; and stage-transfer behavior.
3. **Head input.** The head input is adapted to the 2048-dimensional CheMeleon output. No descriptors are appended.
4. **Learning rates, both stages.** Head: the updated-T121 Noam schedule is retained exactly, with initial rate 1.4283739994469765e-5, peak rate 8.245400010426866e-4, final rate 2.0141638331344468e-4 and warmup of 10 epochs. Encoder: exactly 0.1 times the head rate throughout the schedule, including the initial, peak and final values, with the same schedule shape and warmup.
5. **Stage rules, unchanged.** Screening runs 50 epochs without early stopping, with its existing validation checkpoint-selection rule. Potency runs a maximum of 50 epochs with patience 20 and its existing checkpoint selection. The optimizer and scheduler are reset at the screening-to-potency transition.
6. **Evaluation, unchanged.** The existing evaluation, comparator artifacts and O150 rules are unchanged.

## Claim boundary

The 0.1 encoder-to-head ratio has experimental precedent and is not evidence of superiority; its use across this two-stage schedule is the chosen design. A result tests the complete CheMeleon-based setup, not pretraining alone.

## Relation to existing records

D015 (updated T121 as reference) and D021 are referenced and unchanged. This record supersedes nothing.

## Not authorized

- any audit, redesign, implementation, training, screening run, cell run, GPU job or SLURM submission;
- any implementation plan, acceptance criterion or next step, none of which is decided here;
- any frozen-encoder comparison or appended descriptors;
- any change to the evaluation, comparator artifacts or O150 rules.

## Governing principle

The CheMeleon-based setup is evaluated as a complete design under the unchanged updated-T121 recipe, stage rules and evaluation.

## Amendments

**Amendment 1 (2026-11-21) — Open design items settled: aggregation, dropout, batch size, acceptance rule.** Authorizes no audit beyond that already completed, implementation, training, screening, cell run, GPU job or SLURM submission; each requires separate approval.

1. **Aggregation.** Mean aggregation, matching the pretrained encoder's setup, replaces the current norm aggregation for this design.
2. **Dropout.** Encoder dropout 0.0, from the CheMeleon checkpoint. Head dropout 0.4, the updated-T121 head setting.
3. **Batch size.** 16, the updated-T121 batch size.
4. **Rationale for items 1 to 3.** The pretrained encoder's own setup and the updated-T121 head settings are kept distinct.
5. **Acceptance rule.** CheMeleon is compared against the descriptor-free updated T121 (arm R) over the same three screening seeds, with matched O150 evaluation. CheMeleon is preferred only if its mean macro ST-RAE (mean over the three seeds of O150, lower is better) is lower than that of arm R. The paired seed differences and per-isoform results are reported alongside the mean. No statistical-significance claim is made for a lower mean.

This amendment replaces the "no acceptance criterion" limit in "Not authorized" above for item 5 only. All other D022 text and all other decisions are unchanged.

# D023 — D022 CheMeleon Results Frozen

**Decision date:** 2026-11-23

**Status:** Approved and frozen. **This record decides no follow-up and authorizes no run, training, GPU job or SLURM submission.**

## Decision and scope

The D022 results are frozen. Frozen means the artifacts below are preserved unmodified, are not overwritten, are not re-run into the same roots, and the reported result is not revised, unless a later explicit decision says otherwise.

1. **Result.** The D022 O150 aggregation report `/scratch/user/mhuang8/tripwire_staging/t121_d022_o150_report_20261123.json`, SHA-256 `3f70eb45a630548fff3b24460b201d9cd546c9e9245950c06f39dc4637a288ab`, and the result it states: CheMeleon is not preferred under D022 Amendment 1 item 5; mean paired difference (CheMeleon minus arm R) `+0.031702754`.
2. **Screening runs.** `t121_d022_c_s1_screen_run`, `t121_d022_c_s2_screen_run`, `t121_d022_c_s3_screen_run`, with selected-record SHA-256 `330c4706a31bfc86c4326ecb49966e36eca261c3fb82454350d82cca7399825a`, `1242c5772ca7844a3ccb5a0fa84c22488aec746fe9d897c4adf4c2808c0dadc9` and `d59633bc694c7f360aae8f74bdb38f7861e125c5c5223703904157ed1aa6d84e` respectively.
3. **Cell roots.** `t121_d022_c_s1_cells_run`, `t121_d022_c_s2_cells_run`, `t121_d022_c_s3_cells_run`, 150 completed cells each.
4. **Package and manifests.** The deployed package `t121_d022_package_20261121` (tarball SHA-256 `781ba3f327e53fd7f624bfe529b0c133da0a95d66b6c85331a1d962ea814900f`) and the screening manifests.
5. **Qualification evidence.** The smoke result (`result.json` SHA-256 `62c034709ccabe284c69eaa60b7eb41cf2b93a402f23ed01332b685ec6af4ed6`) and the timing output.
6. **Frozen config.** `cyp/artifacts/d022_chemeleon/chemeleon_config.json`, SHA-256 `444d37bc3f2501237e5734893a48522bd60b93b8cbed5ece3a3324830eb67e4b`.

All roots are under `/scratch/user/mhuang8/tripwire_staging/` on CoreHPC. Hash inventories and evidence: `notes/Tripwire_CYP_009.md` and `notes/Tripwire_CYP_009_supporting.md`.

## Relation to existing records

D022 and D021 are referenced and unchanged. The Governing-principle question and the leftover untracked files noted in the Session 008 handoff (`notes/Handoffs/Tripwire_CYP_008_Handoff_20261121.md`, §5) are neither closed nor altered by this record.

## Not authorized

- any follow-up to the D022 result, none of which is decided here;
- modification, overwriting or re-running into the frozen roots of any artifact listed above;
- any revision of the reported result;
- any change to D022 or D021.

## Governing principle

The D022 result stands as reported, on preserved artifacts, until a later explicit decision says otherwise.

# D024 — Screening-Informed Prediction-Penalty Comparison: Three-Arm Design Definitions (CYP)

**Decision date:** 2026-11-24

**Status:** Approved as design definitions only. **This record authorizes no implementation, training, inference, checkpoint loading, benchmarking, GPU job, SLURM submission or commit; any run requires separate approval.**

## Decision and scope

Motivating context only: `notes/Tripwire_CYP_009.md` section 12 (descriptive screening-versus-error analysis). Its findings are not restated here and are not evidence that a penalty improves performance.

1. **Arms.** (i) Updated T121 unchanged; (ii) Q3-cutoff penalty; (iii) response-rank penalty. All arms use the existing updated-T121 recipe, partitions and seeds. Initially all arms use the same r1 screening checkpoint (selected epoch 16) and the matched 150 cells and seeds (5 repetitions x 10 folds x 3 cell seeds) of the saved updated-T121 baseline, on all four enzymes.
2. **Evaluation.** Metrics are unchanged. The primary metric is macro ST-RAE per cell (lower is better), reported overall and per enzyme. The evaluation is development evaluation only, because the partitions have already been inspected. Protected test data are untouched.
3. **Weights.** Weights are computed separately for each repetition, fold and enzyme, only from labelled training-fold molecules with verified screening values; the seeds of a fold share that fold's weights. No validation or test molecule enters either calculation.
   - Cutoff arm: the cutoff is Q3 of screening log2fc in that population; values strictly above Q3 are flagged. Flagged molecules are relatively weaker responders, not confirmed inactives. The participant's absolute cutoff and any fixed pIC50 ceiling are not imported.
   - Rank arm: log2fc is ranked ascending, ties take the average rank, and the raw weight is (average rank - 1)/(n - 1).
   - Normalization: each arm's weights are normalized to population mean 1 within that enzyme and training fold (not per batch); the cutoff arm uses the actual flagged fraction. Equal average weights do not guarantee equal realized penalty losses.
4. **Q3 interpolation.** Linear interpolation between neighbouring observations. This is the quartile computation convention only; it assumes no linear relationship between screening response and potency or penalty strength.
5. **Loss.** The existing base loss is unchanged (masking, uncertainty weights, task weights, reduction). P = sum of w x relu(standardized prediction - standardized upper confidence bound)^2 over observed training cells, divided by the same observed-cell count the base loss uses. Total loss = existing loss + lambda x P. Native upper bounds are standardized with the same training-fold target scaler as the targets. P is not multiplied by the CI-width weights again. The unchanged arm has no extra term. lambda = 0 must reproduce the existing loss calculation exactly.
6. **Missing, unverified and duplicate screening values.** A molecule with a missing or unverified screening value receives no extra penalty; its ordinary supervised loss and the observed-cell denominator are unchanged. Duplicate screening records are collapsed only when identity, enzyme, condition and value agree; conflicting records are flagged and excluded from the extra term, with counts reported and no silent choice.
7. **Degenerate populations.** With fewer than two eligible molecules, or all-equal responses, the extra penalty is switched off for that enzyme and fold, with the reason logged (a deliberate fallback). If no molecule is strictly above Q3, the cutoff arm has no eligible penalties for that enzyme and fold (logged); the rank arm is assessed separately and is not automatically switched off.
8. **Tail reporting (a reporting definition, not a training cutoff).** The most over-predicted and most under-predicted 10% of molecules are identified per enzyme by each molecule's mean signed error in the saved updated-T121 baseline. The same molecule groups are kept across arms. Overall and per-enzyme metrics are also reported, because errors can move to other molecules. Group membership is chosen from the baseline's own validation errors, so changes on those groups are not independent evidence.
9. **Logging.** The agreed loss components are recorded: base loss, unscaled penalty component, lambda-scaled contribution, and flagged counts per enzyme and fold. The frozen executor is not changed. Small summaries are saved after every epoch so a failed run keeps its history. No new logging framework is introduced.
10. **Implementation approach.** Opt-in functionality in the existing updated-T121 code, with no parallel pipeline and the frozen baseline artifacts unchanged. Earlier test passes are historical evidence only; the relevant tests, including the new penalty tests, are rerun after implementation.

## Not decided

- the numeric lambda and its selection rule (lambda stays configurable and unset; no record establishes typical loss-component magnitudes);
- the adoption criterion;
- whether to extend beyond r1 to all three screening replicates;
- whether any lambda = 0 training fit or GPU measurement is wanted (neither is required or authorized by this record; a fresh training reproduction of a saved cell has not been demonstrated, only saved-baseline scoring was reproduced);
- how "condition" maps to fields of the screening file for duplicate collapsing;
- the coverage and direction check for CYP2C9 and CYP3A4, which is unaudited.

## Relation to existing records

D021, D022 and D023 are referenced and unchanged. D023's frozen artifacts are not modified. This record supersedes nothing.

## Not authorized

- any implementation, training, inference, checkpoint loading, benchmarking, GPU job, SLURM submission or commit;
- any use of protected test data, or any selection or fitting of a rule on validation labels;
- any lambda value, adoption criterion or extension to further screening replicates;
- any change to the frozen baseline artifacts, the frozen scorer or the existing executor;
- any change to D021, D022 or D023.

## Governing principle

The three arms differ only in the screening-informed penalty term, computed from training-fold information alone, under the unchanged updated-T121 recipe, partitions, seeds and evaluation.

## Amendment 1 (2026-11-24) — Lambda, adoption rule, replicate scope, lambda = 0 checks, condition key, tails

**Status:** Approved as design and evaluation definitions only, with the same limits as D024. **This amendment authorizes no implementation, training, inference, checkpoint loading, benchmarking, GPU job, SLURM submission or commit; any run requires separate approval.** D024's text above is unchanged. D021, D022 and D023 are unchanged. This amendment closes the following D024 "Not decided" items: numeric lambda, the adoption criterion, extension beyond r1, the lambda = 0 training fit or measurement, the condition key for duplicate collapsing, and the per-enzyme tail definition.

1. **Lambda.** lambda = 1.0, fixed for both penalty arms and all four enzymes; there is no lambda search. It is a clear first test, not an empirically calibrated strength. Mean-one weights do not guarantee equal influence of the penalty and the base loss; their actual contributions are logged as defined in D024 item 9. A negative result rejects only this strength, not every possible lambda.
2. **Adoption rule (deliberately strict; a small regression can block adoption; not established by D022 or D023).** A penalty arm passes only if all of the following hold relative to the unchanged updated T121 over the matched 150 cells: (a) lower mean macro ST-RAE; (b) no worse mean in any of the 12 enzyme x seed comparisons; (c) lower MAE on each enzyme's fixed over-prediction tail; (d) no higher MAE on each enzyme's under-prediction tail. If both arms pass, the arm with the lower macro ST-RAE is selected; an exact tie goes to the cutoff arm as the simpler rule. If neither passes, the unchanged updated T121 is kept.
3. **Screening replicates.** r1 only for the primary comparison. A passing arm is a provisional winner. Comparing unchanged versus that winner on r2 and r3, before calling it robust across screening runs, is a separately authorized confirmation stage and is not part of the current comparison. The three downstream seeds on r1 do not test screening-replicate variation.
4. **lambda = 0.** No separate lambda = 0 training reproduction or loss-measurement run. The existing saved unchanged arm is used. Deterministic loss-and-gradient equivalence tests at lambda = 0 through the modified loss path are required, together with the implementation smoke checks already required. This checks compatibility and does not claim the original training trajectory was reproduced.
5. **Condition key.** For the current screening file the condition key is (Molecule_Name, enzyme); it has no duplicate keys today. The D024 item 6 duplicate policy stays as a safeguard: verified identical records collapse; conflicting or unverified records receive zero extra penalty with a report, and the base loss is retained. If the input later adds concentrations or repeat assay conditions, aggregation stops until the condition key is updated; records are never silently averaged.
6. **Tails.** Tails are per enzyme. Unique compounds are ranked by their baseline mean signed error across their available predictions; the top and bottom 10% cohorts are fixed once and used for every arm; overall metrics are reported alongside.

### Not decided by this amendment

- How per-compound predictions for the penalty arms are obtained for the tail-MAE part of the adoption rule. Only the unchanged arm has saved per-compound predictions (r1 baseline, 150 cells). The options are validation-only inference from each cell's best checkpoint with the existing inference script (the route that produced the baseline rows; it needs checkpoint loading and a run) or capture inside the training run. Nothing is authorized.
- Operational readings that need confirmation: "no worse" at equality passes; the 12 comparisons are 4 enzymes x the 3 cell seeds, each the mean per-enzyme ST-RAE over that seed's 50 cells; the over-prediction tail MAE must be strictly lower and the under-prediction tail MAE not higher; MAE is taken over all predictions of the cohort's compounds; cohort size is max(1, round(0.10 x n)).
- Runtime measurement and wall-time sizing before any production submission. The working rule (measured interactive runtime with extrapolated total against requested wall time; no benchmarking through Slurm) is unchanged; interactive GPU is unavailable on the login VM and no timing run is authorized.
- The coverage and direction check for CYP2C9 and CYP3A4 remains unaudited and undecided.

### Limitations

With no lambda = 0 trajectory reproduction, a difference between a penalty arm and the saved unchanged arm can include non-penalty sources (code version since the baseline was trained; GPU nondeterminism). Tail cohorts are chosen from the baseline's own validation errors, so changes on them are not independent evidence. All results are development evidence on already-inspected partitions.

## Amendment 2 (2026-11-24) — Implementation plan, verified screening values, adoption readings, per-compound predictions, runtime sizing

**Status:** Approved. The revised Tripwire-CYP-010 implementation plan is approved, and the bar of D024 and Amendment 1 on implementation is lifted for the code, configurations and tests of the three-arm comparison. D024's and Amendment 1's text above is unchanged. D021, D022 and D023 are unchanged. The reason for this amendment is to authorize implementation and to close the items Amendment 1 left open on adoption readings, per-compound predictions and runtime sizing.

1. **Implementation design.** The penalty is opt-in and is applied in `training_step` from a model-held table keyed by molecule ID. The dataset, collate function, model builder and screening stage are unchanged, and no model parameters are added. The planned files are the new module `cyp/scripts/t121_screening_penalty.py`; frozen configurations under `cyp/artifacts/d024_penalty/`; edits to `t121_weighted_training.py`, `t121_production_cell.py` and `t121_cells.slurm`; the new files `t121_d024_layout.py`, `t121_d024_build_package.py` and `t121_d024_aggregate.py`; and tests. The executor, scorer, inference script, baseline artifacts and D022/D023 outputs are unchanged. Equivalence at lambda = 0 is tested against the pre-edit module at commit `9bcf355`.
2. **Verified screening value.** A screening value is verified when its identity class is `full_key_match` or `largest_fragment_match` and the screening SMILES equals the adjudication SMILES. Any difference between screening SMILES and training-CSV SMILES among such molecules stops the weight preview for review.
3. **Adoption readings.** Equality passes the no-worse condition. The 12 comparisons are 4 enzymes x 3 cell seeds, each the mean per-cell per-enzyme ST-RAE over that seed's 50 cells. The over-prediction tail MAE must be strictly lower and the under-prediction tail MAE not higher. MAE is taken over all predictions of a cohort's molecules. Cohort size is max(1, round(0.10 n)), with ties broken by molecule name.
4. **Per-compound predictions.** Predictions for the penalty arms come from validation-only inference from each cell's best checkpoint with the existing inference script.
5. **Runtime sizing (one-off deviation).** Because an interactive GPU is unavailable, the measured-interactive-runtime rule is deviated from once, for this comparison: wall time is sized from past batch timings, cell 0 of each arm is run first (its timing, used to confirm the sizing, is a form of batch timing), and the existing 12 h per-cell request is retained. This is not a standing permission.
6. **Precision and file location.** Population weights and quantiles use float64; training precision is unchanged. The population and weight files and the per-epoch log are written in the cell directory, outside `fit/`.
7. **Execution order in the approved plan.** (i) Local tests. (ii) Local weight preview over all 50 folds x 4 enzymes, stopping on unexpected missing counts, a disabled fold or a SMILES difference. (iii) Tail cohorts built from the saved baseline and hash-pinned before new results exist. (iv) Package, transfer, `SHA256SUMS` verification and loaded-module check. (v) Cell 0 of each arm, for integrity checks only; its scores change nothing. (vi) Cells 1-149 per arm. (vii) Validation inference per arm. (viii) Aggregation. Planned items require no further separate approval.

### Not decided by this amendment

- The coverage and direction check for CYP2C9 and CYP3A4 is not closed by this amendment.
- The r2 and r3 confirmation stage remains a separately authorized stage under Amendment 1 item 3.

### Limitations

The bar this amendment states as lifted is the bar on implementation. No commit authorization is stated. Amendment 1's limitations are unchanged.

## Amendment 3 (2026-11-24) — CYP3A4 coverage gap and report-only coverage split

**Status:** Approved. D024's text, Amendment 1 and Amendment 2 are unchanged. D021, D022 and D023 are unchanged.

1. **CYP3A4 coverage gap.** In the local weight preview, 366-391 labelled training molecules per fold have no CYP3A4 screening row; no other enzyme has such molecules. This gap is handled by the D024 missing-value rule: no extra penalty is applied to those molecules, and the ordinary supervised loss and its denominator are kept. The plan continues to packaging (Amendment 2 item 7, step iv).
2. **Report-only coverage split.** CYP3A4 results are additionally reported separately for molecules with and without screening coverage, alongside the full-enzyme and fixed-tail results, from the same saved predictions and with no new training. It is descriptive only. It is not an adoption clause and does not alter the adoption rule of Amendment 1 item 2 or the readings of Amendment 2 item 3.
3. **Definition of coverage.** A molecule is covered when a verified CYP3A4 screening value exists under the verified-value rule of Amendment 2 item 2; otherwise it is not covered. This reading is open to correction. The grouping is built once from the screening inputs for the molecules in the baseline predictions and hash-pinned before any penalty-arm result exists.

### Not authorized

- any use of the coverage split in the adoption decision, or any additional adoption criterion;
- any change to the penalty definitions, weights, lambda or tail cohorts;
- any training, inference, GPU job, SLURM submission, transfer or commit.

### Limitations

The coverage split is descriptive. It does not close the coverage and direction check for CYP2C9 and CYP3A4 left open by Amendment 2.

# D025 — Screen-Head Prediction Exposure: Checkpoints, Heads and Output Scope (CYP and PXR)

**Decision date:** 2026-11-24

**Status:** Approved as scope and design decisions only. **This record authorizes no code writing, inference, run, SLURM submission or use of protected data; an implementation plan is prepared separately and requires its own review.**

## Decision and scope

Context: the CoreHPC loading smoke recorded in `notes/Tripwire_CYP_010.md` section 11 and `notes/Tripwire_CYP_010_supporting.md`.

1. **Tier-2 score reproduction.** Tier-2 score reproduction is not a mandatory gate. Settled checks (hashes, strict load, column order, units, eval-mode behaviour, as passed in the loading smoke) are not repeated unless a specific implementation change introduces a new failure mode, which must be named. The loading smoke is a loading-path verification and is not predictive validation.
2. **CYP screen value.** The verified r1 screening checkpoint `epoch_016.ckpt` (SHA-256 `96b75ceb4ddd629373e2356ba5cff3ae8ba58d27a4de1c48db0091646bcd5e7c`; zero-based epoch 16), as a single checkpoint, produces all four CYP screen outputs in native log2fc, in the contract order CYP1A2, CYP2C9, CYP2D6, CYP3A4 (CYP3A4 is index 3). There is no r2 or r3 averaging.
3. **PXR screen value.** The verified PXR-004 stage-1 checkpoints for seeds 20261125, 20261126 and 20261127 (SHA-256 `56ba8157de3285b7c7c94e3f3242ed1dbdda171e8c3b745a17b3935e4a3cff1d`, `15eabba65475cbfad748d8a902cf8f8066dcbc1270614d32f6e262a11b9e17b2` and `6fabe68ba493c53798defc7f006832b22aeb07663566921f5148223d15acbf98` respectively) supply the 8.25 uM head (output index 0) in native log2fc. Each seed's prediction is retained and their arithmetic mean is reported. There is no selection among seeds. Stage-2 potency checkpoints are never substituted for screen checkpoints.
4. **No new fitting.** No new fit, tuning or checkpoint selection.
5. **Input.** Any inference requires an explicit molecule input-file argument and has no default dataset. No project dataset is read or run on at this stage. No internal-test, challenge or other protected-set use is authorized. The target molecule set is not named.
6. **Output.** Predictions are written to a new, separate output. The five existing potency outputs, existing result files and frozen artifacts stay unchanged. The new predictions are reported alongside the potency report without overwriting it. No thresholds, automatic flag logic or review-trigger implementation is part of this step; these stay separate from exposing the existing predictions.

## Not decided

- Where later inference runs: an explicit decision entry is required. The login-node CPU option with a five-minute extrapolation limit is not adopted; the five-minute figure is not a rule and the login node is not assumed to be permitted. The permitted location is to be resolved from CoreHPC policy documentation and project rules. No CoreHPC usage-policy or login-node document exists in the repository records (notes, handoffs, CLAUDE.md, references, external and qualification were searched); a web search did not locate a CoreHPC-specific policy (the older Wynton cluster's guidance that login nodes are for file handling and job submission concerns a different cluster and is not authoritative here); the loading smoke ran on the login host CPU as a precedent and not as a recorded permission; interactive `salloc` and `srun` fail on the login VM; batch runs so far were one-off approved deviations and not standing permissions.

## Relation to existing records

References the CYP-010 loading smoke and D024. Changes no earlier decision.

## Not authorized

- any code writing, inference, run, SLURM submission or checkpoint loading beyond what earlier records already authorize;
- any use of a project dataset, internal-test, challenge or other protected set;
- any r2 or r3 averaging, seed selection, new fit, tuning or checkpoint selection;
- any substitution of a stage-2 potency checkpoint for a screen checkpoint;
- any threshold, automatic flag logic or review-trigger implementation;
- any overwrite or change of existing potency outputs, result files or frozen artifacts;
- any assumption that the login node is a permitted inference location.

## Governing principle

Existing verified screen heads are exposed as additional, separate predictions from fixed checkpoints, with no new fitting and no change to existing outputs.

## Amendment 1 (2026-11-24) — Implementation of screen-prediction exposure: code, tests and pins authorized, with corrections

**Status:** Approved as an implementation-writing authorization only. **This amendment authorizes the writing of code, tests and frozen pins and input files. It authorizes no run, inference, transfer-and-run, SLURM submission, protected-data use, threshold or flag logic.** D025's text above is unchanged except that its bar on code writing is lifted for the files named here. The inference location remains open: an explicit decision entry is required.

1. **CYP model construction.** The CYP model is built through the pinned r1 builder `build_t121_screen_prefit_state`, not a copied constructor. The builder reads the pinned screening input files to construct the model and dataset object; no prediction is made on those molecules.
2. **Retained design.** A separate new output; a synthetic smoke input that is not a project dataset; per-row error reporting with no row dropped; and an exact-file SHA-256 protected-file guard. The guard catches exact-file mistakes only and does not catch derived or excerpted protected data.
3. **Checkpoint manifest.** The manifest names four checkpoints: the r1 CYP screen checkpoint and the three PXR-004 stage-1 seeds. It does not name six.
4. **Identifiers.** Input identifiers are preserved as literal text, with no type inference and no stripping, and duplicate identifiers are recorded. CYP `Molecule_Name` and PXR `row_id` are not assumed interchangeable with the input identifier; a later join requires an explicit, reviewed mapping. The earlier plan statements that the manifest names six checkpoints and that both potency keys are `input_id` are superseded by items 3 and 4.
5. **Training mode.** Inference batches never switch a model or its output transform into training mode. The PXR stage-1 transform is verified separately in the smoke, on a deep copy.
6. **Targeted comparison.** Because the PXR loading path differs from the loading smoke (scaler constants pinned instead of recomputed from training frames), the test plan includes a small comparison against the saved 16-molecule PXR smoke predictions. This is a targeted check of changed code and not the retired full-validation reproduction. The project-data reads it needs are the three PXR smoke `result.json` files and the staged PXR training frame `pxr/artifacts/pxr002_aux/pxr002_train_frame.csv` (read only to look up the SMILES of the 16 molecule ids); these are named here for review before any execution approval.
7. **Commands.** Complete commands are provided before any execution approval is requested.

### Not authorized

- any run, inference, transfer-and-run, SLURM submission or checkpoint loading beyond what earlier records authorize;
- any protected-data use, threshold or flag logic;
- any resolution of the inference location;
- any change to D025 items 1-6.

## Amendment 2 (2026-11-25) — Execution location for screen-prediction inference

**Status:** Approved as a record correction and command-preparation authorization only. **This amendment authorizes no run, no selection of a real input and no protected-data use.** D025's text and Amendment 1 above are unchanged. This amendment supersedes, to the extent stated below, the D025 "Not decided" item on where later inference runs and the D025 "Not authorized" bullet on assuming the login node is a permitted inference location.

1. **Execution location.** The execution location for screen-prediction inference is not a new decision. Inference and evaluation runs for the existing screen heads use the established CoreHPC CPU evaluation and inference route through the existing environment, as used for the completed screen-head checks and the inference smokes: the CoreHPC login host, environment `/scratch/user/mhuang8/envs/tripwire_cyp002`, CPU, an explicit thread count, and outputs to new directories under `/scratch/user/mhuang8/tripwire_staging/`. This is a continuation of that route and not permission for unlimited login-host compute. SLURM training stays separate.
2. **No new prerequisite.** No new interactive-allocation requirement and no further policy-search prerequisite is introduced unless a specific new restriction appears or the workload is materially different.
3. **Five-minute limit.** The earlier proposal of a five-minute extrapolation limit remains not adopted as a rule.
4. **Closed.** The following are closed and are not reopened, repeated or rebuilt: the verified checkpoints (r1 `epoch_016.ckpt` and the three PXR-004 stage-1 seeds), the loaders, native units, the seed package, and the tested `cyp/scripts/screen_predict.py` (38 of 38 local tests; CoreHPC synthetic smoke and the targeted PXR comparison passed; `notes/Tripwire_CYP_010.md` section 11 and `notes/Tripwire_CYP_010_supporting.md`). The loading smoke is not repeated and tier-2 score reproduction is not reopened.

### Not decided by this amendment

- the selection of a real input file;
- the explicit CYP/PXR identifier mapping for any later join;
- the review trigger and thresholds;
- the PXR hit definition.

An explicit decision entry is required for each.

### Not authorized

- any run, inference or SLURM submission;
- the selection of a real input file, or any protected-data use;
- unlimited login-host compute;
- any change to D025 items 1-6 or to Amendment 1.

## Amendment 3 (2026-11-25) — Real input set for the first screen-prediction run; input-builder writing authorized

**Status:** Approved as an input-set definition and a writing authorization for a read-only input builder and its tests only. **This amendment authorizes no run of the builder, no transfer and no run of `screen_predict.py`; the first real inference run is not authorized by it.** D025's text, Amendment 1 and Amendment 2 are unchanged.

1. **Real input set.** The first real screen-prediction run uses molecules with measured CYP3A4 and PXR 8.25 uM responses that both screen models excluded from training and checkpoint selection (CYP: not in the 6,947-molecule screening stage, i.e. identity-linked or `bridges_protected`; PXR: aux labels not in the stage-1 training frame), minus protected material by construction. The removals are: CYP internal-test and challenge-blinded tiers (77 molecules); all PXR holdout-role molecules (consumed holdout; 190); the 4 CYP `bridges_protected` molecules; and molecules whose CYP screening-file SMILES and PXR source SMILES do not give the same canonical isomeric structure (2 expected in the earlier analysis). Counts from the earlier read-only analysis: 449 base, 213 after the first two removals, 209 after removing bridges, about 207 after the SMILES rule. The exact final count is fixed when the file is built.
2. **SMILES rule.** The input SMILES is the CYP screening-file string. The PXR comparison string is the released `TRAIN.csv` SMILES for PXR primary-role molecules and the single-concentration SMILES for aux-only molecules.
3. **Identifier.** `input_id` is `OCNT_ID` (equal to the CYP `Molecule_Name`). An explicit mapping file lists `OCNT_ID`, CYP `Molecule_Name`, PXR `row_id` and both SMILES strings. Any later join still requires review of that mapping.
4. **Writing authorization.** Writing a new read-only input-building script and its tests is authorized. The named project-data reads are: the screening file; `adjudication.tsv` and `cluster_adjudication.tsv` (read from `actfound_screen_loader_20261117.tar.gz` with member hashes checked); `pxr/artifacts/pxr002_aux/pxr002_eligibility.csv`; the PXR single-concentration file; and the PXR `TRAIN.csv`. Only measurement-presence flags, identities, tiers or roles and SMILES strings are used; no label values are used. The script writes only to a new directory.
5. **Carried count.** The selected set will contain PXR aux-only molecules whose group touches official-test structures. The builder reports their count; excluding them is not part of this decision.

### Not decided by this amendment

The review trigger, thresholds, the PXR hit definition and any join of predictions to measurements. An explicit decision entry is required for each.

### Not authorized

- running the input builder, any transfer, or any run of `screen_predict.py` (the first real inference run), all of which are run by the project owner under separate authorization;
- any use of label values, internal-test, challenge-blinded or holdout-role molecules, or any other protected material;
- exclusion of PXR aux-only molecules whose group touches official-test structures;
- any change to D025 items 1-6 or to Amendments 1 and 2.

# D026 — Descriptive Evaluation of Existing Screen-Response Predictions on the Selected 208-Molecule Set

**Decision date:** 2026-11-25

**Status:** Approved as an evaluation scope. **This record authorizes planning and command preparation only. It authorizes no execution by the assistant; every command is run by the project owner.**

## Decision and scope

Context: D025 and its Amendments 1-3 (`notes/Decisions.md`); the first real screen-prediction run and the builder report recorded in `notes/Tripwire_CYP_010.md` section 11 and `notes/Tripwire_CYP_010_supporting.md`.

1. **Unchanged inputs and predictions.** The 208-row input and any existing predictions stay unchanged.
2. **Evaluation set.** The 11 PXR aux-only molecules whose group touches official-test structures (eligibility reason `aux_only_group_contains_test_structure`) are excluded from the primary descriptive evaluation, leaving 197 molecules: 160 PXR primary-validation and 37 aux-only. The two PXR strata are reported separately. The 11 excluded molecules stay identifiable in the mapping file and are not scored separately. Protected CYP tiers, PXR holdout-role molecules and bridging molecules are not reintroduced.
3. **Existing predictions.** Existing predictions are used. No inference is rerun merely to select the 197. If predictions are missing, that is identified together with the required existing-script step.
4. **Crosswalk.** The CYP/PXR crosswalk is verified from the builder's existing mapping file. `input_id`, `Molecule_Name` and `row_id` are not assumed interchangeable. Row coverage, duplicates and recorded structure matches are checked, and the actual CYP-tier by PXR-role counts after exclusions are reported.
5. **Metrics (proposed).** Native-unit MAE and Spearman for each of the four CYP screen outputs and for the PXR 8.25 uM three-seed mean, with available-label counts per output and PXR stratum, and a constant-prediction MAE baseline from existing training-only statistics, with source and definition stated. The baseline is not derived from the evaluation labels, and missing training statistics are not invented. A constant baseline has no meaningful Spearman.
6. **Interpretation limits.** This evaluates existing screen-response predictions on this selected set only. It is not challenge performance, not validation of the full potency-plus-screen report, and not evidence of confirmed PXR-specific activity. No review thresholds are chosen or tuned from these results. No new fit, classifier, hit-definition decision, or repeated loader or location check is part of this record. Missing labels, statistics or mappings are flagged and never reconstructed.

## Not decided

- the review trigger and thresholds;
- the PXR hit definition;
- the explicit CYP/PXR join for the potency report;
- any baseline statistic that is not already recorded.

An explicit decision entry is required for each.

## Relation to existing records

D025 and its Amendments 1-3 are referenced and unchanged. The input-builder restrictions of D025 Amendment 3 item 4 (no label values in the builder) are unchanged; the use of labels in the evaluation defined here is a separate, descriptive step with its own scope.

## Not authorized

- any execution by the assistant;
- any expansion of the analysis beyond items 1-6;
- any threshold selection;
- any use of protected CYP tiers, PXR holdout-role molecules or the 11 excluded molecules in scoring;
- any change to D025 or its amendments.

## Governing principle

Existing predictions are evaluated descriptively on a fixed, protected-material-free set, with every missing input flagged and none reconstructed, and with no interpretation beyond the stated scope.

## Amendment 1 (2026-11-25) — Constant-prediction MAE baselines; evaluation script and tests in scope

**Status:** Approved as an evaluation-definition and writing authorization only. D026's text above is unchanged. **Execution stays with the project owner; the assistant executes nothing.**

1. **CYP baseline.** The CYP constant-prediction MAE baseline is derived from existing training-only data. For each of the four CYP screen outputs, the constant is the unweighted mean of the observed native log2fc over the screening-training partition (the 6,252 molecules with partition `train` in `preparation/split_assignments.csv`, SHA-256 `d26da9ce522653816dab0876cee082e63f7a49c7fe486e863c1d77c5c7a27544`, an existing CoreHPC artifact to be transferred and not rebuilt), using the existing screening labels. The evaluation molecules are checked to lie outside that partition, and no evaluation label enters the baseline.
2. **CYP baseline limits.** The screening model trained with inverse-standard-error weights, so an unweighted mean is a plain floor and not the MAE-optimal constant. The baseline has no meaningful Spearman.
3. **PXR baseline.** The PXR baseline stays the recorded stage-1 training-label mean at 8.25 uM, 0.301972839854651 (8,763 stage-1 training labels, monitor excluded; `pxr_stage1_pins.json` `expected.scaler_mean[0]`, pins SHA-256 `144695415cb940d52f47717d26d7eae07a4297850b7a0f838886398c58d7257d`).
4. **Plan and writing scope.** The evaluation plan is accepted with this option. Writing the evaluation script and its tests, `cyp/scripts/evaluate_screen_predictions.py` and `cyp/tests/test_evaluate_screen_predictions.py`, is in scope.
5. **Open items.** The item "any baseline statistic not already recorded" is removed from D026's open list. The review trigger and thresholds, the PXR hit definition and the explicit CYP/PXR join for the potency report remain undecided; an explicit decision entry is required for each.
6. **Unreconciled.** The relation between the D025 Amendment 3 bullet on label values (the builder) and the label use in this evaluation is not explicitly reconciled. It stays as stated in D026 "Relation to existing records" (a separate descriptive step) and is noted as unreconciled.

### Not authorized

- any execution by the assistant;
- any expansion of the analysis beyond D026 items 1-6 and this amendment;
- any baseline derived from evaluation labels or from a rebuilt split;
- any change to D025, its amendments or the D026 text above.

## Amendment 2 (2026-11-25) — Baseline wording superseded; CYP-tier-split diagnostic in scope

**Status:** Approved as a wording supersession and a scope for a diagnostic script and its test only. D026's text and Amendment 1 above are unchanged except as stated in item 1. **Execution stays with the project owner; the assistant executes nothing.**

1. **Wording.** The phrase "plain floor" in Amendment 1 item 2, and the matching phrase in `notes/Tripwire_CYP_010.md` section 11 and in the docstring of `cyp/scripts/evaluate_screen_predictions.py`, is superseded by "a training-only reference constant, not the MAE-optimal constant, and not a bound on achievable error". The evaluation-script docstring is not edited; the evaluated script's hash stays as recorded.
2. **CYP-tier-split diagnostic.** A diagnostic from existing saved rows is in scope. For each CYP output and each CYP tier (train, validation; `cyp_tiers` has one value per molecule) it reports n, MAE, Spearman, the existing baseline constant, that constant's MAE within the tier, the model/baseline MAE ratio, and the signed mean residual (prediction minus label), which is an aggregate offset only and does not separate bias from noise. Inputs are `evaluation_rows.csv` (SHA-256 `919f86799938dbe8d58491b355db8e2936e1a57bdcaca40b1431e68811c7945a`) and `evaluation_metrics.csv` (SHA-256 `27b00b3a925212b25a8fb07fb740c535acc909ef9b1b15aeadd510f5d2960156`) only. Writing `cyp/scripts/evaluate_screen_cyp_tier_split.py` and `cyp/tests/test_evaluate_screen_cyp_tier_split.py` is in scope. The approved A/B design is unchanged.

### Not authorized

- any execution by the assistant;
- any new training or inference, median baseline, bootstrap or threshold;
- any input beyond the two files named in item 2;
- any other change to D026 or Amendment 1.

# D027 — Descriptive Screen-Response Reporting Scope (CYP and PXR)

**Decision date:** 2026-11-26

**Status:** Approved as a reporting scope for the screen-response report version now being prepared. **This record authorizes no code writing, edit, inference, run, SLURM submission or protected-data use, and no trigger, review flag or threshold.**

## Decision and scope

Context: D025 and its Amendments 1-3, D026 and its Amendments 1-2, and `notes/Tripwire_CYP_010.md` section 11.

1. **Reported values.** The report shows the four native-unit CYP screen log2fc predictions from the r1 screening checkpoint `epoch_016`, and the PXR 8.25 uM log2fc values of the three stage-1 seeds together with their mean (mean3). There is no separate spread column. Seed differences may be described only as model disagreement, not as a warning, a confidence interval or an out-of-domain flag.
2. **Placement.** These values are placed beside the five unchanged potency outputs. Screen and potency predictions are not blended into a combined score.
3. **No trigger.** This version has no automatic trigger, review flag, top-fraction queue or native-unit cutoff, and makes no claim of confirmed PXR-specific activity.
4. **Supported evidence and its limits.** D026 supports descriptive error and ranking performance on the selected 197 molecules. They were excluded from training and selection of both screen heads; pretrained-encoder overlap is unchecked. This does not validate the combined report or any trigger. The CYP train and validation tiers of those molecules refer to the potency models, not to screen-head membership; this supersedes, to that extent, the earlier tier-split concern recorded in `notes/Tripwire_CYP_010.md` section 11.

## Not decided

- the review trigger and thresholds, and the PXR hit definition;
- the explicit CYP/PXR join for the potency report;
- a training-only median baseline or confidence intervals;
- the D025 Amendment 3 / D026 label-use reconciliation (carried unanswered).

An explicit decision entry is required for each.

## Relation to existing records

D025, D026 and their amendments are referenced and unchanged. The approved A/B penalty experiments (D024) are unchanged.

## Not authorized

- any automatic trigger, review flag, top-fraction queue, native-unit cutoff or hit or specific-activity label;
- any combined or blended score of screen and potency predictions;
- any interpretation of seed differences as a warning, confidence interval or out-of-domain flag;
- any claim that D026 validates the combined report or any trigger;
- any code writing, edit, inference, run or SLURM submission under this record.

## Governing principle

Screen-response predictions are reported descriptively and unblended beside the unchanged potency outputs, with no decision rule attached.

# D028 — CYP Potency Values for the Screen-Response Report: Updated-T121 150-Member Ensemble Mean

**Decision date:** 2026-11-26

**Status:** Approved as a report-input scope for the CYP potency columns of the screen-response report only, and as a writing authorization for the files named below. **This record authorizes no training, inference run, transfer, SLURM submission or execution by the assistant.**

## Decision and scope

Context: D007 and D008 (post-deadline blind-inference ensemble rule), D018 Amendment 6, D024, D027, and `notes/Tripwire_CYP_011.md`.

1. **Pool.** The updated-T121 pool of 150 checkpoints (array job 3105880; cell root `/scratch/user/mhuang8/tripwire_staging/t121_production_chain_20261117_cells_run/trials/trial_121/cells`) is reused without training.
2. **CYP potency value.** The CYP potency value per enzyme is the equal-weight arithmetic mean over all 150 members on the original pIC50 scale. All 150 members are required; no member is substituted, excluded or reweighted. A member failing its hash or identity check stops the run. The member standard deviation (ddof=1) is descriptive and is not a report column.
3. **Extension of the D007 rule.** This applies the D007 post-deadline blind-inference ensemble rule (equal-weight mean of exactly 150 members) to the updated-T121 pool as an explicit extension. That rule's own text covers only the frozen D007-T121 checkpoints. This is a report-input choice. It selects no final challenger, does not make the comparison final, and does not alter D007 or D008.
4. **PXR potency columns.** The PXR potency columns follow D018 Amendment 6 (five-seed multitask mean; auxiliary-off mean secondary) and D027. No new PXR decision is made.
5. **Labelling.** The 208 input molecules are CYP train/validation-tier molecules, so most CYP members trained on each of them. The CYP values are deployment predictions of this pool, not held-out predictions, and the report labels them so.
6. **Writing scope (approval status).** Implementation of the following new files is approved, these files only: `cyp/scripts/t121_potency_predict.py`, `pxr/scripts/pxr002_predict_frame.py`, `cyp/scripts/build_screen_report.py`, a test file for each, and a PXR input-artifact builder. Inference jobs, transfers and SLURM submissions remain separately unapproved. Per-unit timing and extrapolated total against requested wall time are required before any submission.

## Not decided

- the executor-source and dataset/split hash-check lookup on CoreHPC (an open lookup, not a decision);
- the review trigger and thresholds, the PXR hit definition and the explicit CYP/PXR join for the report (an explicit decision entry is required for each).

## Relation to existing records

D007, D008, D018 and its amendments, D024, D025, D026 and D027 are referenced and unchanged. No existing frozen artifact is altered.

## Not authorized

- any training, inference run, transfer, SLURM submission or execution by the assistant;
- any substitution, exclusion or reweighting of ensemble members, or any run with fewer than 150 verified members;
- any member standard deviation column in the report;
- any claim that the CYP values are held-out predictions, or that this selects a final challenger or makes a comparison final;
- any change to D007, D008 or D018.

## Governing principle

The CYP potency columns are the unmodified equal-weight mean of the full verified 150-member pool, labelled as deployment predictions.

# D029 — Two-Sided and Huber Screening-Penalty Arms versus Unchanged Updated T121 (CYP)

**Decision date:** 2026-11-26

**Status:** Approved as design and evaluation definitions, and as the record of the writing approval for the penalty code, configs and tests (writing already done in Session 011). **This record authorizes no training, inference, transfer, benchmarking, GPU job, SLURM submission or commit, and no execution by the assistant.**

## Decision and scope

Context: in Session 010 (D024) the response-rank arm improved mean macro ST-RAE but failed the full adoption rule, so unchanged updated T121 remains selected. Design source: `notes/Handoffs/Tripwire_CYP_010_Handoff_20261126.md` section 3.1.

1. **Arms.** Two separate exploratory arms against unchanged updated T121: A (`twosided`) and B (`huber`).
2. **Common settings.** Both arms use the existing D024 response-rank screening weights and lambda = 1. Base loss, masks, task and uncertainty weighting, observed-cell denominator, splits, scaling and missing-screen handling are preserved. CI-width weights are not applied to the extra term again. Predictions and bounds use the existing training-fold target scaler.
3. **Arm A, two-sided squared confidence-band penalty.** `P_A = sum w_i [max(yhat_i - U_i, 0)^2 + max(L_i - yhat_i, 0)^2] / N_obs`. Only the existing saved lower bounds are used; missing or incompatible bounds stop A, and bounds are not reconstructed. Purpose: to add upward correction below the lower bound while leaving predictions inside the band unpenalized.
4. **Arm B, robust one-sided upper penalty.** `e_i = max(yhat_i - U_i, 0)`; `P_B = sum w_i H_delta(e_i) / N_obs`; `H_delta(e) = e^2` for `e <= delta`, else `2*delta*e - delta^2` (2 x ordinary PyTorch Huber, preserving the squared penalty below delta). delta is set per enzyme per training fold to the median standardized CI half-width `(U - L)/2` over observed training cells. There is no sweep. A missing, non-finite or zero delta stops that branch and is reported; there is no floor and no silent disabling.
5. **Implementation readings** (introduced as proposals during implementation; the implementation is approved without change to them). An incompatible bound is lower >= upper on any observed training cell, matching the base loss's rejection of zero or negative widths. Any non-finite bound on an observed cell stops B even if the median would be finite. A bound or delta stop affects only the arm concerned. The D024 logged switch-off for degenerate screening weights is retained and is separate from these stops.
6. **Scope.** All 150 matched r1 cells and all three downstream seeds, using the saved unchanged baseline artifacts. There are no new baseline fits.
7. **Evaluation and adoption.** Evaluation is development-only, with primary metric macro ST-RAE and the fixed tail cohorts `analysis/cyp_010_tail_cohorts_20261124.json` (SHA-256 `cc336d4ab3de85a5c8da0ccfd2408b43a27e02c7b5ea2ee41b407388c0d73e7e`). An arm passes only if all four of the following hold relative to unchanged updated T121: (a) lower mean macro ST-RAE; (b) no worse mean in any enzyme x seed comparison (equality passes); (c) lower over-tail MAE for every enzyme; (d) no higher under-tail MAE for any enzyme. If both arms pass, the arm with the lower macro ST-RAE wins; an exact tie goes to `twosided`. If neither passes, unchanged updated T121 stays. Any r2/r3 confirmation requires separate approval.

## Not decided

- the timing method and wall-time sizing before any submission (the D024 sizing from past batch timings was a one-off deviation, not a standing permission). The existing requirement stands: before submission, measured per-unit timing and the extrapolated total against the requested wall time are required, with no SLURM benchmarking;
- the r2/r3 confirmation stage;
- keeping the D024 Amendment 3 CYP3A4 coverage split: the aggregator retains it (descriptive, not an adoption clause); keeping it has been proposed and not explicitly answered.

## Relation to existing records

D024 and its amendments are referenced and unchanged. D027 and D028 are unrelated and unchanged. The penalty files were written under provisional `d027` and then `d028` names before the number D029 was assigned.

## Not authorized

- any training, inference, transfer, benchmarking through SLURM, GPU job, SLURM submission, commit or execution by the assistant;
- any lambda or delta sweep;
- any new baseline fit;
- any use of protected data;
- any change to D024 or other existing records or frozen artifacts.

## Governing principle

The two arms differ from unchanged updated T121 only in the extra penalty term, computed from training-fold information.

## Amendment 1 (2026-11-26) — Wall-time sizing for the D029 comparison (one-off deviation)

**Status:** Approved as a sizing decision only. **This amendment authorizes no transfer, training, inference, GPU job, SLURM submission or commit.** D029's text above is unchanged. This amendment closes the D029 "Not decided" item on the timing method and wall-time sizing.

1. **Runtime sizing (one-off deviation).** The measured-interactive-runtime rule is deviated from once, for the D029 comparison only: wall time is sized from the past D024 batch timings, cell 0 of each D029 arm is run first (its timing, used to confirm the sizing, is a form of batch timing), and the existing 12 h (43200 s) per-cell request is retained. This is not a standing permission.
2. **Sizing basis.** CoreHPC `sacct` summary of D024 jobs 3254977, 3254978, 3255867 and 3255868, all COMPLETED. For cells 1-149, `q3` took 85-170 s per cell (total 17392 s) and `rank` took 86-163 s per cell (total 17140 s). Cell 0 took 137 s (`q3`) and 120 s (`rank`).
3. **Extrapolation.** About 4.8-4.9 GPU-hours per 150-cell D029 arm and about 9.7 GPU-hours for both arms; at 170 s for every cell, 7.1 GPU-hours per arm. The 12 h per-cell request is about 254 times the longest observed cell.

### Limitations

The timings are from the D024 one-sided squared penalty. The added compute of the D029 terms is not measured.

## Amendment 2 (2026-11-26) — Execution scope for the D029 comparison

**Status:** Approved as an execution scope for the D029 comparison only. **Execution stays with the project owner; the assistant executes nothing. This amendment authorizes no r2/r3 confirmation stage and no commit.** The text of D029 and Amendment 1 is unchanged. This amendment closes, to the extent of item 1, the earlier bar on training, inference and SLURM submission in D029 and Amendment 1.

1. **Approved execution.** For both D029 arms: cells 1-149 of each arm; then validation-only inference from each cell's best checkpoint with the existing inference script (cells 0-149); then aggregation under the D029 evaluation config and adoption rule.
2. **Condition (met).** Cell 0 of both arms passed the integrity check.
3. **Cell 0.** Cell 0 of each arm is already submitted under the Amendment 1 sizing. That submission settles the question of approval for cell 0.
4. **Failed cells.** A rerun of a failed cell requires separate adjudication. The existing rule applies: a failed cell needs human adjudication, never a blind retry.

### Not authorized

- the r2/r3 confirmation stage;
- any commit;
- execution by the assistant;
- any use of protected data;
- any rerun of a failed cell without separate adjudication;
- any change to arm definitions, lambda, delta, tail cohorts or the adoption rule.

# D030 — Label-Rank Mirrored Band Penalty versus Unchanged Updated T121 (CYP, exploratory)

**Decision date:** 2026-11-26

**Status:** Approved as design and evaluation definitions, and as the record of the approval to implement (code, configs and tests applied to the checkout in Session 011). **This record authorizes no training, inference, transfer, benchmarking, GPU job, SLURM submission or commit, and no execution by the assistant.**

## Decision and scope

Context: under D029 neither the two-sided nor the Huber arm passed the four adoption clauses, so unchanged updated T121 stays selected. The design reasons are the following; they are not independent evidence, because the partitions have already been inspected. D029 had no upward term with meaningful weight on strong screen responders. Measured labels exist wherever the penalty applies. In the D029 development diagnostics, arm A lowered predictions in the highest-measured fifth by 0.067 (CYP1A2) and 0.074 (CYP2D6). Overlap of the fixed tails with label extremes is not used as support, because the tails are selected on signed error, which contains the measured value.

1. **Arm.** One arm, `mirrored`.
2. **Loss.** For each training batch `B`: `total = L_base + lambda * (1/N_B) * sum over observed (i,k) in B of [ a_ik * max(yhat_ik - U_ik, 0)^2 + b_ik * max(L_ik - yhat_ik, 0)^2 ]`. `L_base` is unchanged; `yhat` is the standardized training prediction; CI-width weights are not applied to the penalty.
3. **Bounds and scaling.** As in D029: `<task>_conf_low` and `<task>_conf_high` come from the D007-routed training-fold dataframe and are standardized as `(bound - mean_k)/scale_k` with that fold's training target scaler. A missing, non-finite or `lower >= upper` bound on any observed cell stops the arm.
4. **Mask and denominator.** As in D029: a cell is observed when its training target is finite; `N_B` is the number of observed cells in the batch across all four enzymes (the base loss count).
5. **Weights.** Weights are set per repetition, fold and enzyme and are shared by seeds. The ranked set is every labelled training-fold molecule, which is exactly the observed cells. `r = (average ascending rank of measured pIC50 - 1)/(n - 1)`, `a = 2(1 - r)` and `b = 2r`. An enzyme-fold with all-equal labels stays active with `r = 0.5` and `a = b = 1`. For `n = 1`, `a = b = 0` and the cell still counts in `N_B`; for `n = 0` there are no cells; both cases are logged. There is no other eligibility mask. `a + b = 2` holds on every observed cell of an active enzyme-fold. Mean `a` = mean `b` = 1 holds over the whole ranked set of a fold and enzyme, not per batch. Chemprop's existing drop of one training sample per epoch, when the training size leaves a remainder of 1 over the batch size, is unchanged.
6. **Screening.** Screening values are removed from the penalty weights: the penalty reads no screening file, identity table or SMILES comparison. The r1 screening checkpoint (`epoch_016`, selected record SHA-256 `4da7a07d...`, checkpoint `96b75ceb...`), its weight transfer and the screening-stage inputs are retained. The D024 join's protected-tier check is removed with the join; D007 routing still raises on a protected-test molecule, and the penalty adds no molecule beyond the base loss.
7. **Lambda.** lambda = 1, with no sweep and no per-enzyme values.
8. **Scope.** 150 matched cells, three downstream seeds and the saved unchanged baseline; there are no baseline fits.
9. **Evaluation and adoption.** The four D029 adoption clauses apply, with the fixed tail cohorts `analysis/cyp_010_tail_cohorts_20261124.json` (SHA-256 `cc336d4ab3de85a5c8da0ccfd2408b43a27e02c7b5ea2ee41b407388c0d73e7e`). The cohorts are defined per enzyme as the top and bottom `max(1, round(0.10 n))` molecules by the unchanged arm's mean signed error (predicted - measured) over its 15 predictions, with ties broken by name; tail comparisons are baseline-conditioned. CYP3A4 coverage is reported descriptively. A pass is provisional, and r2/r3 requires separate approval; otherwise unchanged updated T121 stays. Evaluation is development-only, and any improvement is exploratory because the design follows inspected validation results.
10. **Logging.** The base and penalty loss components are logged, with the upper and lower penalty sums and active counts per enzyme and epoch.
11. **Stopping rule.** One configuration is run once. Nothing is changed after held-out scores are seen. A failed cell 0 integrity check stops the run before cells 1-149. Failed cells require a decision. The experiment ends at aggregation. A failure closes this configuration, not further work.
12. **Source version.** The implementation is built on D029 as packaged: archive SHA-256 `ef84a8022b8d597cf38d137c2bcd198fb44b2e1774acdc1ea66da319a58051ce`, penalty module `b6d72307fab389af6cbc9819b2b384998c588373553797380fd2fb9f6f9b0c34` and aggregator `e7b712f5...f44d`, uncommitted on top of commit `6a33d7c`. The equivalence tests read the module from the untracked D029 package folder, which must be preserved.

## Not decided

- the timing arrangement. Proposed, not approved: a one-off sizing from past batch timings, cell 0 run first, and 12 h per cell. The existing requirement stands: measured per-unit timing and the extrapolated total against the requested wall time are required, with no SLURM benchmarking;
- the r2/r3 confirmation stage;
- any commit.

## Relation to existing records

D024, D029 and their amendments are referenced and unchanged. Nothing is superseded.

## Not authorized

- any training, inference, transfer, benchmarking through SLURM, GPU job, SLURM submission, commit or execution by the assistant;
- any lambda sweep;
- any additional arm;
- any new baseline fit;
- any use of protected data;
- any change to existing records or frozen artifacts.

## Governing principle

The arm differs from unchanged updated T121 only in the extra penalty term, computed from training-fold information.

## Amendment 1 (2026-11-27) — Wall-time sizing (one-off deviation) and execution scope

**Status:** Approved as a sizing decision and an execution scope for the D030 run only. **Execution is run by the project owner; the assistant executes nothing. This amendment authorizes no r2/r3 confirmation stage and no commit.** D030's text above is unchanged. This amendment lifts, for the items in item 4 only, D030's bar on transfer, training, inference, GPU jobs and SLURM submission, and closes the D030 "Not decided" item on the timing arrangement.

1. **Runtime sizing (one-off deviation).** The measured-interactive-runtime rule is deviated from once, for the D030 run only: wall time is sized from past batch timings, cell 0 is run first, and the 12 h (43200 s) per-cell request is retained. This is not a standing permission.
2. **Sizing basis.** D024 cells took 85-170 s each (149-cell totals 17392 s and 17140 s). D029 cell 0 took 128 s and 123 s. D029 validation inference (`twosided`) took 00:04:32.
3. **Extrapolation.** About 4.8-5.3 GPU-hours for 150 cells at 116-125 s per cell, and 7.1 GPU-hours at 170 s per cell. The 12 h per-cell request is about 254 times the longest observed cell. Inference is about 4.5 minutes against a 30-minute limit.
4. **Approved execution.** Transfer; package verification and load check; input-file check; cell planning; cell 0; cells 1-149; validation-only inference (cells 0-149); and aggregation under the D030 evaluation config.
5. **Condition.** Cells 1-149 run only if cell 0 passes its integrity check. Cell 0 scores are not considered.
6. **Package covered.** `t121_d030_package_20261126.tar.gz`, SHA-256 `1b2cc7e97f803ca757873ce64f46fd0b3285d1e5ae7ddfc02179d80659b7b062`.

### Limitations

D029 per-cell times for cells 1-149 were not supplied, and the added compute of the D030 penalty is not measured.

### Not authorized

- the r2/r3 confirmation stage;
- any commit;
- execution by the assistant;
- any use of protected data;
- any rerun of a failed cell without separate adjudication;
- any change to the arm, lambda, weights, tails or adoption rule.

# D031 — GUI Per-Drug Report: CYP3A4 Exposure/Potency Scenario and PXR Reporter-Hit Rule (GUI demo only)

**Decision date:** 2026-11-28

**Status:** Approved as a reporting rule for the GUI per-drug report only, and recorded as implemented in the GUI (`gui_backend/`, `gui/index.html`). **This record authorizes no model change, retraining, checkpoint or threshold change, and no use of the rule outside the GUI.**

## Decision and scope

Context: D025, D026, D027, D028 and `notes/Tripwire_GUI_001.md`. The report gives one compact result per panel drug with two separately named arms.

1. **Arm 1, CYP3A4 inhibition.** Predicted IC50 (uM) = 10^(6 - pIC50), from the saved model output. Where a sourced exposure regimen exists, an "Exploratory exposure/potency scenario" is reported as unbound Cmax / predicted IC50 and compared with the reference ratio 0.02. The comparison reads below, at or above, or straddles; equality counts as at or above. The stated assumption is that assay IC50 approximates unbound Ki. The scenario is not a clinical risk rating.
2. **Regimen rows.** Each sourced regimen is a separate labelled row; no regimen is chosen silently, including the highest dose. Formulation, population, parent-only scope and row-level qualifications stay with their own row (paroxetine: fraction unbound measured at 100 and 400 ng/mL, not at Cmax; itraconazole: parent only, hydroxy-itraconazole excluded, population not stated; ritonavir: 2008 draft prescribing-information capsule/solution regimen in patients, not the current label). A drug without usable inputs shows "Exposure scenario unavailable."
3. **Arm 2, PXR reporter activation.** Predicted reporter EC50 (uM) = 10^(6 - pEC50). The fixed rule applies to the existing three-seed mean log2fc at 8.25 uM: a value strictly greater than 1 reads "Predicted PXR reporter hit"; otherwise the report reads "Hit not detected; activity not excluded". A missing or non-finite value is reported as unavailable, not as a negative.
4. **Data source.** Values are served from the saved panel run `analysis/gui_panel_predictions_20261128/run/panel_predictions.csv` (SHA-256 `80f56ee1e6195448803424173bddf03c651470082cf2f993d56a90bd6304b62a`; 15 panel drugs, 0 failures; itraconazole is the backend equal-weight mean over four cis isomers). The GUI states that values come from a saved run, not a fresh run. Exposure inputs, copied unmodified into `gui_backend/data/panel_report_20261128/`: `scenario_inputs.csv` (SHA-256 `f8a846ecdb6dd9f2c4926c3dafcf8be749a4e847d049017931d08c76e0013aeb`; 11 rows, 5 drugs) and `panel_status.csv` (SHA-256 `713a0b8cea5d47529acd59bea4b319f376e4868000bfa76406dad16bf049f77b`; 15 rows). The inputs are hash-pinned in `gui_backend/config.py` and validated at load. The exposure values were supplied by the project owner; their source documents were not independently re-read.
5. **Coverage.** Exposure scenarios cover five of 15 drugs (fluconazole 3 rows, fluvoxamine 3, itraconazole 3, paroxetine 1, ritonavir 1). Ten drugs show "Exposure scenario unavailable." with reasons in `panel_status.csv`. The exposure panel is not complete.
6. **Evidence limits stated in the GUI.** The rule's result on the 197 saved screening compounds is TP 14, FP 4, FN 46, TN 133 (60 measured hits; measured hit = measured log2fc > 1 and measured FDR < 0.05; FDR belongs to the measured reference labels only). These are not demo-panel validation statistics, and the combined profile is not validated. The exclusion check used the shared stage-1 monitor/training assignments (by OCNT_ID and connectivity InChIKey); each seed's own run directory on CoreHPC was not checked.
7. **Saved-panel result.** Three of 15 drugs meet the PXR rule: verapamil 1.297, rifampin 1.571, ritonavir 1.479 (mean log2fc at 8.25 uM).

## Not decided

- a PXR hit definition, review trigger or threshold for any use outside the GUI report;
- the discordance flag (the earlier zero-sign discordance badge and its config block were removed from the report path and UI);
- completion of the exposure panel for the remaining ten drugs;
- identity open items recorded in `notes/Tripwire_GUI_001.md`.

An explicit decision entry is required for each.

## Relation to existing records

D027 is referenced and unchanged: its reporting scope, and its bar on a hit label or threshold, are not altered for any report other than the GUI per-drug report defined here. D028 potency values are unchanged. Nothing is superseded.

## Not authorized

- cancellation or offsetting between the two arms, a combined or clinical risk category, or a reassuring negative label;
- confidence intervals inferred from source ranges or seed spread;
- presentation of the scenario ratio as a clinical risk rating or of the saved-set counts as demo-panel validation;
- use of the PXR rule or the 0.02 reference ratio as a trigger, review flag or threshold outside the GUI report;
- any inference, training, checkpoint, threshold or artwork change under this record.

## Governing principle

The GUI reports each drug's CYP3A4 exposure/potency scenario and PXR reporter-hit rule as two separate, exploratory, unblended statements from saved model outputs, with unavailable inputs shown as unavailable and no claim of clinical risk.

# D032 — GUI Predicted Interaction Profile: PXR Induction Rule at or above 1 (Supersedes D027 Hit Rule)

**Decision date:** 2026-11-29

**Status:** Approved as the induction rule of the GUI "Predicted interaction profile" only. D027 is superseded. **This record authorizes no model change, retraining, inference, checkpoint or threshold change, and no use of the rule outside the GUI.**

## Decision and scope

Context: D027, D031, `notes/Tripwire_GUI_001.md` and `notes/Handoffs/Tripwire_GUI_001_Handoff_20261129.md`.

1. **Induction rule.** In the GUI "Predicted interaction profile", a drug is classed as inducing when `PXR_screen_log2fc_mean3` is at or above 1 (the FDA 2-fold line), evaluated per drug at the fixed 8.25 uM scenario. Equality counts as inducing.
2. **Supersession.** This rule supersedes the strictly-greater-than-1 PXR hit rule of D027. D027 is superseded.
3. **Value source.** The saved panel run `analysis/gui_panel_predictions_20261128/run/panel_predictions.csv` (SHA-256 `80f56ee1e6195448803424173bddf03c651470082cf2f993d56a90bd6304b62a`).

## Not decided

- whether D031 is superseded: decided in D033 (D031 superseded); `notes/Tripwire_GUI_001.md` Section 13 describes the earlier report layout and is not updated (see D033);
- any other item of the new profile direction beyond the induction rule stated in item 1.

An explicit decision entry is required for each.

## Not authorized

- use of the at-or-above-1 rule as a trigger, review flag or threshold outside the GUI report;
- any inference, training, checkpoint, threshold or artwork change under this record.

## Governing principle

The GUI induction rule is the FDA 2-fold line applied inclusively to the saved three-seed mean screen log2fc at 8.25 uM, and replaces the earlier strict rule for the GUI profile only.

# D033 — GUI Per-Drug Report Card: D031 Superseded by the Predicted Interaction Profile (GUI demo only)

**Decision date:** 2026-11-29

**Status:** Approved as a supersession of D031 for the GUI per-drug report only. D031 is superseded. **This record authorizes no model change, retraining, inference, checkpoint or threshold change, and no use of any rule outside the GUI.**

## Decision and scope

Context: D031, D032, D027, D028 and `notes/Tripwire_GUI_001.md`.

1. **Supersession.** The D031 per-drug report card layout, including its exposure-regimen-based CYP statement, is superseded by the "Predicted interaction profile" direction under D032.
2. **Profile.** The profile is evaluated at the fixed 8.25 uM scenario. Inhibition is evaluated per isoform (CYP3A4, CYP2C9, CYP2D6, CYP1A2): IC50 (uM) = 10^(6 - pIC50), and an isoform passes when 1 + 8.25/IC50 is at or above 1.25. Induction follows D032 (`PXR_screen_log2fc_mean3` at or above 1). The profile state is one of INHIBITOR, INDUCER, MIXED or SILENT.
3. **Card content.** The card shows PXR EC50, the four CYP IC50 values and a one-sentence profile, with a collapsed "Concentration-dependent detail" section.
4. **Implementation status.** Code edits exist in `gui_backend/panel_report.py`, `gui_backend/config.py`, `gui/index.html` and `gui_backend/tests/test_panel_report.py`. 38 tests in `gui_backend/tests` passed on 2026-11-29 (interpreter `/opt/homebrew/Caskroom/miniforge/base/envs/tripwire_cyp002/bin/python`). Three card states were viewed in the Browser pane through a temporary proxy; no screenshots are saved in the repository. The live backend on port 8765 serves the earlier report until restarted. Nothing is committed.

## Not decided

Nothing within this record's scope remains undecided. The one item listed when this record was first written, updating `notes/Tripwire_GUI_001.md` Section 13, is decided: it is not updated. Section 13 of the session 1 log stays as the historical record of session 1, and the new card layout belongs to session 2 and is recorded in `notes/Tripwire_GUI_002.md`, D032 and D033. This decision covers only the question of updating Section 13.

## Relation to existing records

D031 and D027 are not edited; their text is retained as the historical record. D031 is superseded by this entry; D027's hit rule is superseded by D032. D028 potency values are unchanged.

## Not authorized

- use of the inhibition ratio threshold 1.25, the induction rule or the profile states as a trigger, review flag, threshold or clinical risk category outside the GUI report;
- any inference, training, checkpoint, threshold or artwork change under this record;
- any claim that the profile is validated.

## Governing principle

The GUI per-drug report presents one predicted interaction profile at a fixed 8.25 uM scenario from saved model outputs, replacing the D031 exposure-regimen layout for the GUI only.

# D034 — GUI Redesign: Title Card, Real Model Loading, Top Bar and Caveat Removal, Pill-Bottle Redraw (GUI demo only)

**Decision date:** 2026-11-29

**Status:** Approved as a plan for the GUI demo only. Implemented in the GUI and its backend and unit-tested; a real model load through `POST /api/load` has not been run. **This record authorizes no model change, retraining, inference, checkpoint or threshold change, and no change to the D033 claim boundary.**

## Decision and scope

Context: D031, D032, D033 and `notes/Tripwire_GUI_002.md`.

1. **Top bar.** The top bar (title, LIVE badge, health text) is removed.
2. **Opening title card.** The GUI opens on a title card reading "TRIPWIRE: A Drug-Drug-Interaction Liability Flagger", with a button that loads the models and a loading bar. On completion the GUI proceeds to the medicine cabinet, headed "Medicine Cabinet: Select Drugs of Interest".
3. **Real loading.** The load button starts loading. A `POST /api/load` endpoint is added; workers no longer start automatically at server start; health reports `not_started` until the button is used. The loading bar is derived from the CYP member count (n/150) together with the PXR and screen groups becoming ready.
4. **Open results button.** The "Open results" button is removed; the liver remains clickable.
5. **On-screen caveat.** The on-screen text "Research predictions, not a clinical risk rating." is removed. The collapsed detail section retains the non-clinical note, and the D033 claim boundary is unchanged.
6. **Pill bottles.** The pill bottles are redrawn at the scene's pixel scale (one bottle pixel equals one scene pixel), implemented as 24x34 pixel vials, to match the x-ray figure art style.

## Unchanged

Models, inference, thresholds and the cabinet frame art.

## Not authorized

- any model, inference, checkpoint, threshold or cabinet-frame-art change under this record;
- any claim that the profile is validated, or any use of the GUI outputs as a clinical risk rating;
- any use outside the GUI demo.

## Governing principle

The GUI demo opens on a title card and loads the real models on demand, with presentation changes only and the D033 claim boundary unchanged.

# D035 — GUI Predicted Interaction Profile: Two-Sentence Detailed Profile Text (GUI demo only)

**Decision date:** 2026-11-29

**Status:** Approved for the GUI per-drug card only. Implementation in `gui_backend/panel_report.py` and its tests is in progress; nothing is recorded as tested under this record. **This record authorizes no model change, retraining, inference, checkpoint or threshold change, and no change to the D033 claim boundary.**

## Decision and scope

Context: D031, D032, D033, D034 and `notes/Tripwire_GUI_002.md`.

1. **Profile text length.** The per-drug "Predicted interaction profile" text on the GUI card is more detailed and may be up to two sentences. This changes item 3 of D033 (one-sentence profile) for the GUI card going forward. D033 text is not edited.
2. **Approved forms.** Isoforms are listed in panel order. "Most strongly" names the passing isoform with the lowest IC50 (highest ratio) and is omitted when only one isoform passes. The micro sign is used in the GUI text.
   - INHIBITOR, two or more isoforms pass: "Predicted to inhibit [isoforms] at the 8.25 µM screening concentration, most strongly [isoform]. No PXR activation predicted, so no induction expected."
   - INHIBITOR, one isoform passes: "Predicted to inhibit [isoform] at the 8.25 µM screening concentration. No PXR activation predicted, so no induction expected."
   - SILENT: "No CYP inhibition or PXR activation predicted at the 8.25 µM screening concentration, so no interaction is expected through these pathways."
   - INDUCER: "Predicted to activate PXR (induction potential) at the 8.25 µM screening concentration. No CYP inhibition predicted, so no inhibition expected."
   - MIXED: "Opposing effects. Predicted to inhibit [isoforms] at the 8.25 µM screening concentration, most strongly [isoform], and to activate PXR (induction potential)." The phrase "most strongly [isoform]" is omitted when one isoform passes.
3. **Unchanged.** The collapsed "Concentration-dependent detail" section and its non-clinical note.

## Limitations

The wording is stronger than the earlier "none predicted" wording. The PXR rule's saved-set sensitivity was 14 of 60 measured hits (D031 record and `PXR_RULE_EVIDENCE` counts), so a negative PXR prediction is not reassuring.

## Not authorized

- use of the profile text, states or rules as a trigger, review flag, threshold or clinical risk category outside the GUI report;
- any claim that the profile is validated;
- any inference, training, checkpoint or threshold change under this record;
- any edit to D033 or D034 text under this record.

## Governing principle

The GUI card profile text states, in up to two sentences, the predicted inhibition and induction findings at the fixed 8.25 µM scenario from saved model outputs, with the D033 not-authorized list unchanged.

# D036 — qHTS CYP-Panel Pretraining of the Chemprop D-MPNN Encoder versus Matching Frozen Baselines (CYP, exploratory)

**Decision date:** 2026-12-07

**Status:** Approved as a plan, exploratory. No run has been launched. Nothing trains until an explicit GO decision entry is recorded. **This record authorizes no training, no SLURM submission, no scoring or tuning on the 736-compound internal test or the 750-compound challenge set, and no change to frozen baseline artifacts.**

## Decision and scope

Context: D007, D015, D021, D022 and `notes/Tripwire_CYP_008.md`.

**Hypothesis (frozen before any result).** Pretraining the Chemprop D-MPNN encoder on the public NCGC qHTS CYP inhibition panel (PubChem AIDs 410, 883, 884, 891), then fine-tuning unfrozen on the four pIC50 endpoints, changes macro ST-RAE relative to the same architecture without qHTS pretraining. The hypothesis source is a public post-challenge participant cross-validation study. The study is exploratory: there is no numeric pass/fail bar. Paired deltas are reported with cluster-bootstrap 95% confidence intervals, where the cluster is the frozen molecular `cluster_id`. Protected labels and scoring are untouched: the 736-compound internal test and the 750-compound challenge set are not scored and nothing is tuned toward them.

**Evidence base.** The development matrix only: the frozen D007 matrix of 5 clustered 10-fold repetitions over the 4,169 train+val molecules (50 folds), with 3 cell seeds 20261101, 20261102 and 20261103 (150 cells). Split manifests: `cyp/artifacts/cyp_007/split_manifests`; `FREEZE_RECORD.json` SHA-256 `9c6b292b8ca58ae83057cda157a338c0954b18b6f9253f040b0ca7344d6a2a85`.

**Seed vocabulary.** A screening seed applies to the screening stage (updated-T121 arms only). A cell seed applies to the pIC50 stage (all arms). The identifiers coincide (20261101 to 20261103).

**Arms.**

1. **updated-T121 as-is.** Frozen records r_s1 (screening seed 20261101, selected epoch 16, O150 0.6769540372619428, local `t121_valinf_full_20261118/`), r_s2 (20261102, selected epoch 31) and r_s3 (20261103, selected epoch 29) from D021 (`notes/Tripwire_CYP_008.md`); 150 cells each. No rerun.
2. **updated-T121 + qHTS pretrain.** Stage 1 is multitask qHTS pretraining of the D-MPNN encoder, with one independent stage-1 encoder per seed id s in {20261101, 20261102, 20261103}, never shared across seeds. Encoder s feeds the existing screening stage with screening seed s, which feeds that run's 150 cells (all three cell seeds). All weights are unfrozen at every stage, with fresh heads and an optimizer and scheduler restart at each stage. Pipeline order: qHTS, then existing screening, then pIC50, because the existing screening and pIC50 labels are all OpenADMET data. 450 cells, each paired cell-for-cell with the matching r_s cell.
3. **C0 as-is.** Frozen per-cell records `c0_full_matrix_v1` (CoreHPC `/scratch/user/mhuang8/tripwire-d006/d006_bundle/cyp/artifacts/cyp_007/c0_full_matrix_v1/trials/trial_001/cells/cell_*/result.json`): 150 unique (repetition, fold, cell seed) cells, 50 per seed; per-seed means 0.716788301517629, 0.7193871343675028 and 0.7181346872791637; O150 recomputed 0.7181033743880987 against recorded 0.7181033743880986 (`C0_COMPARISON.json` SHA-256 `48bd619ebd42b30b0c8862f915b7696e2156e822f48e220789b1563eb46817a8`, aggregates only); 150 `best.ckpt` present. No rerun.
4. **C0 + qHTS pretrain.** One independent stage-1 qHTS encoder per cell-seed id s; encoder s feeds the 50 cells with cell seed s (150 cells total), unfrozen fine-tune with fresh heads, paired 1:1 with the C0 cells. C0 has no screening stage.

**Rejected.** Re-scoring the frozen CYP-002 C0 checkpoints (seeds 20261001 to 20261005) on the development matrix is rejected: they were trained on the frozen 3,433-compound train split and about 82% of each development-matrix fold's held-out molecules were in their training set (leakage). Those seeds are not used.

**Data.** The four PubChem AIDs, each assay its own task and head, never mixed into the curated pIC50 labels. Structures are standardized with the frozen featurization pipeline. Deduplication drops any qHTS compound whose InChIKey connectivity block (first 14 characters) matches any compound in train+val, the 736 internal test or the 750 challenge set. Analog-cluster near-neighbors are flagged by the cluster-split method. Exact before and after counts and every overlap removed are reported. The expected scale (roughly 12-13k compounds and about 38k assay labels) is an expectation only, not a requirement.

**Evaluation.** Per-isoform and macro ST-RAE on the development matrix, paired against the matching frozen baseline (arm 2 versus arm 1, arm 4 versus arm 3).

**Standing gates.** Files read and written and sourced assertions, plus a smoke test, before any run. Per-epoch time benchmarked locally on a small development run and extrapolated against requested wall time before any SLURM submission, never benchmarked via SLURM. The real loading path proven to load the intended frozen data before any resubmit. Nothing trains until an explicit GO.

## Not authorized

- any training or SLURM submission;
- any scoring or tuning on the 736-compound internal test or the 750-compound challenge set;
- any change to frozen baseline artifacts, or to D007, D015, D021 or D022 text;
- any claim of improvement without the paired deltas and their confidence intervals;
- adding seeds after seeing results.

## Governing principle

Whether qHTS pretraining changes development-matrix macro ST-RAE is measured paired, seed-for-seed, against unchanged frozen baselines, exploratorily.

## Stage-1 qHTS recipe (approved 2026-12-07)

**Status of this part:** Approved, 2026-12-07. This part fixes the stage-1 recipe only. It is not the GO decision. The configuration `cyp/artifacts/d036_qhts/qhts_pretrain_config.json` (SHA-256 `d2e966ccaa1bd26be67adbab7d9167aa4db2145c709dcdbc25e1eaf038af14cf`) retains status `proposed_not_frozen_until_GO`. The text above this part is unchanged.

**Dataset.** `cyp/data/qhts_pretrain/prepared_v1/qhts_pretrain_v1.csv` (SHA-256 `50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce`): 12,246 compounds, 33,239 labels.

**Recipe.**

- **Task.** Four-task masked binary classification (CYP1A2, CYP2C9, CYP2D6, CYP3A4) with labels Active = 1 and Inactive = 0. The loss is masked binary cross-entropy averaged per task; missing labels are masked.
- **Architecture.** The arm's own architecture (BondMessagePassing, NormAggregation(100), BinaryClassificationFFN). Arm 2 uses the updated-T121 architecture; arm 4 uses the C0 architecture.
- **Training length and epoch selection.** 50 epochs. The selected epoch is the one with the lowest macro validation BCE; the earlier epoch wins ties.
- **Validation.** An approximately 10% cluster-held-out split using the screening-stage method (Butina threshold 0.30, split seed 20261001): 1,225 validation and 11,021 train compounds.
- **Transfer.** Encoder (message-passing) weights only. The head, optimizer and scheduler are fresh at every later stage. All weights remain trainable (unfrozen) in later stages.
- **Encoders.** One independent stage-1 encoder per seed id (20261101, 20261102, 20261103) per arm, never shared across seeds: 6 encoders in total.

**Not authorized by this part.**

- the GO decision: no training and no SLURM submission, until a separate explicit GO decision entry is recorded (an explicit decision entry is required);
- any change to the arms, evaluation, standing gates or not-authorized list of D036 above;
- any scoring or tuning on the 736-compound internal test or the 750-compound challenge set;
- any change to the recipe values above without a further explicit decision.

## Stage-1 loss form and deferred censored-regression comparison arm (decided 2026-12-07)

**Status of this part:** Decided, 2026-12-07. The text above this part is unchanged. D036 arms, evaluation, standing gates and the pending GO status are unchanged: GO is still pending and an explicit decision entry is required.

**Stage-1 loss form.** The stage-1 recipe remains masked Active/Inactive binary cross-entropy, unchanged, after a literature and tradeoff comparison against censored regression on pAC50 and a joint loss. The comparison found no direct literature on classification versus regression pretraining from qHTS for transfer to pIC50. Adjacent evidence only: DEEPCYPs (Front Pharmacol 2023; same AIDs 410, 883, 884, 891; multitask classification from scratch), Svensson et al. 2025 (Tobit censored regression, arXiv 2409.04313), SparseChem (arXiv 2203.04676; censoring mask), and Permadi et al. 2025 (J Cheminform; modest, non-significant fine-tuning gains for scarce CYPs). Masked BCE is retained because the Active/Inactive label is the least noisy label and introduces no new untested design choice. Censored regression would require a per-assay censoring cutoff not present in the prepared dataset and a potency-noise handling choice.

**Deferred comparison arm.** A stage-1 variant using censored regression on pAC50 is recorded as a separate, later comparison arm. It lies outside the four arms of D036 and is not authorized to be built or run. Its design is undecided: the per-assay censoring cutoff (to be verified from raw PubChem records), the loss form, the potency-noise handling and the pairing. A separate explicit decision entry is required before any implementation or run.

**Not authorized by this part.**

- building, implementing or running the censored-regression variant;
- any change to the Stage-1 recipe values, the four arms, evaluation, standing gates or not-authorized list of D036 above;
- the GO decision: no training and no SLURM submission until a separate explicit GO decision entry is recorded.

## Censoring cutoff form for the deferred censored-regression arm (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It settles one of the open design items of the part "Stage-1 loss form and deferred censored-regression comparison arm" and leaves the text of that part unchanged. The censored-regression arm remains outside the four arms of D036 and is not authorized to be built or run.

**Decision and scope.** For the deferred censored-regression stage-1 arm, the censoring cutoff c is defined per compound, derived from each compound's own raw PubChem qHTS records, and not as a single global cutoff. The cutoff is taken from the highest concentration with a reported value in the record's raw "Activity at ..." columns; the floor is pAC50 = 6 - log10(C_max in uM). The cutoff form applies to every compound in the stage-1 qHTS dataset (training and validation parts). It has no role at inference or in the downstream development matrix or held-out sets, because stage 1 only sets starting encoder weights.

**Basis.** The highest reported concentration varies per record, so a single global cutoff is not supported. Nominal top concentration is 57 uM (57.14 uM in AIDs 883, 884 and 891; 0.057 mM in AID 410), floor pAC50 4.243; inactive records tested to about 57 uM are 53% (AID 410), 43% (AID 883), 61% (AID 884) and 52% (AID 891), and the remainder top out at 25.6, 11.4 or 2.3 uM (floors 4.59, 4.94, 5.64). The minimum pAC50 among actives in the prepared set is 4.4 in all four isoforms (effective active threshold about 40 uM); inconclusive records are excluded from label and pAC50. Source: local raw files `cyp/data/qhts_pretrain/raw_ftp/aid_{410,883,884,891}/*.csv.gz` and the prepared dataset `cyp/data/qhts_pretrain/prepared_v1/qhts_pretrain_v1.csv`, computed in-session (no saved script).

**Open verification items (not resolved by this part).**

- Reading an empty "Activity at X uM" cell as "not tested" is supported by structural patterns (records cluster in fixed shapes, for example 7 or 15 non-empty cells) but is not confirmed against the PubChem assay descriptions or a Number-of-Points field (empty in AID 410).
- Roughly 8 to 12% of records list excluded points (1113 in AID 410, 843 in AID 883, 788 in AID 884, 495 in AID 891); their handling is undecided.

**Not authorized by this part (a separate explicit decision entry is required for each).**

- the loss form (Tobit, one-sided squared, imputed, actives-only, joint);
- potency-noise handling;
- which base or bases (updated T121, C0, or both), pairing and baselines, replicates and compute;
- building a new prepared dataset version: the frozen configuration pins dataset SHA-256 `50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce`, and a per-compound floor column requires a new artifact;
- any build or run of the arm;
- any change to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

**Proposed, not decided.** Merging several inactive records of one compound by taking the lowest floor (highest tested concentration); a fallback or drop rule for records with no concentration values; a rule for records with excluded points; a global c = 4.4 fallback.

## Loss form for the deferred censored-regression arm (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It settles the loss-form item left open in the parts "Stage-1 loss form and deferred censored-regression comparison arm" and "Censoring cutoff form for the deferred censored-regression arm", and leaves the text of both unchanged. The censored-regression arm remains outside the four arms of D036 and is not authorized to be built or run.

**Decision and scope.** For the deferred censored-regression stage-1 arm, the loss form is Tobit-style censored regression on pAC50. Compounds with a measured pAC50 (actives) contribute a Gaussian likelihood. Compounds that are inactive contribute a left-censored likelihood, the probability that the latent pAC50 falls below the per-compound cutoff c defined in the part "Censoring cutoff form for the deferred censored-regression arm". The Tobit likelihood introduces an explicit noise scale (sigma).

**Basis.** The Tobit likelihood carries an explicit noise scale. The literature comparison recorded in the part "Stage-1 loss form and deferred censored-regression comparison arm" (Svensson et al. 2025, arXiv 2409.04313; SparseChem, arXiv 2203.04676; DEEPCYPs; Permadi et al. 2025) remains the basis; no further citations are added.

**Not decided and not authorized by this part (a separate explicit decision entry is required for each).**

- how sigma is specified (fixed, learned per isoform, or per compound);
- treatment of potency noise in actives;
- treatment of inconclusive records;
- the validation criterion for epoch selection in this arm;
- which base or bases (updated T121, C0, or both), pairing and baselines, replicates and compute;
- the new prepared dataset version;
- any build or run of the arm;
- any change to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

## Design choices for the deferred censored-regression arm (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It settles the design items left open in the parts "Censoring cutoff form for the deferred censored-regression arm" and "Loss form for the deferred censored-regression arm", and leaves the text of both unchanged. The censored-regression arm remains outside the four arms of D036 and is not authorized to be built or run.

**Decision and scope.** For the deferred censored-regression (Tobit) stage-1 arm:

- **Sigma.** The Tobit noise scale is learned, one parameter per isoform (4 parameters), so that the scale can adapt for the worse-performing isoforms.
- **Potency noise in actives.** All actives are treated equally: no curve-class weighting and no dropping of actives near the 4.4 pAC50 threshold. The per-isoform sigma absorbs the noise, and equal treatment isolates the source of any gain.
- **Inconclusive records.** Excluded, as in the BCE arms, so that the comparison differs only in the loss.
- **Epoch selection.** Lowest macro validation Tobit NLL on the same Butina 0.30 cluster validation split (seed 20261001), with 50 epochs and the stage-1 recipe otherwise unchanged.
- **Bases.** Both updated T121 and C0, in stages. The C0 stage comes first (3 stage-1 encoders, 150 cells). The updated-T121 stage (3 screening replicates, 450 cells) follows after the C0 stage is reported, and its launch requires its own explicit decision.
- **Comparison.** Each new arm is paired cell by cell, on identical cells and seeds, with its matching BCE arm (arm 4 for C0, arm 2 for updated T121), which is the primary comparison because the question is loss form, and with the frozen baseline as reference.
- **Replicates.** One stage-1 run per seed for the C0 first pass. Replication is considered only if the result differs clearly from the BCE arm, and is decided at that point.
- **New prepared dataset version (v2).** Built from the same raw files, the same rows and the same split as v1, adding per-compound floor columns per isoform. v1 and its pinned SHA-256 `50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce` stay untouched. Merge rule: for a compound with several inactive records, the lowest floor is taken (the highest tested concentration). The floor is taken from the highest filled "Activity at X uM" cell, so excluded points matter only where their cell is empty. Records with no concentration values have their censored term masked (not imputed); the number of such records is counted before building.

**Basis.** The literature comparison recorded in the part "Stage-1 loss form and deferred censored-regression comparison arm" remains the basis; no further citations are added.

**Governing principle.** The comparison differs only in the loss form: same rows, split, recipe, inconclusive-record exclusion and epoch budget as the BCE arms.

**Open and not authorized by this part (a separate explicit decision entry is required for each).**

- verification of the reading of an empty "Activity at X uM" cell as not tested against the PubChem assay descriptions (recommended, not decided or done);
- building the v2 dataset, any stage-1 or cell run, and any Slurm submission; a consolidated plan with hashes and measured interactive timing must be presented and approved first;
- launch of the updated-T121 stage;
- replication of the C0 run;
- any change to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

## Phase A for the deferred censored-regression arm (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It follows the part "Design choices for the deferred censored-regression arm" and leaves its text unchanged. The censored-regression arm remains outside the four arms of D036. Only phase A below (local, no GPU) is authorized.

**Decision and scope.**

- **Phase A implementation (approved).** The consolidated implementation plan for the censored (Tobit) arm is approved for phase A, covering the stated edits and new files: (1) an extension of the qHTS dataset builder that emits prepared dataset v2 with per-compound floor columns per isoform, with v1 and its pinned SHA-256 untouched and the v1 columns byte-identical in v2; (2) a Tobit loss with a learned per-isoform sigma, and a stage-1 module with a regression head, epoch selection by macro validation Tobit NLL, and the same encoder file format as the BCE stage 1; (3) a new separate configuration file, which remains a draft until a GO and leaves the frozen v1 configuration untouched; (4) unit tests; (5) a local CPU micro-fit; (6) a package dry run outside the repository under `python -I`.
- **Standardization and loss values.** Target pAC50 values and floors are standardized per isoform with the mean and standard deviation of the train-partition actives. Sigma starts at 1 in standardized units. Loss reduction is the same pooled masked mean as the BCE arm.
- **Empty-cell reading (approved, read-only).** The reading of an empty "Activity at X uM" cell as not tested is to be verified against the PubChem assay descriptions. This closes the first open item of the preceding part as an authorization to verify; it does not decide the outcome.
- **Timing.** No separate timing job is run for this arm. The architecture and data match the BCE C0 arm, whose real stage-1 run is on record, so wall time is extrapolated locally. The existing 15-minute stage-1 cap and 30-minute cell cap are kept. This replaces, for this arm only, the requirement of a measured interactive timing and the one-off Slurm timing routine.

**Not authorized by this part (a separate explicit decision entry is required for each).**

- any GPU run or Slurm submission, including stage-1 encoders and the 150 cells, which requires a separate explicit GO after phase A evidence;
- the updated-T121 stage;
- replication of the C0 run;
- any test-set or challenge-set scoring;
- any change to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

## GO for phase B of the deferred censored-regression arm, C0 stage (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It follows the part "Phase A for the deferred censored-regression arm" and leaves its text unchanged. It is the separate explicit GO that part required for GPU runs of the C0 stage only. The censored-regression arm remains outside the four arms of D036.

**Decision and scope.**

- **Stage-1 encoders.** GO is given for three C0 stage-1 encoders with the Tobit loss, one per seed id 20261101, 20261102 and 20261103, run as a Slurm array with the 15-minute cap per task.
- **C0 cells.** GO is given for the 150 C0 cells (30-minute cap per task, the stage-1 encoder of the matching cell seed in each cell). The cells are launched only after the encoder phase is reported and checked; failed cells are adjudicated and not retried blindly, the same phase discipline as the D036 GO of 2026-12-08.
- **Frozen configuration.** `cyp/artifacts/d036_qhts/qhts_censored_config.json` is frozen at this GO: status `frozen_at_GO_20261208`, SHA-256 `682effdf8952ec403ff6b54aa06b27a0aff0aa6cd64ba5e3b883c02cb0ee5b1f`. Only the status field differs from the draft (SHA-256 `8fcdeb0ae84c086941051ad9a37a7c499de5f202625c09a9025570cfdbead85d`). The frozen BCE configuration (SHA-256 `e876718e4180e066d92832e44efc29688f36e5d013159b10d12713c94d0b1e40`) and prepared dataset v1 are unchanged.

**Not authorized by this part (a separate explicit decision entry is required for each).**

- the updated-T121 stage;
- replication of the C0 run;
- any scoring or tuning on the 736-compound internal test set or the 750-compound challenge set;
- any change to the design choices already decided for the arm, or to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

## Decision to run the updated-T121 stage of the deferred censored-regression arm (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It follows the part "GO for phase B of the deferred censored-regression arm, C0 stage" and leaves its text unchanged. It is the separate explicit decision that the part "Design choices for the deferred censored-regression arm" required for the updated-T121 stage. The censored-regression arm remains outside the four arms of D036.

**Decision and scope.**

- The updated-T121 stage of the censored (Tobit) arm is to be run, following the design choices already decided: learned per-isoform sigma, all actives treated equally, inconclusive records excluded, epoch selection by lowest macro validation Tobit NLL, and per-compound floors from prepared dataset v2.
- The stage consists of three updated-T121 Tobit stage-1 encoders (seed ids 20261101, 20261102, 20261103), three screening replicates and 450 cells. Comparison is paired cell by cell with arm 2 (primary) and with the frozen updated-T121 baselines r_s1 to r_s3 (reference).
- Phase discipline is the same as for the C0 stage: each phase is launched only after the prior phase is reported and checked; failed cells are adjudicated and not retried blindly.
- This part decides that the stage is to be run. The implementation and packaging plan (new or extended scripts, package, run roots, wall-time caps) remains to be presented and approved, and no GPU run or Slurm submission is authorized until that plan is approved and its pre-submission checks are reported.

**Not authorized by this part (a separate explicit decision entry is required for each).**

- replication of any run;
- any scoring or tuning on the 736-compound internal test set or the 750-compound challenge set;
- any change to the design choices already decided for the arm, or to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

## Implementation plan for the updated-T121 stage of the deferred censored-regression arm (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. It follows the part "Decision to run the updated-T121 stage of the deferred censored-regression arm" and leaves its text unchanged. It is the approval of the implementation and packaging plan that part required. The frozen censored configuration (`cyp/artifacts/d036_qhts/qhts_censored_config.json`, SHA-256 `682effdf8952ec403ff6b54aa06b27a0aff0aa6cd64ba5e3b883c02cb0ee5b1f`) is unchanged; its statement that the updated-T121 stage is launched only by its own decision is satisfied by the preceding part.

**Decision and scope.**

- **Edits and new files approved.** (1) A T121 Tobit stage-1 production script: a copy of the C0 Tobit script with the arm fixed to t121, reading the T121 proposal from the package inputs; the C0 script is left unchanged so its recorded hash stays valid. (2) An sbatch for three T121 Tobit stage-1 encoders, with a 20-minute cap per task and output directory `d036_tobit_t121_stage1_20261208`. (3) A package builder for that stage-1 package. (4) A `--variant` switch in `cyp/scripts/t121_d036_layout.py`, default `bce` with existing behavior unchanged, and a `tobit` variant with run roots `t121_d036_tobit_s{N}_screen_run` and `t121_d036_tobit_s{N}_cells_run` that reads the new stage-1 encoders. (5) New tests for the T121 Tobit model, an end-to-end tiny fit and the layout variant. (6) A local CPU micro-fit with the updated-T121 configuration (BCE versus Tobit time) for the wall-time extrapolation. (7) A package dry run outside the repository under `python -I`.
- **Package reuse.** The deployed updated-T121 package on CoreHPC (`t121_d036_package_20261208`, hand-patched earlier with `t121_screening_penalty.py`) is reused for the screening and cell phases, after `sha256sum -c` of its `SHA256SUMS.txt` there passes. If that check fails, the run stops and the package is rebuilt.
- **Timing.** No separate timing job is run. The stage-1 wall time is extrapolated from the local micro-fit and the recorded BCE updated-T121 real stage-1 run (7:05). Caps: 20 minutes per stage-1 task, 30 minutes per screening run, 30 minutes per cell.
- **Phase discipline.** Each phase (encoders, screening, cells) is launched only after the previous phase is reported and checked; failed cells are adjudicated and not retried blindly.

**Not authorized by this part (a separate explicit decision entry is required for each).**

- any GPU run or Slurm submission for this stage, until the pre-submission checks are reported and a separate go is given;
- replication of any run;
- any scoring or tuning on the 736-compound internal test set or the 750-compound challenge set;
- any change to the design choices already decided for the arm, or to the four arms, evaluation, standing gates, Stage-1 recipe values or not-authorized list of D036.

## Benchmarking through Slurm batch and one-off D036 stage-1 timing (decided 2026-12-07)

**Status of this part:** Decided, 2026-12-07. The text above this part is unchanged. GO is still pending and an explicit decision entry is required.

**Decision and scope.** Timing and benchmark runs for this project are run through Slurm batch from this date. This replaces the practice of requiring an interactive timing outside Slurm, including the benchmarking clause of the D036 standing gates above. Reason: interactive GPU allocation on CoreHPC failed on 2026-12-07 with the recorded invocation (`srun --partition=gpu --gres=gpu:nvidia_l40s:1 --cpus-per-task=8 --mem=96G --time=2:00:00 --pty bash`): job 3470102 ended with "Insane message length" and "Srun communication socket apparently being written to by something other than Slurm"; job 3470105 was allocated on ggpu1-12, which reported that the nodes were not ready and that something was wrong with the boot of the nodes. Source: output from the CoreHPC login node.

**Approved one-off timing run (D036 stage 1).** One batch timing job: 3 epochs per architecture (updated-T121 and C0) on the hash-verified prepared dataset (SHA-256 `50a77331684c6b9675b7ddbcf715749dfaf523366232f51350b64baeb14324ce`), one L40S GPU, writing only to a new scratch output directory. Wall-time cap: 1 hour, as a cap and not an estimate. The measured per-epoch time is extrapolated to 50 epochs and compared with the requested wall time for the stage-1 encoders. Output is a timing measurement only and is not a scientific result.

**Not authorized by this part.**

- training any production stage-1 encoder, running the 600 cells, or the GO decision (an explicit decision entry is required);
- scoring or tuning on the 736-compound internal test or the 750-compound challenge set;
- any change to the Stage-1 recipe values, the four arms, evaluation or frozen baseline artifacts;
- benchmark runs beyond the one-off timing described above, other than under a further explicit decision where one is required by D036.

**Pending separately.** Whether the global working-rule wording on benchmarking through Slurm is amended is a separate pending item; an explicit decision entry is required. No instruction file is changed by this part.

## GO and production plan (decided 2026-12-08)

**Status of this part:** Decided, 2026-12-08. The text above this part is unchanged. This part is the GO decision referred to above: the production plan is approved and GO is given, phase by phase as stated below.

**Configuration freeze.** `cyp/artifacts/d036_qhts/qhts_pretrain_config.json` is frozen as of the GO. Its status field changes from `proposed_not_frozen_until_GO` to `frozen_at_GO_20261208`; no other field changes. SHA-256 `e876718e4180e066d92832e44efc29688f36e5d013159b10d12713c94d0b1e40` (previous proposed-file SHA-256 `d2e966ccaa1bd26be67adbab7d9167aa4db2145c709dcdbc25e1eaf038af14cf`).

**Authorized scope.**

1. **Phase 1.** Build of the hash-pinned production package, manifests, sbatch scripts, arm-4 plan generator and analysis script (new files).
2. **Phase 2.** Six stage-1 encoder jobs: 3 updated-T121-architecture and 3 C0-architecture, one per seed id (20261101, 20261102, 20261103) per arm. Wall-time caps: 20 minutes per updated-T121 job and 15 minutes per C0 job.
3. **Phase 3.** Three arm-2 screening runs, 30-minute cap each.
4. **Phase 4.** Three arrays of 150 arm-2 cells (450 cells), 30-minute cap per task.
5. **Phase 5.** One array of 150 arm-4 cells (C0 + qHTS; each cell uses the encoder of its own seed), 30-minute cap per task.
6. **Phase 6.** Local paired analysis against the frozen baselines.

Each phase is launched only after the output of the previous phase has been reported and checked. All Slurm jobs are submitted by the project owner. Failed cells are not retried blindly: a failure writes `INCOMPLETE.json` and is adjudicated by a human.

**Not authorized by this part.**

- scoring on the 736-compound internal test or the 750-compound challenge set, or tuning toward them;
- any change to the recipe, the four arms or the frozen baselines;
- the censored-regression arm (still deferred; a separate explicit decision entry is required);
- any amendment of governing instructions.

**Still undecided.** The unit of the cluster-bootstrap confidence interval is to be taken from the project's existing cluster-bootstrap definition once located; an explicit decision entry is required before the analysis is run. The global working-rule wording on benchmarking through Slurm remains pending; an explicit decision entry is required.

# D037 — PXR Induction Arm: Two-Head pEC50 and Emax Model on the OpenADMET PXR Challenge Data (Tripwire-PXR-005)

**Decision date:** 2026-12-10

**Status:** Approved as a plan. Authorizes code creation and local tests only. **This record authorizes no Slurm submission, no training on CoreHPC, and no scoring against the unblinded TEST_BLINDED labels.**

## Decision and scope

Tripwire-PXR-005 develops a PXR induction arm separate from the CYP arm. The model predicts transcriptional activation from structure and fits two targets per structure. The CYP arm and any composite flag logic are not touched. Work is on branch `cyp-012-qhts-pretrain`.

**Data.** OpenADMET PXR challenge, `pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TRAIN.csv`. TRAIN has 4,139 rows with unique Molecule Names (counted 2026-12-10). All 4,139 rows are kept, including OADMET-0003727 (auranofin), which D018 and PXR-002 excluded as descriptor-ineligible; the row is reported explicitly. A quoted figure of 4,138 is probably TRAIN without OADMET-0003727; this is an inference, not established. The 513 TEST_BLINDED structures stay strictly outside supervision and receive predictions only. Their unblinded labels (`pxr/data/openadmet_pxr_heldout_labels_2026-11-15/`) are not read by training or evaluation code. About 1,370 TRAIN structures reportedly overlap the direct CYP train; this is unverified, is to be measured and reported, and triggers no action beyond keeping the splits pinned.

**Targets.** Two heads: pEC50 (primary; derived from molar EC50) and Emax, taken as Emax_estimate (log2 fold change versus baseline).

**Model base.** The PXR-004 direct arm (released CheMeleon encoder, descriptor-free, D020), extended to two heads. Literature check under working rule 8, 2026-12-10 (web search, descriptive): CheMeleon (arXiv 2506.15792) is a Mordred-descriptor-pretrained D-MPNN foundation model reported to outperform Random Forest and other foundation models on Polaris and MoleculeACE tasks when fine-tuned end to end, and does not reliably resolve activity cliffs. The benefit of multitask learning is conditional: largest for sparse or small related endpoints, small with ample data per task. No source was found that isolates joint potency-plus-efficacy learning with a D-MPNN. Public PXR challenge write-ups use fingerprints with XGBoost and multitask Chemprop with external data; their leaderboard figures are self-reported.

**Selection stage.** D014 train (2,897) and validation (621) partitions only. The consumed D014 holdout is not used.

**Final stage.** One refit on all labeled TRAIN rows with the selected settings. For this arm only, this replaces the earlier open item that retraining on train plus validation is unauthorized. The validation-stage numbers are the only internal estimate of performance; the refit has no held-out score.

**Benchmark.** Per-unit time is measured interactively before any production Slurm submission and extrapolated against the requested wall time. It is never benchmarked through Slurm. If interactive GPU allocation on CoreHPC is unavailable, a local CPU benchmark with a wide safety margin is used. This applies to the PXR-005 arm only and does not change D036.

**Code.** Creation of `pxr/scripts/pxr005_*.py` and `pxr/tests/test_pxr005.py`, and local tests.

## Not authorized

- any Slurm submission or CoreHPC training;
- scoring against the unblinded TEST_BLINDED labels, or reading them in training or evaluation code (a separate explicit decision entry is required);
- use of the consumed D014 holdout;
- a single-task control versus the two-head model (a new requirement; a separate explicit decision entry is required);
- any change to D014, D018, D020 or D036, to frozen artifacts, or to the CYP arm.

## Governing principle

The validation-stage numbers on the D014 partitions are the only internal performance estimate; the TEST_BLINDED structures stay outside supervision and scoring.

## Amendments

**Amendment 1 (2026-12-10) — Benchmark rule: single Slurm batch timing job.** Interactive CoreHPC gpu-partition allocation failed (srun jobs 3560521 and 3560524 queued, with socket errors reporting an invalid message length and an srun communication socket written to by something other than Slurm), and the local CPU fallback (3 epochs per stage) produced no timing because the process was killed at session end. For the timing measurement only, one Slurm batch timing job is the chosen route: `pxr/scripts/pxr005_benchmark.slurm` (sha256 `101f25183d246220f02920c31d7f9e313d03615127c655e9c9a53cc76dea0e7a`), 1:00:00 request following the PXR-004 timing wrapper, L40S, verifying the staged files against the reviewed hash list before running. It times 3 real epochs of the select stage and 3 of the final stage and extrapolates one seed job and the three-seed total against a wall time set at submission. Staged inputs: `pxr005_stage_20261210.tar.gz` (sha256 `54908861d0c1693dc72e09e1376b56639c678d8e724988e0a1062088cf3839fc`) and `pxr005_stage_hashes_20261210.txt` (sha256 `826f11c16ee87f7daf822bc8790c8d8d6f911ba69c16bf0aa792bdb0f963c109`, 13 files).

This is a recorded deviation from the interactive-only benchmark rule above, as the PXR-004 timing job was from its rule. It is not a precedent for production jobs. It authorizes no training and no Slurm submission other than this one timing job. All other terms of D037, including the Not authorized list, are unchanged.

**Amendment 2 (2026-12-10) — Production design: implementer choices and single-job layout.** Approved as production design only. D037's text and Amendment 1 are unchanged.

1. **Seeds.** 20261210, 20261211 and 20261212.
2. **Select-stage monitor.** The mean over the two heads of validation MAE divided by that head's training SD.
3. **Final refit epochs.** The rounded median of (best_epoch + 1) over the three select seeds, run on the 100-epoch LR schedule and stopped at that epoch.
4. **Predictions on the 513 TEST_BLINDED structures.** The mean of the three final models; molar EC50 (nM) = 10**(9 - pEC50), derived from the mean pEC50.
5. **Layout.** One Slurm job runs select x3, evaluation, final x3 and predict: `pxr/scripts/pxr005_production.slurm` (sha256 `0d023e66c847a1a9cce5904230f17ba3db5b6321e0a7bbd84ac1edead2aa50e4`), 2:00:00 request, requires `AUTHORIZE_PXR005_PRODUCTION=yes`, verifies the staged files against the hash list before running. Production package: `pxr005_stage_20261210_v2.tar.gz` (sha256 `a14782ac869fba0a1302e30c28bb659ceb0245419047c568953f5027034727e5`) with `pxr005_stage_hashes_20261210_v2.txt` (sha256 `4ff8d0805bcba8e10dca311655ac5422062f035994fe604fdfd57dae16d7e9bb`); it supersedes the Amendment 1 package for production.
6. **Wall-time basis.** Measured L40S timing, job 3560615 (`pxr005_timing_20261210.json`): select 3.39 s/epoch median, final 4.13 s/epoch; worst case 0.242 h per seed and 0.727 h for three seeds at 100 epochs each, 1.454 h with safety factor 2; 120 s overhead assumed per job.

**Not authorized by this amendment:** any Slurm submission other than the single-job layout in item 5; scoring against the unblinded TEST_BLINDED labels; use of the consumed D014 holdout; a single-task control; any change to D014, D018, D020 or D036. Evidence and execution record: `notes/Tripwire_PXR_005.md`.

**Amendment 3 (2026-12-10) — Production layout: prediction split from the train phase.** Approved as a production layout for any future run only. D037's text, Amendment 1 and Amendment 2 are unchanged except as stated in item 1.

1. **Layout.** Predictions for the 513 TEST_BLINDED structures are separated from the train phase, so that no test-structure prediction exists before the validation results have been reviewed. This replaces the single-job layout of Amendment 2 item 5 for any future run. The reason is that the single-job layout had no review gate between validation and prediction.
2. **Wrapper.** `pxr/scripts/pxr005_production.slurm` (sha256 `c034aea66024ad36358e7f2331a9ff5e88b695324736278263869039ce6a15c1`; replaces `0d023e66c847a1a9cce5904230f17ba3db5b6321e0a7bbd84ac1edead2aa50e4`) has two phases. `PXR005_PHASE=train` runs select x3, evaluation, final x3 and SHA256SUMS, requires `AUTHORIZE_PXR005_PRODUCTION=yes`, and reads no TEST_BLINDED structure. `PXR005_PHASE=predict` requires `AUTHORIZE_PXR005_PREDICT=yes`, verifies the train-phase outputs against SHA256SUMS first, and writes the predictions and `predict_SHA256SUMS`. The predict phase is submitted only after the validation results have been reviewed, with a short wall-time request.
3. **Status of the wrapper.** The guard exits were checked locally (five cases exit 2 with no files created; syntax check passed). No run of either phase has been done. The staged package v2 is unchanged; the wrapper is not part of it.
4. **Earlier run.** Production job 3562168 ran under the earlier single-job wrapper; this amendment does not change that run. Its final state, outputs and whether its predict step ran are UNKNOWN as of this entry.

**Not authorized by this amendment:** any Slurm submission beyond what D037 and Amendments 1-2 already state; scoring against the unblinded TEST_BLINDED labels; use of the consumed D014 holdout; a single-task control; any change to D014, D018, D020 or D036. Evidence and execution record: `notes/Tripwire_PXR_005.md`.

---

# D038 — Time-Dependent Inhibition (TDI) Head for the CYP Arm on a Frozen Updated-T121 Encoder (CYP, additive; reconsiders the deferred TDI scope)

**Decision date:** 2026-12-10

**Status:** Approved. The TDI head is implemented. The development-matrix work (fit, L2 tuning, three-arm head race) and the once-only test scoring are complete: scoring was run once on 2026-12-10 with the frozen post-race head config (`cyp/artifacts/d038_tdi/tdi_head_config_v3.json`, SHA-256 `0c78ac90e3e614cddfa8df8abbf942e8cbfd99ca497fca6960c4f834920b71b3`). Results are in `notes/Tripwire_CYP_013.md` sections 14 and 15 and `analysis/cyp_013_tdi_report_20261210/tdi_final_report.md`. No production submission is authorized.

## Decision and scope

Context: D007, D015, D021, D022, D036, the section "Submission track and TDI scope" and `notes/Tripwire_CYP_013.md`.

1. **Scope.** CYP arm only. The PXR arm and the composite flag logic are not touched. This is the separate approval that the section "Submission track and TDI scope" required to reconsider the deferred TDI track as stretch scope. The TDI track must not jeopardize the direct-inhibition submission. The text of that section is not edited.
2. **Model.** A TDI classification head trained on the frozen updated-T121 encoder; updated T121 is the base. The direct-inhibition output stays untouched and is checked by hash. A joint shared-encoder head is rejected because it would change the frozen output. A separate model is not chosen.
3. **Labels.** Only compounds with paired TDI and pIC50 data are labeled, from `cyp-challenge-TRAIN_TDI.csv` (preserved at `cyp/data/openadmet_tdi_train_release_2026-12-10/`; Hugging Face `openadmet/cyp-challenge-train-test`, revision `5ab9dd9daee4dd98840ad585455a2b5aa386f5d0`; SHA-256 `b458f599a792412292664386e8f18adc5d4a4129d6bd212ae80a60fb9b96bb60`). Paired rows: CYP3A4 2,334 with 764 positives; CYP2D6 1,493 with 324 positives. One-arm rows (CYP3A4 1,250 observed against 1,249 stated in the scope, unresolved by one; CYP2D6 4) are never labels and are excluded from all supervision and metrics. Labels are single 30-minute preincubation endpoints on fluorescent Supersomes and are not kinetics.
4. **PXR purge.** The 513 held-out structures of the OpenADMET PXR challenge (`pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TEST_BLINDED.csv`) are removed from TDI head training only, not from the frozen inhibition output. An exact-SMILES match finds 512 paired CYP3A4 rows (156 positive), leaving 1,822 with 608 positive. CYP2D6 is unaffected (1,493, 324 positive). A full-InChIKey match is to be run during implementation and its additional removals reported.
5. **Splits.** The pinned splits (`cyp/artifacts/cyp_baseline/molecule_split_assignments.csv` and the D007 split manifests) are kept. All paired rows lie inside the pinned pool.
6. **Metrics.** AUPRC primary, AUROC secondary, per isoform. The report notes that the CYP2D6 test file has only 44 positives, so CYP2D6 test metrics are noisy (positive prevalence 5.9% in the test file against 21.7% in train).
7. **Test scoring.** Scoring on the released TDI test file (`cyp/data/openadmet_unblinded_release_2026-11-06/cyp-challenge-TEST-UNBLINDED_TDI.csv`; 747 paired CYP3A4 with 232 positive, 741 paired CYP2D6 with 44 positive) is approved as a separate step after training, reported per isoform. Any production Slurm submission still requires prior per-unit benchmarking with extrapolation against requested wall time, in the form in force under the D036 benchmarking part.
8. **Branch.** Work is on the existing side branch `cyp-012-qhts-pretrain` (HEAD `d9352ef` at opening). A branch `cyp-013-tdi-head` was created briefly at the same commit with no commits of its own and was not used.

## Not authorized

- any change to D007, D015, D021, D022, D036 or the frozen inhibition output;
- any run beyond this entry;
- any Slurm submission;
- use of one-arm rows as labels or in metrics.

## Governing principle

The TDI head is additive: it is trained on paired labels only, on a frozen encoder, and leaves the frozen direct-inhibition output unchanged and hash-verified.

## TDI head setting (approved 2026-12-10)

**Status of this part:** Approved, 2026-12-10. The text above this part is unchanged. It authorizes no run, no submission and no scoring.

**Decision and scope.** The TDI head is L2-regularised logistic regression on standardized frozen-encoder embeddings, with l2 = 1.0, max_iter 100, tol 1e-8, an unpenalized intercept and no class weights. The setting is untuned. The values are those in `cyp/artifacts/d038_tdi/tdi_head_config_v1.json` (SHA-256 `118cb0a633619eebbaf2c2e46343bf18daa39275054a51d72251cd52d2c99f7e`). The `status` text inside that file still reads proposed and is left unchanged so that its hash stays fixed; the approval is recorded here.

**Not authorized by this part.**

- any run, Slurm submission or scoring;
- any tuning of the head setting or any change to its values without a further explicit decision;
- any change to the items or not-authorized list of D038 above.

## Local interactive timing benchmark (decided 2026-12-10)

**Status of this part:** Decided, 2026-12-10. It amends item 7 of D038 for D038 only; the text of item 7 above is left unchanged and its benchmarking wording is superseded by this part. It authorizes no production run and no submission.

**Decision and scope.** The D038 per-unit timing benchmark for the TDI head is run locally and interactively, on CPU, on the machine that holds the 150 updated-T121 checkpoints, and not through Slurm batch. This applies to D038 TDI head timing only. The extrapolation rule is unchanged: per-member seconds times 150 is compared against the requested wall time before any production training submission. D036 and its benchmarking part are untouched, and the pending question on the global rule wording on benchmarking through Slurm is not resolved by this part.

**Not authorized by this part.**

- any production run on CoreHPC or Slurm, each of which needs its own explicit decision entry;
- any submission;
- any change to D036, its benchmarking part or the global working-rule wording;
- any change to the other items or not-authorized list of D038.

## L2 strength tuning on the development matrix before test scoring (decided 2026-12-10)

**Status of this part:** Decided, 2026-12-10. It amends the part "TDI head setting (approved 2026-12-10)" for the L2 strength only: that part's untuned l2 = 1.0 and its restriction on tuning are superseded by this part, and the earlier text is left unchanged. It authorizes no CoreHPC or Slurm run.

**Decision and scope.**

1. **Tuning.** Before test scoring, the L2 strength of the approved logistic head is tuned on the pinned development matrix only (150 members, validation folds). The released TDI test file is never loaded during tuning. The head class is unchanged: L2 logistic regression on the frozen updated-T121 embeddings; only l2 varies.
2. **Frozen grid.** l2 in {0.1, 1, 10, 100, 1000, 10000}.
3. **Frozen selection rule.** Per isoform, the l2 with the highest mean over the 150 members of per-member validation AUPRC. An exact tie goes to the larger l2. If a winner is at either grid edge it is reported, and the grid is not extended without a new decision.
4. **Reference check.** l2 = 1.0 must reproduce the earlier development-matrix metrics (`analysis/cyp_013_tdi_dev_20261210/tdi_member_metrics.csv`), or the run stops.
5. **Selection bias.** The winner's development AUPRC is selection-biased (best of six values). The test-file score is the unbiased figure.
6. **Test scoring.** After the tuned winners are frozen in a new configuration, scoring on the released TDI test file is run once, with the existing explicit authorization switches, as an ensemble of the 150 members, reported per isoform. The CYP2D6 numbers are descriptive because the test file has only 44 positives. The frozen tuning configuration is `cyp/artifacts/d038_tdi/tdi_l2_tuning_config_v1.json` (SHA-256 `e5ba25766a0e6e4b981d697705cd23885c4bef79e63ba9d08c12b712635f24cd`, added 2026-12-10 when frozen; it records `base_head_config_sha256` `118cb0a6...`, the grid above and the per-isoform AUPRC rule with the larger-l2 tie break). The v1 head configuration (`cyp/artifacts/d038_tdi/tdi_head_config_v1.json`, SHA-256 `118cb0a633619eebbaf2c2e46343bf18daa39275054a51d72251cd52d2c99f7e`) is not edited. Added 2026-12-10: the winners were frozen in `cyp/artifacts/d038_tdi/tdi_head_config_v2.json` (SHA-256 `1c02a2263f980a3afd98a47723d0f64540d33e77b49a4f3140dfd30a0bedebe0`).
7. **Pre-tuning head.** The approved l2 = 1.0 setting stays on record as the pre-tuning head.

**Not authorized by this part.**

- any grid extension;
- any change to the head class, features, folds or other settings;
- repeating test scoring;
- any CoreHPC or Slurm run.

## Three-arm head race on the development matrix before test scoring (decided 2026-12-10)

**Status of this part:** Decided, 2026-12-10. It supersedes the plan, in the part "L2 strength tuning on the development matrix before test scoring", to score the test file with the frozen v2 head configuration (`cyp/artifacts/d038_tdi/tdi_head_config_v2.json`, SHA-256 `1c02a2263f980a3afd98a47723d0f64540d33e77b49a4f3140dfd30a0bedebe0`). The v1 and v2 configurations stay unchanged as records, and the earlier text is left unchanged. The test file stays sealed. It authorizes no CoreHPC or Slurm run.

**Decision and scope.**

1. **Reason.** The development-matrix validation results of the tuned logistic head (mean AUPRC 0.561 for CYP3A4 and 0.342 for CYP2D6 at l2 = 100) were not judged satisfactory.
2. **Common basis.** A head race on the development matrix only, before any test scoring. All arms use the same 150 members, pinned folds, label rule and PXR purge (training only). Selection is per isoform by the mean over the 150 members of per-member validation AUPRC.
3. **Incumbent reference.** The l2 = 100 logistic result, read from `analysis/cyp_013_tdi_tune_20261210/tdi_tune_member_metrics.csv` (SHA-256 `d298cd96105c7f007d45f35e71a67e719e38293c858c4cee0a93b64c38fc6fbc`) and not rerun.
4. **Arms.** Arm 1: the same logistic head at l2 = 100 with balanced class weights. Arm 2: LightGBM on the 600-dimensional frozen-encoder embeddings. Arm 3: LightGBM on Morgan/ECFP4 radius 2, 2048 bits (the CYP-001 representation, `cyp/scripts/ecfp4.py`).
5. **LightGBM configuration.** One frozen configuration for arms 2 and 3, untuned and without early stopping: objective binary, n_estimators 300, learning_rate 0.03, num_leaves 15, max_depth 4, min_child_samples 20, subsample 0.8 with subsample_freq 1, colsample_bytree 0.3, reg_lambda 5.0, no class weights, random_state equal to the member's training seed, deterministic and force_row_wise on. The thread count is a recorded command-line setting. The configuration file is `cyp/artifacts/d038_tdi/tdi_race_config_v1.json` (SHA-256 `f0a81cdf755de2f8a16701985d638efd8ac9a3720e4f183d559e62b59c8fc1b3`, added 2026-12-10 when frozen).
6. **Winner rule.** Per isoform, the highest mean validation AUPRC among four candidates: the incumbent and arms 1 to 3. An exact tie goes to the earlier in the order incumbent, arm 1, arm 2, arm 3. The two isoforms may have different winners.
7. **Selection bias.** All race numbers are selection-biased (best of four per isoform, on top of the earlier best-of-six l2 choice). The test-file score is the only unbiased figure, and the CYP2D6 test numbers are descriptive (44 positives).
8. **Test scoring and timing.** The per-isoform winner then receives the once-only test scoring, using a new frozen post-race configuration. The test file is not loaded during the race. Timing is benchmarked locally and interactively, per the part "Local interactive timing benchmark", before the full race.

**Not authorized by this part.**

- any change to the LightGBM settings, grid or arms after freezing;
- any early stopping;
- any test scoring before the post-race configuration is frozen;
- repeating test scoring;
- any CoreHPC or Slurm run.

---

# D039 — TDI Test Labels Kept Sealed Until the Single TDI Test-Scoring Run (all Tripwire, standing constraint)

**Decision date:** 2026-12-10

**Status:** Approved, standing, in effect from the decision date and applying throughout all Tripwire. It authorizes no run and no scoring.

## Decision and scope

Context: D038 and `notes/Tripwire_CYP_013.md`.

**Fact.** OpenADMET unblinded the CYP challenge test set on 2026-11-04, including the TDI test labels (Hugging Face commit "Unblind activity data", `53cf6cc6b2c593359d2802a4710046663d7a43e7`, stamped 2026-11-05T01:55:55Z). The unblinded release is already in the repository at `cyp/data/openadmet_unblinded_release_2026-11-06/`. Its inhibition and PXR labels were used in earlier one-shot scoring, as recorded.

**Constraint.** The TDI test labels are kept sealed by self-discipline. No TDI label file (the released TDI test file, or any file containing TDI ground-truth labels for the 750 test compounds) is read, opened or parsed by the assistant, and no code run reads one, until the single TDI test-scoring run is explicitly called for. No re-pin and no re-download of the dataset repository is ordered.

**Purpose.** The record shows that the TDI test scoring is a single run of heads frozen from development-matrix data alone, run after the labels became public.

**Prior exposure, stated as fact.** Before this constraint, the label counts of the TDI test file (paired rows and positives per isoform: CYP3A4 747 paired with 232 positive, CYP2D6 741 paired with 44 positive) were read in the CYP-013 data audit, and the CYP2D6 positive count appears in the approved D038 plan wording. No head setting, tuning choice, race arm or selection used the test file: every fit, tune and race run is recorded with the test file not loaded.

## Not authorized

- reading, opening or parsing any TDI test label file, by the assistant or by any code run, before the single TDI test-scoring run is explicitly called for;
- using the TDI test file for any head setting, tuning choice, race arm or selection;
- any change to D038 or to the frozen head configurations.

## Governing principle

The TDI test labels stay sealed until the one explicitly called-for scoring run of heads frozen from development-matrix data alone.

---

# D040 — GUI CYP3A4 TDI Route-Out Threshold Frozen at 0.40 (GUI backend and results screen only)

**Decision date:** 2026-12-10

**Status:** Approved and frozen for the GUI backend and results screen only. It authorizes no head change, training, refit, or change to any other cutoff.

## Decision and scope

Context: D038, D039 and `notes/Tripwire_CYP_013.md`.

1. **Threshold.** The GUI working `TDI_THRESHOLD` for the CYP3A4 TDI route-out is frozen at 0.40 on the 150-member ensemble mean CYP3A4 TDI probability from the persisted D038 v3 heads. The comparison is inclusive: a drug with probability at or above 0.40 routes to the TDI card. It replaces the earlier working threshold of 0.8.
2. **Form.** The value is held as the named constant `TDI_THRESHOLD` in `gui_backend/config.py`.
3. **Unchanged.** The tier boundaries of the non-TDI exposure-multiple badge remain unfrozen and proposed.
   Status annotation (2026-12-11): the exposure-multiple tier boundaries were frozen as working values by D050.

## Evidence

Reference-set check: `analysis/cyp3a4_tdi_reference_check_20261210/` (`overlap_by_row.csv`, `surviving_core.csv`, `scored/scored.csv`). The reference file has 63 rows (47 core). After SMILES-only overlap removal against TRAIN_TDI, TRAIN_inhibition and the qHTS pretraining files, 38 core rows are clear of the TDI and inhibition training files (22 TDI, 16 clean) and 22 of those are also clear of qHTS (11 TDI, 11 clean).

| Cutoff | Literature TDI firing (22) | Literature clean firing (16) |
|---|---|---|
| 0.80 | 0 (maximum score 0.698, verapamil) | 0 |
| 0.45 | 10 | 0 |
| 0.40 | 14 | 0 |
| 0.30 | 17 | 3 (iptacopan 0.398, paclitaxel 0.358, vandetanib 0.349) |

At 0.40 on the 22 qHTS-clear rows, 8 of 11 TDI and 0 of 11 clean fire. AUROC is 0.878 on all 38 rows and 0.926 on the qHTS-clear rows.

## Limitations

- The highest literature-clean score is 0.398 (iptacopan); 0.40 lies 0.002 above it.
- The threshold was chosen on this reference set; the set is not an independent validation.
- Missed literature TDIs at 0.40 include clarithromycin, erythromycin, troleandomycin, isoniazid and dihydralazine. On the 15-drug GUI panel, paroxetine (0.651), mirabegron (0.612) and verapamil (0.698) are at or above 0.40; ritonavir (0.314), itraconazole (0.317), clarithromycin (0.182) and erythromycin (0.138) are below it.
- Reference labels come from mixed HLM and recombinant literature systems; the head was trained on a single 30-minute preincubation endpoint.

## Not authorized

- any change to the D038 heads, the frozen head configurations, training or refit under this record;
- use of the 0.40 value as a cutoff, flag or clinical risk category outside the GUI route-out;
- freezing the exposure-multiple badge tiers;
- any claim that the threshold is independently validated.

## Governing principle

The GUI TDI route-out uses one named, frozen cutoff on the 150-member ensemble mean CYP3A4 TDI probability, chosen with its limits stated and confined to the GUI.

---

# D041 — GUI Pair Logic: PXR-005 Emax Enters the Induction Leg as a Fold Change 2**Emax (GUI backend only)

**Decision date:** 2026-12-10

**Status:** Approved for the GUI backend static pair equation only. It authorizes no change to PXR-005 models or outputs.

**Status annotation (2026-12-10):** Partly superseded by D042. Item 2 (the induction leg entering the AUCR equation as 1 + ...) is superseded by D042. The 2**Emax scale (item 1) and the EC50 conversion (EC50 in uM = 10**(6 - pEC50)) remain in force. No other D041 text is altered.

## Decision and scope

Context: D037, D040 and `notes/Tripwire_CYP_013.md`.

1. **Conversion.** PXR-005 Emax (`Emax_log2FC_pred`) is a log2 fold change. In the GUI pair logic it enters the induction leg as the fold change 2**Emax. The raw log2 value is not used.
2. **Induction leg.** Induction leg = 1 + (2**Emax - 1) * [I] / (EC50 + [I]), with EC50 in uM = 10**(6 - pEC50) and [I] = 1 uM declared.
3. **Interpretation.** Emax is a reporter-assay value used as a stand-in for hepatocyte induction in the GUI demonstration translation layer.
4. **Unchanged.** The tier boundaries and the fm table remain unfrozen and proposed.

## Evidence

Source: `analysis/gui_panel_heads_20261210/panel_heads.csv` (SHA-256 `54b3e6791fb3d396e014392900f20aa861b3c873538b791ddd077ba68bc6c6d9`). Panel Emax (log2) spans 1.72 (ritonavir) to 2.75 (carbamazepine); 2**Emax spans 3.3 to 6.7. At [I] = 1 uM the induction leg is 2.39 for rifampin (EC50 0.71 uM), 1.61 for ritonavir, 1.18 for verapamil, 1.12 for paroxetine, and at most 1.07 for the other 11 drugs. Upper-bound AUCR at fm = 1 with induction alone: rifampin 0.42, ritonavir 0.62.

## Limitations

- Emax is a reporter-assay quantity, not a hepatocyte induction measurement.
- With the proposed, unfrozen tier boundaries, rifampin as an induction-only perpetrator falls in the 0.2-0.5 tier, below its expected clinical magnitude.

## Not authorized

- any change to PXR-005 models, checkpoints or outputs;
- freezing the tier boundaries or the fm table;
- use of the equation outside the GUI demonstration translation layer, or as a clinical prediction.

## Governing principle

The GUI converts the log2 Emax to a fold change before it enters the induction leg, and presents the result as a demonstration with its limits stated.

---

# D042 — GUI Induction Verdict: Relative Induction Score Versus Rifampin First, Calibrated Static Model Deferred (GUI backend and results screen only)

**Decision date:** 2026-12-10

**Status:** Approved for the GUI backend and results screen only. Route 1 is deferred, not adopted. Induction tier boundaries, exposure-multiple tier boundaries and the CYP3A4 fm table remain unfrozen and proposed.

**Status annotation (2026-12-11):** Partly superseded by D044. Item 2 (induction reported as a tier on the response at the fixed reference concentration of [I] = 1 uM relative to rifampin) is superseded by D044 (induction score at each drug's frozen unbound Cmax). The rest of D042 remains in force: induction reported as a tier with no AUC ratio computed from induction (item 3), the victim exposure multiple using the inhibition leg only (item 3), and the route 1 switch staying disabled until a scaling factor is frozen (item 4). No other D042 text is altered.

## Decision and scope

Context: D037, D041 and `notes/Tripwire_CYP_013.md`.

1. **Route.** The GUI induction verdict uses route 3, a relative induction score. Route 1 (calibrated static model with an empirical scaling factor d fit on clinical inducers outside the 15-drug panel) is deferred and may be added later.
2. **Score.** Induction is reported as a tier on the induction response relative to rifampin at the declared [I] = 1 uM. Response = (2**Emax - 1) * [I] / (EC50 + [I]), with Emax from PXR-005 (D041 conversion) and EC50 in uM = 10**(6 - pEC50).
3. **No induction AUC ratio.** No AUC ratio is computed from induction. The victim exposure multiple uses the inhibition leg only.
4. **Switch.** The code keeps a switch so the calibrated path (route 1) can be added later. The switch stays disabled until a scaling factor is frozen.
5. **Unfrozen.** Induction tier boundaries relative to rifampin and the exposure-multiple tier boundaries remain proposals. The CYP3A4 fm table for the 15 panel drugs is seeded unfrozen, with no values chosen, pending literature freeze.

## Basis

Literature write-up of 2026-12-10 (Fahmi 2008 static model with calibration factor d; Ripp 2006 and Fahmi relative induction score). Panel PXR-005 Emax spans only 1.72-2.75 (log2), so the induction ranking comes from potency and occupancy (`analysis/gui_panel_heads_20261210/panel_heads.csv`). With a reporter-scale Emax of about 3.4-fold, rifampin cannot reach an AUCR below about 0.3 whatever [I] is.

## Not authorized

- any claim of clinical validation;
- any tuning of cutoffs to make a named drug reach a tier;
- enabling route 1 before a scaling factor is frozen;
- freezing the induction tier boundaries, the exposure-multiple tier boundaries or the fm table;
- any change to PXR-005 models, checkpoints or outputs.

## Governing principle

The GUI reports induction as a relative score against rifampin with its limits stated, and defers any calibrated absolute prediction until a scaling factor is frozen.

---

# D043 — GUI Pair Verdict: Rifampin as a Victim Is Not Cleared by CYP3A4 (GUI backend and results screen only)

**Decision date:** 2026-12-10

**Status:** Approved for the GUI backend and results screen only. The rifampin fm entry is approved as stated, with a literature source still to be recorded. The fm values of the other fourteen panel drugs remain unfrozen.

## Decision and scope

Context: D041, D042 and `notes/Tripwire_CYP_013.md`.

1. **Rifampin as a victim.** Rifampin is treated as not cleared by CYP3A4. It is cleared by deacetylation (AADAC), so its CYP3A4 fm is approximately zero. The `FM_CYP3A4` rifampin entry in `gui_backend/config.py` is fm 0.0 with `cyp3a4_cleared` False. The source is recorded as stated by the project owner; a literature source is not yet recorded.
2. **Flag text.** For any perpetrator acting on rifampin through CYP3A4 (reversible inhibition, time-dependent inhibition or induction), the flag reads "No meaningful effect on rifampin expected: rifampin is cleared by deacetylation, not CYP3A4." No exposure number is shown for that direction.
3. **Unchanged direction.** The rifampin-to-itraconazole direction (PXR induction of CYP3A4, reported as a relative induction response with no AUC ratio, per D042) is unchanged and remains the known interaction.
4. **Exposure-multiple label.** Wherever the static-equation exposure multiple is shown (the drop-down detail), it is labelled as a model bound under an assumed fm = 1, not an expected exposure.
5. **Implementation scope.** `gui_backend/config.py` (FM_CYP3A4 rifampin entry), `gui_backend/verdict.py` and `gui/index.html`.

## Not authorized

- treating the fm values of any other panel drug as decided or frozen;
- freezing the induction tier boundaries, the exposure-multiple tier boundaries or the fm table;
- presenting the rifampin fm entry as literature-sourced before a source is recorded;
- any change to PXR-005 models, checkpoints or outputs;
- any claim of clinical validation.

## Governing principle

The GUI does not show an exposure number for a victim whose clearance does not run through the perpetrated enzyme, and labels any static-equation exposure multiple as a model bound rather than an expected exposure.

---

# D044 — GUI Induction Score: Drug-Specific Unbound Cmax Inputs Frozen (Route 2; GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved and frozen for the unbound Cmax input table. The new induction tier cutoffs are not set and remain to be sourced and frozen separately after the ranking has been reviewed.

## Decision and scope

Context: D042, D043 and `notes/Tripwire_CYP_013.md`.

1. **Route.** Route 2, a drug-specific unbound Cmax as the exposure for the induction score, is adopted for the GUI induction verdict in place of the declared [I] = 1 uM of D042 item 2. The relative induction score is recomputed at each drug's frozen unbound Cmax, with rifampin anchored at 100 percent. The response form (2**Emax - 1) * [I] / (EC50 + [I]), the D041 Emax conversion and the EC50 conversion are unchanged.
2. **Frozen input.** The file `tripwire-route-2-pk-and-fda-tables.md` (SHA-256 `f924084f0031ed7931000439a9da54953cae21dec71d05ea185d71189af25bc7`) is the frozen input: per-drug representative labeled regimen, total parent-drug plasma Cmax, fraction unbound (fu) and derived unbound Cmax, with per-cell provenance. The file is held outside the repository; it is to be copied into the repository by a later approved step. Status (2026-12-11): the file was copied into the repository at `analysis/gui_route2_pk_inputs_20261211/tripwire-route-2-pk-and-fda-tables.md`, and the SHA-256 of the repository copy was verified identical to the pinned hash `f924084f0031ed7931000439a9da54953cae21dec71d05ea185d71189af25bc7`. Every value is frozen as recorded, with no re-derivation, substitution, dose scaling or different rounding.
3. **Freeze choices.**
   - Fluoxetine fu = 0.055 (standard-binding proxy).
   - Levetiracetam fu = 0.966 (serum-study value).
   - The three drugs with a ranged Cmax resolve to a scalar unbound Cmax by geometric mean: ritonavir 0.01259, clarithromycin 0.40588 and fluconazole 2.38946 ug/mL.
   - Ritonavir displays a dual signal: an inhibition exposure multiple plus an induction annotation.
4. **Unit conversion.** uM = ug/mL x 1000 / parent molecular weight (g/mol), parent compound only, never the salt.
5. **FDA inducer classes.** The reference file lists the FDA clinical CYP3A inducer classes: rifampin, carbamazepine and phenytoin are strong index inducers; the other twelve panel drugs are unlisted. Unlisted does not mean non-inducer.
6. **Superseded proposal.** The earlier induction tier boundaries (50, 20 and 5 percent of the rifampin response at 1 uM) were proposed without a source and were never frozen. They are superseded once new cutoffs are frozen.

## Not authorized

- setting the new induction tier cutoffs;
- any display change before the ranking has been reviewed;
- re-deriving, substituting, dose-scaling or re-rounding any frozen value;
- treating an unlisted drug as a non-inducer;
- freezing the exposure-multiple tier boundaries or the fm table;
- any change to PXR-005 models, checkpoints or outputs;
- any claim of clinical validation.

## Governing principle

The induction score is computed at each drug's own frozen unbound plasma exposure against rifampin, with every input traceable to a recorded source, and tier cutoffs are fixed only from a sourced basis after the ranking is reviewed.

---

# D045 — GUI Induction Tier Rule: Strong-Induction Edge Set by the Weakest FDA Strong Index Inducer (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved and frozen as a rule, not as a number. Moderate and weak induction tiers remain unset.

## Decision and scope

Context: D042, D044 and `notes/Tripwire_CYP_013.md`.

1. **Rule.** The strong-induction tier edge is the lowest relative induction score (the D044 score: induction response at each drug's frozen unbound Cmax, rifampin anchored at 100 percent) among the three FDA-classified strong CYP3A index inducers: rifampin, carbamazepine and phenytoin.
2. **Current value.** In the current ranking the edge is phenytoin at 11.8 percent. The value is computed from the anchor and the scores and moves with them if the scores change. It is not a frozen constant.
3. **Tiers.** At or above the edge, a drug receives a strong-tier induction flag. Below the edge, a drug receives no induction flag and no moderate or weak tier. Moderate and weak tiers remain unset until route 1 calibration maps scores to the FDA AUC-decrease definitions.
4. **Display.** The induction scores remain visible in the detail tab for all drugs.
5. **Superseded proposal.** The earlier induction cutoffs of 50, 20 and 5 percent, which were never frozen, are replaced by this rule. This completes the cutoff step left open in D044 for the strong tier only.
6. **Consequence.** Ritonavir (0.94 percent) receives no induction flag; its card shows inhibition only, with the induction score visible in the detail tab. Carbamazepine and phenytoin receive strong-tier induction flags.
7. **Unchanged.** The victim exposure multiple, the inhibition concentration (fixed 1 uM) and the exposure-multiple tiers are unchanged.

## Not authorized

- any other induction cutoff;
- moderate or weak induction tiers;
- setting or tuning the edge from the gap between panel drugs or to fit the panel;
- changing the exposure-multiple tiers, the fm table or the fixed 1 uM inhibition concentration;
- any change to PXR-005 models, checkpoints or outputs;
- any claim of clinical validation.

## Governing principle

The strong-induction edge is defined by the weakest drug that FDA classifies as a strong index inducer, never by the panel being displayed.

---

# D046 — GUI FDA CYP3A Inhibitor and Inducer Classes Frozen as a Hash-Pinned Label Reference (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved and frozen as a label reference table. The table is not an input to any score.

## Decision and scope

Context: D044, D045 and `notes/Tripwire_CYP_013.md`.

1. **Reference table.** The FDA CYP3A inhibitor and inducer classes for the 15 panel drugs are frozen as a hash-pinned reference with the same provenance standard as the route-2 file: verbatim cells, table, page title and page date. Files: `analysis/gui_fda_cyp3a_classes_20261211/fda-cyp3a-inhibitor-inducer-classes.md` (SHA-256 `cd8dcea7a635077fc18bfe55a9dbc8a0dd188bb142b7e2d67e451fb4e666d73f`) and `analysis/gui_fda_cyp3a_classes_20261211/fda_cyp3a_classes.csv` (SHA-256 `fe3b7fb8bdf6b131091c1c6384abcbd861cc5514fa50c57327a710d8670242b8`). The pin is `FDA_CYP3A_CLASSES` in `gui_backend/config.py`.
2. **Sources.** The FDA examples page, Table 1 (content current as of 05/29/2026), and FDA index tables 2-2 and 2-3 (content current as of 06/05/2023).
3. **Classes.** Strong inhibitors: clarithromycin, itraconazole, ritonavir. Moderate inhibitors: erythromycin, verapamil, fluconazole. Weak inhibitor: fluvoxamine. Strong inducers: rifampin, carbamazepine, phenytoin. Not listed for CYP3A: fluoxetine, paroxetine, mirabegron (CYP2D6 listings only), levetiracetam, pregabalin. Not listed does not mean a confirmed non-inhibitor or non-inducer.
4. **Recorded conflict, unresolved.** Fluvoxamine is weak for CYP3A in the examples table (the newer page), while the index-table footnote (a) calls it a moderate CYP3A inhibitor and examples-page footnote 8 reports a more than 2-fold AUC increase of sensitive CYP3A substrates. It is recorded as weak per the newer table, with the conflict flagged.
5. **Read method.** The cells were read through an automated page reader and were not independently re-checked against the rendered pages.

## Not authorized

- use of the table as an input to any score, tier or flag;
- treating a not-listed drug as a confirmed non-inhibitor or non-inducer;
- resolving the fluvoxamine conflict by choice of either class;
- any change to PXR-005 models, checkpoints or outputs, or to any training, model code or weights;
- any claim of clinical validation.

## Governing principle

The FDA class table is a frozen, source-traceable label reference used for comparison only, and never feeds a score.

---

# D047 — GUI Label-Versus-Card Comparison Kept as a Standing Test That Pins All Outcomes (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved. The comparison is descriptive and is not validation.

## Decision and scope

Context: D045, D046 and `notes/Tripwire_CYP_013.md`.

1. **Standing test.** The comparison of the one-drug cards against the D046 FDA CYP3A labels is kept as `gui_backend/tests/test_fda_label_comparison.py`. It pins the full set of outcomes openly, in both directions, so the test fails on any change until the record is updated on purpose.
2. **Recorded inhibition outcomes.**
   - Four misses (cards show no CYP3A inhibition): clarithromycin (FDA strong), erythromycin (moderate), fluconazole (moderate), fluvoxamine (weak).
   - Two under-tiers: itraconazole and ritonavir (FDA strong; cards MODERATE at 2.18x and 2.03x).
   - One over-tier: verapamil (FDA moderate; card HIGH RISK via the TDI route-out).
   - Two flagged drugs FDA does not list for CYP3A: paroxetine and mirabegron (HIGH RISK via TDI; FDA lists them for CYP2D6).
   - Six matches.
3. **Recorded induction outcomes.** Rifampin, carbamazepine and phenytoin are flagged strong; the twelve other drugs are unflagged. The match is circular for the three defining drugs, because the D045 edge is defined from them. The independent part is that none of the twelve reaches the edge.
4. **Test status.** gui_backend suite 83 passed; pxr suite 151 passed.

## Not authorized

- relaxing the pinned outcomes to make the test pass without updating the record on purpose;
- changing any tier, cutoff, fm value or the fixed inhibition concentration to alter an outcome;
- describing the comparison as validation of any score;
- any change to PXR-005 models, checkpoints or outputs.

## Governing principle

Agreement and disagreement with FDA labels are reported openly and held in a test, so no change to either side occurs silently.

---

# D048 — GUI Strong-Induction Edge Confirmed Wired as Frozen (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Confirmation only. D045 remains the governing decision; no new cutoff is introduced.

## Decision and scope

Context: D045 and `notes/Tripwire_CYP_013.md`.

1. **Confirmation.** The D045 rule is wired as frozen: strong tier at or above the lowest score among rifampin, carbamazepine and phenytoin (currently phenytoin, 0.1181, about 11.8 percent; rifampin 100 percent); no moderate or weak tiers; no flag below the edge; scores for all drugs visible in the detail tab.
2. **Check.** On 2026-12-11, against the built verdicts, the drugs flagged strong are rifampin, carbamazepine and phenytoin only. The next highest score is levetiracetam at 8.67 percent, below the edge.

## Not authorized

- any new or changed induction cutoff;
- moderate or weak induction tiers;
- any change to PXR-005 models, checkpoints or outputs.

## Governing principle

The strong-induction edge is the rule of D045 applied unchanged to the current scores.

---

# D049 — GUI Inhibition Limitation Documented Wherever the Demo States Its Scope (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved for the documentation note only. The label-anchored freeze cycle is planned and is not designed or approved.

## Decision and scope

Context: D042, D045, D047 and `notes/Tripwire_CYP_013.md`.

1. **Limitation stated.** Inhibition flags run at a fixed concentration (1 uM) with fm = 1 and uncalibrated exposure-multiple tiers. A label-anchored freeze cycle is planned.
2. **Placement.** The statement appears in `README.md` (GUI section), in the `gui_backend/verdict.py` module docstring, and in the verdicts meta field `inhibition_limitation` (`verdict.INHIBITION_LIMITATION`).
3. **Test.** `test_inhibition_limitation_is_stated_where_scope_is_stated` checks the statement.

## Not authorized

- any change to the exposure-multiple tiers, the fm table or the fixed inhibition concentration;
- design or execution of the label-anchored freeze cycle;
- any change to PXR-005 models, checkpoints or outputs;
- any claim of clinical validation.

## Governing principle

A known limitation of the inhibition flags is stated wherever the demo states its scope.

---

# D050 — GUI Exposure-Multiple Tier Boundaries Frozen as Working Values (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved and frozen as working values for the GUI backend and results screen only. The boundaries are not calibrated against clinical data.

## Decision and scope

Context: D040, D047, D049 and `notes/Tripwire_CYP_013.md`.

1. **Tier boundaries.** The exposure-multiple tiers of the non-TDI card are frozen as currently coded in `gui_backend/verdict.py`:
   - HIGH at an exposure multiple of 5.0 or more, or 0.2 or less;
   - MODERATE at 2.0 or more, or 0.5 or less;
   - LOW between the MODERATE boundaries and the no-effect band;
   - NO MEANINGFUL DDI from 0.8 to 1.25 inclusive.
2. **Basis.** The 1.25, 2 and 5 edges and their reciprocals follow the fold-change convention used by FDA to classify CYP inhibitors: weak at least 1.25-fold and under 2-fold, moderate at least 2-fold and under 5-fold, strong at least 5-fold. The values are frozen as written.
3. **No output change.** The freeze fixes values already in use; no card output changes.
4. **Implementation.** The constants are renamed from proposed to frozen in the `gui_backend/verdict.py` comments and in the verdicts meta key (`tiers_proposed_not_frozen` renamed `tiers_frozen`), in the `gui_backend/config.py` comment, in the detail-tab note in `gui/index.html`, and in `README.md`. gui_backend suite: 83 passed.
5. **Known consequence.** As recorded in D047, with these tiers, the fixed 1 uM inhibition concentration and fm = 1, itraconazole (2.18x) and ritonavir (2.03x) read MODERATE against FDA strong, and four FDA-listed inhibitors read no meaningful DDI. The cause has not been isolated.

## Not authorized

- changing these tiers to fix label disagreements outside the planned label-anchored freeze cycle, which is not yet designed or approved;
- changing the fm table or the fixed 1 uM inhibition concentration;
- any claim of clinical validation;
- any change to PXR-005 models, checkpoints or outputs.

## Governing principle

The tier boundaries are held as named frozen constants and are changed only by a new decision record.

---

# D051 — GUI Composite Verdict Line Restored in the Center Header of Every Pair View (GUI backend and results screen only)

**Decision date:** 2026-12-11

**Status:** Approved for the GUI backend and results screen only.

## Decision and scope

Context: D042, D043, D045, D050 and `notes/Tripwire_CYP_013.md`.

1. **Composite line.** A composite verdict line is shown in the center header of every pair view. Under the frozen design, victim-direction information appears exactly once, as this line; the per-drug flags remain perpetrator-direction only.
2. **Relation to the earlier removal.** This reverses the removal of the center verdict box made earlier on 2026-12-11 for reasons of clutter. The element removed then was a different, larger box. The pair title line is unchanged.
3. **Driver.** The line is driven by the two perpetrator directions (raises, lowers, both, none). A direction of none, including any victim not cleared by CYP3A4 (rifampin), is not a direction.
4. **Wording rules.**
   - The same direction on both drugs gives one combined verdict, for example "Mutual CYP3A4 inhibition: each drug raises the other's exposure." and "Mutual PXR induction: each drug lowers the other's exposure."
   - Opposing or mixed directions give a two-clause verdict naming each drug, for example "Itraconazole raises Carbamazepine's exposure by CYP3A4 inhibition; Carbamazepine lowers Itraconazole's exposure by PXR induction."
   - Exactly one active direction gives a one-way verdict, for example "One-way PXR induction: Rifampin lowers Itraconazole's exposure."
   - No direction gives "NO INTERACTION PREDICTED".
5. **Wording provenance.** The one-way wording and the PXR induction mutual wording follow the stated pattern and are not otherwise specified.
6. **Implementation.** `verdict.composite_line` and a `composite` field on `pair_verdict` in `gui_backend/verdict.py` (the older `text` field is unchanged and not displayed); the element `pairComposite` in the `liverTop` header of `gui/index.html`, filled by `renderComposite` when the pair loads; `README.md` updated.
7. **Tests.** gui_backend suite: 91 passed, including `test_composite_line_follows_the_two_perpetrator_directions`, `test_every_pair_view_gets_a_composite_line_and_victim_direction_appears_once`, and `test_pair_screen_renders_the_composite_line_in_the_centre_header` (runs the page's own `renderComposite` on real pair verdicts under node). Browser check in mock mode (itraconazole with carbamazepine): the line renders in the center header.

## Not authorized

- changing any flag sentence structure, tier or cutoff;
- any change to PXR-005 models, checkpoints or outputs;
- any claim of clinical validation.

## Governing principle

Victim-direction information is shown once per pair view, as the composite line, and is derived only from the two perpetrator directions.

## Dated note (2026-12-11), not an edit to any earlier entry

1. **README wording on CYP blind-set labels.** The `README.md` sentence about the CYP blind-set labels was reworded on 2026-12-11 because it described the labels as unreleased. The records show that OpenADMET released the test labels on 2026-11-04 (D039 fact paragraph) and that the unblinded release is preserved at `cyp/data/openadmet_unblinded_release_2026-11-06/`. The README now states that no challenge score is reported.
2. **Unresolved conflict between records (not resolved here).** D039 states that the inhibition and PXR labels were used in earlier one-shot scoring, as recorded. The D007 closure text and `notes/Tripwire_CYP_003.md` line 492 state that the frozen 750-compound prediction artifact has not been scored. No scoring result for the 750-compound direct-inhibition predictions was found in the notes. Both statements are preserved and the conflict remains unresolved.

---

# D052 — CYP Substrate Classifier Addition: Isoforms and Canonical Data Sources (CYP arm, additive)

**Decision date:** 2026-12-11

**Status:** Approved for the data-source question only; the dataset question is closed. The benchmark contract and the split are pending and not decided.

## Decision and scope

Context: `notes/Tripwire_CYP_014.md`.

1. **Addition.** A CYP substrate classifier is added to the CYP arm as an additive component, one classifier per isoform, for four isoforms: CYP1A2, CYP2C9, CYP2D6 and CYP3A4.
2. **One canonical source per isoform, no blending of sources.**
   - CYP2C9, CYP2D6 and CYP3A4: the TDC Carbon-Mangels substrate datasets, pinned. Files are in `cyp/data/tdc_cyp_substrate_carbonmangels_2026-12-11/`. Harvard Dataverse dataset version id 501722. SHA-256: CYP2C9 `a4b3d458cbca8cb74850464b15d5ab1f64787ea346cc38eedae29a388412f041`; CYP2D6 `6eab25986d9a65595140447940f46d134ffd6c7c3fca3f25b5aaabcc30aa57d5`; CYP3A4 `678341b7e40630a70b4e38b20e22dc73fbd8aff13fdd32cd7f6d702b62b5005e`.
   - CYP1A2: Ni et al. 2025 (Scientific Data), Figshare article 26630515.
3. **Reason for the split of sources.** TDC provides no CYP1A2 substrate set. The original Carbon-Mangels paper could not be read (publisher access blocked), so whether it holds a CYP1A2 set is unverified.
4. **Alternative considered and not chosen.** For CYP1A2, the CYPstrate core set (Tian et al. plus Hunt et al.; 296 substrates, 1,428 non-substrates; CC BY 4.0).
5. **License note.** The Ni et al. article is CC BY-NC-ND 4.0. The license of the Figshare dataset is unconfirmed.
6. **Closure.** The dataset question is closed by this decision.

## Intended plan (plan only, not a decision)

LightGBM against the existing Chemprop/CheMeleon encoder architecture as challenger; per-isoform AUPRC; comparison on the development matrix only; the winner receives one final test evaluation.

## Not authorized

- the benchmark contract and the split, which require a separate decision before anything trains;
- any training, run or Slurm submission;
- blending of sources within an isoform;
- use of the CYPstrate core set for CYP1A2 without a new decision;
- any change to the frozen CYP inhibition partition, D039 sealed material, PXR-005 models, checkpoints or outputs.

## Limitations

The Ni et al. CYP1A2 data are not yet pinned or cross-checked; pinning and cross-check are pending and will be reported separately in the session log.

## Governing principle

Each isoform has exactly one canonical, pinned source, and the dataset choice is changed only by a new decision record.

## Amendment 1 (2026-12-11): license accepted and challenger architecture pinned

1. **License.** The Ni et al. 2025 CYP1A2 dataset (Figshare article 26630515 version 4; dataset license unset; article CC BY-NC-ND 4.0) is acceptable for this academic use. This closes the license item stated under Limitations and in D053.
2. **Challenger architecture.** The challenger is one Chemprop head on the frozen updated-T121 encoder (D054 Amendment 1) with four masked outputs, one per isoform (CYP1A2, CYP2C9, CYP2D6, CYP3A4), not four separate heads. The label sets are too small to support separate heads, and the shared head keeps cross-isoform signal.
3. **Per-isoform comparison.** Races and the sealed test remain per isoform. Each isoform's challenger score is taken from its own output of the shared head and compared against that isoform's LightGBM baseline. Ties go to LightGBM. The encoder stays frozen and not fine-tuned. Labels per isoform keep one canonical source each, as stated above.
4. **Logistic and LightGBM setups.** These follow the setups established in the TDI work (D038, `tdi_head_config_v3` and the race config). Their exact role in this benchmark is to be defined in the contract.
5. **Relation to D054.** The D054 Amendment 1 phrase "a head on fixed embeddings, one per isoform" is superseded by item 2 of this amendment.
6. **Pending, not decided.** The shared-head hyperparameters and training recipe; the split construction (a shared head implies one partition over the union of compounds, which is not yet approved); the role of the logistic arm; the member-to-checkpoint mapping; the rest of the contract. (Items 7 and 8 below resolve the role of the logistic arm and the tie rule.)

No training, run or Slurm submission is authorized.

7. **Logistic arm (2026-12-11 sub-item).** The logistic arm is a competing arm in the race and is not dropped. Logistic regression on the frozen embedding is a third arm alongside the LightGBM baseline and the shared Chemprop head, following the same setup as the TDI work (D038). This resolves the role of the logistic arm left to the contract in item 4.
8. **Tie-breaking (2026-12-11 sub-item).** Any tiebreaker in the race goes to the simpler model. This supersedes the wording in item 3 that ties go to LightGBM, for the race.
9. **Pending after items 7 and 8.** The exact arm list and simplicity order; the shared-head hyperparameters and training recipe; the shared union split construction; the member-to-checkpoint mapping; the rest of the contract. No training, run or Slurm submission is authorized. D055 resolves these pending items (arm list and simplicity order, shared-head recipe, shared union split, member-to-checkpoint mapping, rest of the contract).

---

# D053 — CYP Substrate Classifier Addition: CYP1A2 Re-Split, Per-Isoform Winner Selection and Dropped Unparsed Rows (CYP arm, additive)

**Decision date:** 2026-12-11

**Status:** Approved for the three items below only. The remainder of the benchmark contract and split proposal is pending and not decided.

## Decision and scope

Context: D014, D052 and `notes/Tripwire_CYP_014.md`.

1. **CYP1A2 re-pooled and re-split.** The provided train and test files of Ni et al. 2025 (Figshare article 26630515 version 4) are re-pooled and re-split by the project's own split; the provided partition is not used. The split follows the scaffold-grouped approach of D014. Its exact construction is part of the pending split proposal.
   - Basis (illustrative, scratchpad check `nn.py`; Morgan radius 2, 2048 bits): the provided test rows are structurally close to the provided training rows, with median nearest-neighbor Tanimoto 0.56, 27% with a neighbor at or above 0.7, and 65% sharing a Bemis-Murcko scaffold with training. A scaffold-grouped holdout of the same pooled data gives median 0.39, 10% and 0%.
   - The provided files also share 4 compounds and differ in prevalence (24.5% positive in train, 16.2% in test).
2. **Winner selection per isoform.** For each isoform, the winner between LightGBM and the Chemprop/CheMeleon challenger is chosen on that isoform's own development-matrix AUPRC.
3. **Unparsed CYP1A2 rows dropped.** The 61 CYP1A2 rows that fail RDKit parsing (all Holmer, all non-substrates, acyl-CoA-type phosphorus-hydride SMILES) are dropped, leaving 2,280 parsed rows with 546 positives.

## Pending, not decided

- the remainder of the benchmark contract and split proposal as presented: single-task models per isoform; LightGBM on Morgan ECFP4 2048 with the arm3 settings; Chemprop 2.3.1 with the pinned D022 CheMeleon encoder and recipe plus a classification head, inner validation 17.65%; collapse of same-label duplicate InChIKeys and removal of conflicting-label pairs; scaffold-grouped 20% test holdout; 5x5 grouped cross-validation development matrix times 3 seeds (75 members per isoform); tie resolved to LightGBM; one sealed test scoring for each winner; local timing before any production run;
- whether the unconfirmed license of the Ni et al. dataset (article CC BY-NC-ND 4.0, Figshare license null) is acceptable.

## Not authorized

- any training, run or Slurm submission;
- any element of the pending contract and split proposal;
- any change to D052, the frozen CYP inhibition partition, D039 sealed material, or PXR-005 models, checkpoints or outputs.

## Governing principle

CYP1A2 is evaluated on a project-constructed scaffold-grouped split, not on the provided partition, and each isoform's winner is chosen on its own development evidence.

---

# D054 — CYP Substrate Classifier Addition: Challenger Uses the Frozen Pretrained CheMeleon Encoder (CYP arm, additive)

**Decision date:** 2026-12-11

**Status:** Approved for the challenger encoder choice only. The head type and settings and the rest of the contract are pending and not decided.

## Decision and scope

Context: D022, D052, D053 and `notes/Tripwire_CYP_014.md`.

1. **Frozen encoder.** The challenger encoder for the CYP substrate classifier is the pretrained CheMeleon encoder used frozen. The encoder is not fine-tuned. The encoder is pretrained on general chemistry and the substrate datasets are too small to fine-tune it.
2. **Challenger form.** The challenger is a head trained on fixed pretrained-CheMeleon embeddings, one per isoform.
3. **Consequences.**
   - No encoder is fine-tuned for any substrate model.
   - The D022 fine-tuning recipe (encoder learning rate, Noam schedule, dropout, batch size) does not apply to this arm.
   - The updated-T121 inhibition-trained encoder and any inhibition-trained weights are not used, so no inhibition labels enter the substrate models.
   - Existing encoders, checkpoints and heads (inhibition, TDI, PXR) are untouched.
4. **Relation to the pending contract.** This supersedes the challenger recipe previously proposed in the pending contract (full fine-tune with D022 settings), which was not approved.

## Pending, not decided

- the head type and its settings;
- the rest of the contract as previously presented: split construction, development matrix, tie rule, one sealed test scoring per isoform winner, local timing before any production run;
- whether the unconfirmed license of the Ni et al. dataset is acceptable (see D053).

## Not authorized

- any training, run or Slurm submission;
- fine-tuning of any encoder for this arm;
- use of inhibition-trained weights in any substrate model;
- any change to D022, D052, D053, the frozen CYP inhibition partition, D039 sealed material, or PXR-005 models, checkpoints or outputs.

## Governing principle

The substrate models use only the frozen pretrained CheMeleon encoder, so no inhibition labels enter them. (Superseded by Amendment 1 below.)

## Amendment 1 (2026-12-11): challenger encoder is the frozen updated-T121 encoder

This amendment supersedes the wording above that the challenger encoder is the pretrained CheMeleon encoder used frozen, that no inhibition-trained weights are used, and that no inhibition labels enter the substrate models (decision item 1, the first and second consequences of item 3, the Not authorized item on inhibition-trained weights, and the governing principle). The earlier wording misstated the intent. All other text of D054 stands.

1. **Challenger encoder.** The challenger encoder is the frozen updated-T121 encoder (D015; the production inhibition encoder; 150 member checkpoints from the 5 x 10 x 3 matrix; embedding dimension 600), with the encoder TDI head (D038) used frozen.
2. **No fine-tuning.** The encoder is not fine-tuned on substrate data. The reason is unchanged: the substrate sets are too small to fine-tune an encoder.
3. **Not used.** The D022 CheMeleon fine-tuned encoder (not preferred per D023) is not used. The D022 fine-tuning recipe does not apply.
4. **Challenger form.** The challenger remains a head on fixed embeddings, one per isoform. (The phrase "a head on fixed embeddings, one per isoform" is superseded by the D052 Amendment 1 architecture: one shared head with four masked outputs.)
5. **Untouched.** Existing encoders, checkpoints and heads (inhibition, TDI, PXR) are untouched and hash-verified.
6. **Noted consequences (not decisions).**
   - The encoders were trained on inhibition labels for the training pool, which overlaps about 90 to 140 substrate compounds per isoform, including some in the pool's spent internal-test partition. This is representation overlap, not substrate-label leakage. The report will give a with-overlap versus without-overlap AUPRC diagnostic.
   - The comparison is inhibition-pretrained embeddings versus a Morgan fingerprint, not a pure model-class comparison.
   - The mapping of the substrate development-matrix members (5 x 5 x 3 = 75) to the 150 checkpoints requires a fixed rule in the pending split proposal.
7. **Pending, not decided.** Head type and settings (L2 logistic proposed; LightGBM fixed versus matching grid); the rest of the contract; the Ni et al. dataset license question; the member-to-checkpoint mapping.

No training, run or Slurm submission is authorized.

Governing principle as amended: the substrate challenger uses the frozen updated-T121 encoder without fine-tuning on substrate data, and the overlap with the inhibition training pool is reported by diagnostic rather than assumed absent.

---

# D055 — CYP Substrate Classifier Benchmark Contract (CYP arm, additive)

**Decision date:** 2026-12-11

**Status:** Approved as the benchmark contract and split plan. Approved scope is writing the code, config, tests and split artifacts. No run is authorized.

## Decision and scope

Context: D014, D015, D022, D038, D052 (with Amendment 1), D053, D054 (with Amendment 1) and `notes/Tripwire_CYP_014.md`. This decision resolves the items left pending in D052 Amendment 1 item 9: arm list and simplicity order, shared-head recipe, shared union split, member-to-checkpoint mapping and the rest of the contract.

### 1. Arms (per-isoform winners among four)

- **A.** L2 logistic regression on the frozen updated-T121 embedding (D038 setup): standardized inputs, no class weights, max_iter 100, tol 1e-8, unpenalized intercept; l2 grid {0.1, 1, 10, 100, 1000, 10000} chosen per isoform by mean per-member validation AUPRC, tie to the larger l2.
- **B.** LightGBM on Morgan ECFP4 (radius 2, 2048 bits, `cyp/scripts/ecfp4.py`) with the TDI arm3 settings: objective binary, 300 trees, learning rate 0.03, 15 leaves, max_depth 4, min_child_samples 20, subsample 0.8 with frequency 1, colsample_bytree 0.3, reg_lambda 5.0, deterministic, no early stopping.
- **C.** LightGBM on the frozen embedding with the TDI arm2 settings.
- **D.** The shared Chemprop head with four masked outputs on the frozen updated-T121 encoder (D052 Amendment 1).
- The TDI arm1 balanced-class-weight logistic is not used.
- **Simplicity order for any tie (simpler wins):** A, then B, then C, then D.
- **Selection:** per isoform, the mean over members of per-member validation AUPRC on the development matrix, using that isoform's labeled compounds only. AUPRC minus prevalence is also reported. Development numbers are selection-biased (best of grid and best of arms); the sealed test score is the unbiased figure.

### 2. Data and split

- One table over the union of the four canonical sources (D052): CYP2C9, CYP2D6 and CYP3A4 from TDC Carbon-Mangels; CYP1A2 from Ni et al. version 4 with the 61 unparseable rows dropped (D053). The unit of identity is the InChIKey connectivity block. One canonical source per isoform.
- Same-label duplicate structures collapse to one row. Conflicting-label duplicate pairs are dropped within an isoform and counted.
- One scaffold-grouped partition over the union (Bemis-Murcko, no chirality; groups sharing a connectivity block stay together; D014 approach; shared-partition precedent: the D007 inhibition arm over the pooled 4,905 compounds). About 20 percent of small scaffold groups form the sealed test holdout. The remainder is the development set, with 5 repetitions of 5-fold grouped cross-validation times 3 seeds, 75 members per isoform. No label-based stratification or balancing.
- Illustrative feasibility (scratchpad `union.py`, not frozen): 2,521 union compounds in 1,267 scaffold groups. Collapsed isoform sizes (positives): CYP1A2 2,264 (534), CYP2C9 666 (141), CYP2D6 663 (190), CYP3A4 667 (354). Test about 505 compounds. Smallest validation-fold positives over 200 random draws (worst, median): CYP1A2 26 and 55, CYP2C9 4 and 12, CYP2D6 3 and 14, CYP3A4 11 and 32. CYP2C9 and CYP2D6 folds are noisy; the standard deviation across members is descriptive only.
- Dated note (2026-12-11), within the scope of this decision: the split produced by the 2026-12-11 split run is kept as is, including the 178-compound benzene scaffold group remaining whole in development (one validation fold per repetition holds it). No finer grouping is used. The frozen config and the four split artifacts remain as hashed (`notes/Tripwire_CYP_014_supporting.md`).
- Alternatives considered and not adopted: independent per-isoform splits (cross-isoform leakage through a shared head); independent splits with a leak purge (loses training data); a label-stratified shared split (violates the no-label-balancing rule); separate heads (rejected earlier, D052 Amendment 1).

### 3. Shared head recipe (arm D)

Head width, depth and dropout are read from the frozen updated-T121 config. Loss is masked binary cross-entropy over the four outputs. Optimizer is Adam with the updated-T121 head schedule. Early stopping uses an inner validation slice of 17.65 percent of training groups, with macro AUPRC over the isoforms labeled in that slice. Exact values are read from the frozen file in implementation and reported.

### 4. Member-to-checkpoint rule

Substrate member (repetition r, fold f in 1 to 5, seed s) uses the original updated-T121 cell with the same repetition, fold index and seed (75 of the 150 checkpoints). Arms A, C and D use that cell's embedding; arm B has no encoder. The rule is written in the frozen config and checked against the cell manifest. Encoder state hashes are checked before and after, with the TDI reference gate carried over.

### 5. Test, diagnostic and timing

- Each isoform's winning arm scores the sealed test partition once, as a 75-member ensemble mean. Arm D trains once and all four outputs come from the same models. The test partition stays unloaded until the winners are frozen.
- Dated note (2026-12-11), within the scope of this decision: the per-isoform winners of the development race, selected by the rule set before the race, are frozen in `cyp/artifacts/d055_substrate/substrate_winners_v1.json` (SHA-256 `58f037ee59f196656be67af7b671790008b20b7ba6bf9ac7803705157a8bd539`), with each winning model stated by name. CYP1A2, CYP2D6 and CYP3A4: arm C, a LightGBM classifier on the 600-dimensional frozen updated-T121 encoder embedding (TDI arm 2 parameters, 300 trees). CYP2C9: arm B, a LightGBM classifier on Morgan ECFP4 fingerprints (radius 2, 2048 bits; TDI arm 3 parameters, 300 trees). The file does not authorize test scoring.
- Pool-overlap diagnostic: AUPRC with and without compounds overlapping the inhibition pool.
- Timing: one member is timed locally and interactively on CPU, never through Slurm, and extrapolated to 75 members against any requested wall time, with hash verification of code and inputs before any production submission. The frozen config and fold assignments receive hashes before any fit.

## Authorized

Writing the code, config, tests and split artifacts, and preparing the commands for local timing.

## Not authorized

- any run, execution or Slurm submission;
- reading any TDI label file;
- any change to existing encoders, checkpoints or heads;
- any change to D052, D053 or D054;
- scoring the test partition before the winners are frozen.

## Governing principle

Each isoform's winner is chosen on its own development evidence from a single shared partition, with ties to the simpler arm, and the sealed test partition is scored once per winner.

---

# D056 — P-glycoprotein Inhibition Head for the CYP Arm on a Frozen Updated-T121 Encoder (CYP arm, additive, exploratory branch)

**Decision date:** 2026-12-11

**Status:** Approved. Authorized scope is the data pull and pin, the structure-only cross-check, writing the code, config and tests, the split run, local timing and the development race. The winners freeze and exactly one sealed test scoring, and the one flag-line addition after the sealed test, are authorized as later steps, each taken separately and explicitly. No Slurm submission is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D014, D015, D038, D039, D051, D052, D055 and `notes/Tripwire_CYP_015.md`. This decision adds a perpetrator-side P-glycoprotein (P-gp) inhibition head to the CYP arm on the frozen updated-T121 encoder, following the D055 contract.

### 1. Data

- Source: TDC Pgp_Broccatelli (1,212 compounds, binary P-gp inhibition), pulled by the CYP-014 procedure (PyTDC/Dataverse). The version identifier is pinned and the file SHA-256 is hashed (PROVENANCE.txt, SHA256SUMS).
- Hygiene as D055: unparseable rows are dropped; same-label duplicate InChIKeys are collapsed; conflicting-label pairs are dropped and counted. The unit of identity is the InChIKey connectivity block.
- Structure-only cross-check (exact, canonical, full InChIKey, connectivity block) against: the 4,905-compound inhibition pool; the 750 challenge structures; the PXR training and blinded structure files; the four substrate sources (D052); the TDI training file (SMILES column only); and the 15-drug panel (`analysis/gui_panel_heads_20261210/panel_heads.csv`). No TDI test label file is read (D039). Panel drugs found in the P-gp data are reported as training overlap, not as validation.

### 2. Split

The split mirrors D055: Bemis-Murcko scaffold groups (no chirality); groups sharing a connectivity block stay together; groups of at least 8 go to development; about 20 percent of small groups form the sealed test holdout; no label-based stratification. Development is 5 repetitions of 5-fold grouped cross-validation times 3 seeds, 75 members. A fold-support check stops the run if any development validation fold lacks a class. The config and fold assignments are hashed before any fit. Seeds are dates, not tuned, and are set in the frozen config.

### 3. Arms and metric

D055 lettering is kept.

- **A.** Logistic regression on the frozen updated-T121 embedding with balanced class weights. The L2 grid and selection are as D055 arm A; the setup is otherwise D038.
- **B.** LightGBM on Morgan ECFP4, radius 2, 2048 bits (TDI arm3 settings, unweighted).
- **C.** LightGBM on the 600-dimensional frozen embedding (TDI arm2 settings, unweighted).
- **D (challenger).** A single-output Chemprop head on the frozen updated-T121 encoder; head recipe as D055 section 3 with one output.
- **Member-to-checkpoint rule:** as D055 section 4. P-gp member (r, f, s) uses the updated-T121 cell with the same repetition, fold and seed; encoder state hashes are checked before and after; the reference gate applies.
- **Metric:** mean per-member validation AUPRC is primary, with prevalence reported beside it; AUPRC minus prevalence is also reported. A tie goes to the simpler arm in the order A, B, C, D. Development numbers are selection-biased; the sealed test score is the unbiased figure.

### 4. Encoder and fine-tune branch

The encoder is frozen with no fine-tuning. A fine-tune branch opens only if the frozen-encoder arms (A, C and D) lose to the ECFP4 baseline (arm B) on mean development AUPRC. In that case the result is reported and work stops; opening the branch is a separate decision.

### 5. Winners and test

The winners config is frozen first, with the arm-to-model mapping written inside the file, hashed, and read back. Exactly one sealed test scoring follows, as a 75-member ensemble mean. One member is timed locally and interactively on CPU, extrapolated to 75 members against the requested wall time, before any production run; nothing is benchmarked through Slurm; code and inputs are hash-verified before any production submission.

### 6. Threshold

The threshold is chosen on development only and favors precision on the inhibitor call, so that the demonstration shows fewer flags, each defensible. Each development compound's score is the mean, for the winning arm, over the 15 members that held it out (5 repetitions times 3 seeds). The threshold is the lowest score threshold at which pooled development precision on the inhibitor call is at least 0.85. Recall at that threshold is reported. If recall is below 0.20, the work stops and escalates for a decision instead of relaxing the rule. The threshold is recorded in this decision entry as a dated note before the sealed test. The test reports precision and recall at the frozen threshold once, with no retuning. Alternative considered and not adopted: maximizing F0.5 (no explicit target; less direct guarantee).

### 7. Flag integration (applied only after the sealed test, as its own step)

One new mechanism line, "P-glycoprotein inhibition", is added to the frozen flag template, perpetrator side only, with the wording "Possibly raises [counterpart]'s exposure if it is a P-gp substrate, by inhibiting P-glycoprotein." followed by the timing text used for the CYP inhibition flags. The qualifier "Possibly" is fixed (one threshold, so no graded magnitude tier); no exposure multiple is stated; the line is not part of the direction logic and not part of the composite verdict line. The conditional phrasing is used because no victim-side P-gp substrate labels exist; that dataset search is deferred, not abandoned. This is the one exception, within this decision, to the D051 bar on changing flag sentence structure; D051 is otherwise unchanged.

## Authorized

The data pull and pin; the structure-only cross-check; writing the code, config and tests; the split run; local timing; the development race. Later, in separate explicit steps: the winners freeze, exactly one sealed test scoring, and the flag-line addition after the sealed test.

## Not authorized

- BCRP;
- any change to the gut term or the declared-concentration conventions;
- any merge into main before Stanford finishes grading;
- victim-side P-gp substrate labels;
- any Slurm submission;
- reading any TDI test label file;
- any change to existing encoders, checkpoints or heads;
- any change to D052, D053, D054 or D055;
- scoring the test partition before the winners and the threshold are frozen;
- any fine-tune run.

## Governing principle

The P-gp head is chosen on its own development evidence from a single shared partition, with ties to the simpler arm and a threshold set on development alone, and the sealed test partition is scored once.

## Dated note, 2026-12-11: development threshold recorded (section 6)

The section 6 rule was applied unchanged to the development out-of-fold scores of the race winner, arm C (LightGBM on the 600-dimensional frozen updated-T121 embedding). Each development structure's score is the mean over the 15 members that held it out; 968 development structures (522 positive; prevalence 0.539). Target precision 0.85; recall floor 0.20.

- Result: status ok; no escalation. Threshold 0.4012973786666666; an inhibitor is flagged when the score is at or above it.
- Pooled development precision 0.8501; recall 0.8582; 527 structures flagged; 448 true positives.
- Reason (section 6): the threshold favors precision on the inhibitor call so that the demonstration shows fewer flags, each defensible. It is chosen on development data only; the sealed test was not loaded (`test_file_loaded` false).
- Evidence: `analysis/cyp_015_pgp_threshold_20261211/pgp_threshold_report.json`, SHA-256 `7bd05ec8a13090966d5d31a60751fe8ffb18b6253d03a90c49d2f6a6340febdf`. Inputs: config `62f9b049...`; race validation predictions `431d5dd588cfbfea40b193922485b5be6f8dd1c37eee29ac86cc8a0ea6c100c1`; `pgp_run.py` `894459f5...`; `pgp_data.py` `b81c10db...`.
- Status of the threshold: not yet written into any winners config. The test is not scored. The winners freeze is a separate explicit step.

Observation, not a decision: the rule returns the lowest qualifying threshold, so the result sits at the boundary of the precision target. On the same development scores, higher thresholds give higher precision at lower recall:

| Threshold | Precision | Recall | Flagged |
|---|---|---|---|
| 0.4013 (rule) | 0.8501 | 0.8582 | 527 |
| 0.5 | 0.881 | 0.807 | 478 |
| 0.6 | 0.918 | 0.772 | 439 |
| 0.7 | 0.950 | 0.728 | 400 |
| 0.8 | 0.966 | 0.661 | 357 |

No change to the target has been made. Any change to the target requires an explicit decision.

## Dated note, 2026-12-11: reference-panel face-validity read recorded (evidence for the record, not a re-pick)

A supplied reference panel of 36 drugs (20 labeled inhibitors, 16 labeled clean; file SHA-256 `7847a5be01538c6bc53940b72b2535502b8f58e7fe9da764670bedb548938b6f`) was read against the frozen head as face-validity evidence. The read selects nothing and changes nothing.

Overlap removal. The panel was cross-checked by InChIKey connectivity block (stereo-insensitive, structure only) against `analysis/cyp_015_pgp_split_20261211/compounds.csv`, which has no label column. 17 of 36 panel drugs overlap the P-gp compounds: 8 inhibitors (verapamil, ketoconazole, quinidine, amiodarone, carvedilol and propafenone in development; diltiazem and saquinavir in the sealed test partition) and 9 clean (loperamide, midazolam, atenolol, furosemide, caffeine, acetaminophen, warfarin and pravastatin in development; fexofenadine in the sealed test partition). The overlaps were removed from the read, not from the training file. 19 drugs survived (12 inhibitors, 7 clean). Of the three contested rows, only ritonavir survived; carvedilol and diltiazem were removed for overlap.

Scoring. The 19 survivors were scored with the frozen winner, arm C (LightGBM on the 600-dimensional frozen updated-T121 embedding; `cyp/artifacts/d056_pgp/pgp_winners_v1.json`, SHA-256 `5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78`), as a 75-member ensemble mean, flagged at or above the frozen threshold 0.4012973786666666. The scoring input has only name and smiles columns; panel labels were joined afterwards. The sealed test table was not loaded. Nothing was re-picked. No refit means no change to any setting: arm C is 75 seeded fits on the development training folds, repeated as in the test step, by `cyp/scripts/pgp_panel.py` (SHA-256 `1d5e1895e92804843e589db7a0673fd0a6a9a734817072089a30d31266598a42`); `pgp_run.py` is unchanged (`894459f5...`). Evidence: `analysis/cyp_015_pgp_panel_20261211/` (`pgp_panel_scores.csv` SHA-256 `f83e9137550a2134357f90027a6271cb2f386db28e5abcd06a5fae20d3171eeb`; `pgp_panel_summary.json` SHA-256 `50a269efeac34308cc003f6610cc0b649fa426606cbcc46928830128d4189c54`).

Result. 15 of 19 flagged.

- Inhibitors: 12 of 12 flagged (lapatinib 0.957, dronedarone 0.956, itraconazole 0.943, lopinavir 0.926, ritonavir 0.922 [contested row], cobicistat 0.902, rolapitant 0.808, cyclosporine 0.707, tucatinib 0.682, clarithromycin 0.600, ranolazine 0.586, erythromycin 0.506).
- Clean: 3 of 7 flagged (dabigatran etexilate 0.916, losartan 0.897, digoxin 0.554); passes: edoxaban 0.399 (0.0021 below the threshold), cimetidine 0.087, ibuprofen 0.017, metformin 0.011.
- Precision on the surviving panel: 12/15 = 0.80.

Observations, not decisions. The three clean fires include two drugs the panel lists as P-gp substrates (digoxin, dabigatran etexilate) and one P-gp-clean drug (losartan). Member standard deviations are large for erythromycin, ranolazine, tucatinib, digoxin and edoxaban. A descriptive check on the 19 scored drugs found the score tracks Crippen logP (Spearman 0.89) much more than molecular weight (0.37), with ibuprofen the exception (logP 3.1, score 0.017); this is a hypothesis on 19 drugs with an approximate logP, untested, that the head partly tracks lipophilicity. The panel is small and weak as face validity.

The threshold stays frozen at 0.4013 regardless of the panel. This note changes no decision, no setting and no frozen file. The sealed test has not been scored.

## Dated note, 2026-12-11: P-gp inhibition head ships as v1; substrate blur found, D057 supplement tried and not shipped

This note records the arc from the reference-panel read to the shipping model. It does not change the text of D056 or D057.

1. Substrate blur found. The reference-panel read on v1 (preceding dated note) flagged 15 of 19 survivors at 0.4013: 12 of 12 inhibitors and 3 of 7 clean drugs (dabigatran etexilate, losartan, digoxin). The score tracks Crippen logP (Spearman 0.89 on 19 drugs; descriptive, untested). The head does not separate P-gp inhibitors from P-gp substrates.

2. Supplement added (D057). Of 38 substrate-negative drugs, 32 were added to the development side only; 6 were not added (2 in the sealed holdout, 1 label conflict [loperamide], 3 already negative). The v2 race winner is arm C again, with threshold 0.4500 (development precision 0.851, recall 0.810). The v2 sealed test, scored once: precision 0.875, recall 0.896, AUPRC 0.9545, AUROC 0.9437.

3. Supplement failed on its own terms. In the v2 panel re-read (16 drugs; the 3 supplement drugs removed), losartan is still flagged (0.839), and three inhibitors that v1 flags fall below the v2 threshold: cyclosporine 0.376, clarithromycin 0.347, erythromycin 0.287, against 0.4500 (v1: 0.707, 0.600, 0.506). 9 of 12 inhibitors are flagged and 1 of 4 clean drugs is flagged.

4. Decision. The v1 model ships: `cyp/artifacts/d056_pgp/pgp_winners_v1.json`, SHA-256 `5e5dabad119119dcae172c2df15f833587c4b83f371191dcc564264b8872aa78`; arm C; frozen threshold 0.4012973786666666. The decision rests on the panel evidence, not on sealed numbers, and was made before any v1 sealed number was seen. The substrate blur stays as a documented caveat. The macrolide and cyclosporine blind spot (v2 losing cyclosporine, clarithromycin and erythromycin) is closed by the revert. The substrate-as-perpetrator edge (a P-gp substrate flagged as an inhibitor) is the accepted residual. The D057 v2 files stay as superseded artifacts; the supplement file stays in the repository out of the training path (`cyp/data/pgp_substrate_negatives_supplement_2026-12-11/`); the development data pin is the original Broccatelli pin (`cyp/data/tdc_pgp_broccatelli_2026-12-11`; tab SHA-256 `4fddc785a4f7109a92c60781fad9070a3917309cac5a78ac8e37bba17c54c9c0`), verified by `shasum` against its `SHA256SUMS`, with the v1 split directory files, the v1 winners file and the v1 config unchanged.

5. Second sealed scoring. The sealed partition (`structures_test.csv`, SHA-256 `76e00acc46b3302db632cf5a18bcd6a48a0951f97440bf92741d3b6e1f5d5c2b`) was scored twice, both scorings authorized: first with the v2 winner at 0.4500 (`analysis/cyp_015_pgp_v2_test_20261211`), then once with the v1 winner at 0.4013 as the shipping read (`analysis/cyp_015_pgp_v1_test_20261211`): n 244, 125 positives; precision 0.8333, recall 0.920 (138 flagged, 115 true positives), AUPRC 0.9570, AUROC 0.9458; excluding the 12 pool-overlap structures, precision 0.8409, recall 0.9174, AUPRC 0.9572, AUROC 0.9442. The v2 sealed numbers were seen before the v1 scoring. The v1 choice was made before the v1 numbers and is not changed by them. There is no third scoring. Observation, not a decision: test precision 0.833 is below the 0.85 development target.

6. Flag line. The flag line is written from the v1 model with the approved wording, a fixed qualifier and no exposure multiple, outside the direction logic and the composite verdict, with the same timing sentence as the CYP inhibition flags: "Possibly raises [counterpart]'s exposure if it is a P-gp substrate, by inhibiting P-glycoprotein." Saved panel scores: `analysis/gui_panel_pgp_20261211/panel_pgp.csv`, SHA-256 `ec8f29e6e84aaff2f7bf44b6c00480ce748924b4db8fa7ff2b93274b269951f3` (15 drugs; itraconazole is the equal-weight mean of its four cis isomers). Flagged 9 of 15 at 0.4013: verapamil 0.881, itraconazole 0.940, ritonavir 0.912, rifampin 0.837, paroxetine 0.765, mirabegron 0.761, fluoxetine 0.735, clarithromycin 0.557, erythromycin 0.465. Not flagged: fluvoxamine 0.132, fluconazole 0.099, carbamazepine 0.067, phenytoin 0.041, levetiracetam 0.038, pregabalin 0.015. Caveat: panel scores for drugs with a structure match in the Broccatelli training data are in-sample; fluoxetine and verapamil were found to match in the earlier six-drug cross-check, and the other panel drugs were not cross-checked. Rifampin is flagged, consistent with the substrate blur. The GUI shows the line in the flag, and the GUI meta carries a limitation sentence about substrates.

This note records the shipping model and the evidence for it. It changes no setting and no frozen file. The D057 statement that no second sealed test scoring is authorized is unchanged in text; the second scoring in item 5 was separately authorized.

---

# D057 — P-gp Substrate-Negative Supplement on the Development Side, Re-Run of the Race, Threshold and Winner (CYP arm, additive; builds on D056, exploratory branch)

**Decision date:** 2026-12-11

**Status:** Approved. Authorized: steps 1 to 10 below, in order, with the gates stated. No Slurm submission. No new branch, no extra experiment; nothing trains beyond the seeded member fits the race already uses. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D056 and its dated notes (development threshold 0.4012973786666666; reference-panel face-validity read), D052 to D055 and `notes/Tripwire_CYP_015.md`. The motivating finding is that the v1 winner flags P-gp substrates that the reference panel lists as clean, and that its score tracks lipophilicity (Spearman 0.89 with Crippen logP on the 19 scored panel drugs; descriptive, untested). Step numbers below follow the approved plan.

### 1. Supplement

A supplied list of 38 drugs labeled substrate_negative (explicit negatives for P-gp inhibition; file `~/Downloads/pgp_substrate_negatives.csv`, SHA-256 `c052f4af577ccfd72f2d855701801da844633f780002cae9636a17af0557143c`; its label, basis and note columns are source data and are not copied into the record). Each SMILES is cross-checked against the pinned P-gp compounds by InChIKey connectivity block (stereo-insensitive; structure identity through `compounds.csv`). A label is read only for a match in the development partition; a match in the sealed holdout is excluded without reading its label. A supplement drug that the P-gp data label an inhibitor is a label conflict: excluded and reported by name. A supplement drug in the sealed holdout is excluded and reported. To keep the D055 whole-group rule, a new compound whose scaffold group is a sealed-holdout group would split that group across partitions and is excluded and reported. Same-structure duplicates within the supplement collapse; a supplement drug already present as a negative in the development data adds nothing and is reported.

### 2. Dry-run classification

A read-only dry-run classification of the supplement (2026-12-11) precedes the build; the build itself is not run by it. Its result is recorded in `notes/Tripwire_CYP_015.md` and is not a decision.

### 3. Development side only

Survivors are added as explicit negatives (label 0) to the development table. Existing fold assignments are unchanged. Each survivor joins its scaffold group's fold when the group already has development members; otherwise its new group goes to the currently smallest fold (seeded, per repetition), so groups stay whole. The fold-support check (both classes in every validation fold) must still pass. The sealed holdout table is a byte-identical copy and is not rescored, relabeled or touched until step 8. The combined development data are re-pinned with new hashes, and provenance records the original pin hashes and the supplement file hash.

### 4. Race rerun unchanged

Arms: A (logistic regression, balanced class weights, selected l2 grid, per the frozen config); B (LightGBM on ECFP4, radius 2, 2048 bits); C (LightGBM on the 600-dimensional frozen embedding); D (single-output head on the frozen encoder). AUPRC is primary with prevalence beside it; ties go to the simpler arm in the order A, B, C, D. The frozen config is unchanged (SHA-256 `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1`). The fine-tune trigger is unchanged: it is reported only, and if it fires the work stops and is reported.

### 5. Threshold re-picked

The approved D056 section 6 rule is applied to the new development out-of-fold scores of the new winner (mean over the 15 members that held a structure out): the lowest threshold with pooled development precision of at least 0.85, with recall reported. If recall is below 0.20 the work stops and escalates, with no relaxation.

### 6. Freeze

`cyp/artifacts/d056_pgp/pgp_winners_v2.json` is frozen with the winner label, the arm-to-model mapping, the frozen threshold and the provenance hashes. It is read back before anything else runs. The v1 files are unchanged.

### 7. Panel test file

The panel test file is run before the sealed test, and its pass or fail is taken from the run.

### 8. Sealed test

After the read-back, the sealed test is scored exactly once, at the frozen v2 threshold. Precision and recall are reported. No second scoring.

### 9. Reference-panel re-read

The reference-panel read is rerun with the v2 winner. Panel drugs that entered the supplement are removed from the re-read and named. The remaining clean drugs, including losartan, are the test of whether the substrate boundary was learned. The threshold is not changed by the panel.

### 10. Flag line and D056 note

Only after steps 1 to 9, the flag line is written (D056 section 7 wording unchanged). A D056 dated note records the substrate blur found, the supplement added, the v2 results, the sealed numbers and whether the blur closed. Every report is read back before the pass is called done.

### Gates and stop conditions

The step 6 read-back is a gate. Work stops and is reported if the fine-tune trigger fires, if recall is below 0.20, or if any fold-support, hash or reference-gate check fails.

## Authorized

Steps 1 to 10 above, in order, with the gates stated.

## Not authorized

- BCRP;
- any change to the gut term or the declared-concentration conventions;
- any merge into main before Stanford finishes grading;
- victim-side P-gp substrate labels as a model or flag input beyond the supplement of explicit negatives;
- any change to the sealed holdout's membership, labels or scoring before step 8;
- any change to the text of D056, to the frozen v1 files, to the v1 race, threshold or panel outputs, or to D052 to D055;
- any second sealed test scoring;
- any fine-tune run;
- any Slurm submission.

## Limitations

The development prevalence falls from 0.539 to 0.522, and the supplement adds only substrate negatives that were chosen after the panel read. The v2 development numbers and the new threshold are therefore not comparable to v1, and only the sealed test score is unbiased. Whether the supplement closes the blur is judged on the remaining panel clean drugs, about four (losartan, ibuprofen, metformin, cimetidine), which is a weak test.

## Governing principle

The supplement adds explicit negatives to the development side only, the sealed holdout stays untouched until its one scoring, and the winner and threshold are re-derived from development evidence by the rules already approved.

---

# D058 — Addition 3: Reversible-CYP Demo Kept Unchanged, Fu Source Order, and Mean ± SD Storage (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved for the three items below only. The plasma protein binding (PPB) rule package, the contents of the human PK lookup beyond items 2 and 3, and any wiring are not decided; an explicit decision entry is required for each. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D055, D056 and D057, and `notes/Tripwire_CYP_016.md` (TDC PPBR_AstraZeneca data pin and audit, 2026-12-12; no code or training).

### 1. Reversible-CYP demo unchanged

The reversible CYP demo is unchanged. Ki approximately IC50/2 is a Cheng-Prusoff estimate that assumes competitive inhibition and [S]/Km = 1; this assumption is supported as a demo convention and is not verified for the OpenADMET assay. [I] = 1 uM is an illustrative inhibitor concentration, not measured exposure. Cheng-Prusoff does not correct for inhibitor binding in the assay. The assay binding basis is unverified: the OpenADMET assay matrix and any binding correction are not recorded in the repository or the dataset card. Unbound Cmax is therefore not substituted into the GUI ratio. The PPB model and the sourced human PK lookup are kept separate from that ratio. These points are carried to the later README update; the README is not edited by this decision.

### 2. Source order for fu in the lookup

Measured human plasma fu from the regulatory label is preferred when it matches the analyte and applies to the exposure scenario. Otherwise the AZ measurement is used only if its human plasma basis can be verified. A predicted fu is used last and is labeled as predicted. If measured values differ, both are retained with their sources. A PPB training row is not evidence of held-out model accuracy.

### 3. Mean ± SD storage

A reported mean ± SD is stored as two fields. If the Ki basis is later verified and the other matching checks pass, the matching mean is used for a point calculation and the SD is displayed separately. A reported range without a mean stays a range; no midpoint is invented and no endpoint is silently chosen.

## Not authorized

- any new training;
- any GUI wiring;
- any README edit;
- any merge into main before Stanford finishes grading;
- any change to other flags;
- any change to D052 to D057 or to frozen artifacts;
- reading any TDI test label file (D039).

## Pending (not decided)

- the PPB rule package (an explicit decision entry is required);
- the human PK lookup contents beyond items 2 and 3 (an explicit decision entry is required);
- wiring of the PPB model or the lookup (an explicit decision entry is required).

## Governing principle

The reversible-CYP ratio keeps its stated demo basis until the assay binding basis is verified; measured, sourced values take precedence over predictions, and reported uncertainty is stored as reported.

---

# D059 — Addition 3: PPB Regression Head Rule Package Frozen (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved and frozen as the rule package for the plasma protein binding (PPB) regression head, with the writing of the code, config, tests and data-pin files. No run is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D055, D056 and D058, and `notes/Tripwire_CYP_016.md`.

### 1. Population

Human rows only of the pinned file: Harvard Dataverse doi:10.7910/DVN/21LKWG, dataset version 501722, file id 6413140, file SHA-256 `54c9520f4b6e04419b18bab7335583c3865d86fc53db40f74c2cff1577c8ec1b`. The file holds 2,828 rows over five species, 1,614 of them human. The 1,214 non-human rows are dropped and counted.

### 2. Target

y = log10(fu), with fu = (100 - percent bound)/100. Percent bound is the human plasma equilibrium-dialysis label (ChEMBL CHEMBL3301365, defined range 10 to 99.95). A value outside the defined range stops the run; there is no clipping or flooring. Alternatives considered and not adopted: raw percent bound (hides fold errors near 100% bound) and logit of the fraction bound (less direct link to unbound Cmax).

### 3. Hygiene

As D055, for a continuous label: unparseable SMILES are dropped; rows with the same full InChIKey and the same value are collapsed; rows with the same full InChIKey and different values are dropped and counted. Identity for grouping is the InChIKey connectivity block. The audit found none of the last three cases among the human rows.

### 4. Ceiling values

Values at the ceiling (percent bound 99.95, 4 human rows; 30 rows at or above 99.9) are kept as observed and flagged. There is no censored model, because the source carries no relation qualifiers. Error is also reported without these rows.

### 5. Overlap with other training files

Overlaps with other training files are kept and nothing is removed. The in_pool flag is set by connectivity block. A with/without-overlap diagnostic is reported (D054 Amendment 1 item 6 precedent). Panel drugs found in the data are reported as training overlap, not validation.

### 6. Split

D055/D056 construction, unchanged: Bemis-Murcko scaffold groups without chirality; groups of 8 or more to development; about 20% of small groups to the sealed test holdout; 5x5-fold grouped cross-validation over 3 seeds, giving 75 members; the same date seeds; no label balancing; member-to-checkpoint rule as D055 section 4.

### 7. Arms

Lettering is kept. The encoder is frozen throughout; there is no fine-tune challenger and no fine-tune trigger even if ECFP4 wins.
- A: ridge regression on the standardized 600-d frozen updated-T121 embedding, with the D055 l2 grid {0.1, 1, 10, 100, 1000, 10000}; a tie goes to the larger l2.
- B: LightGBM regression (objective regression, other parameters as TDI arm3) on ECFP4.
- C: LightGBM regression on the embedding (other parameters as TDI arm2).
- D: one-output regression head on the frozen embedding, D055 head recipe, MSE on the training-standardized target, early stopping on inner-validation MAE.

### 8. Selection metric

Primary: mean per-member validation MAE on log10 fu over the 75 members. Tie order A, B, C, D (the simpler arm wins). Also reported: RMSE, Spearman, R2, bias, the MAE of a constant training-mean baseline, and MAE without ceiling rows and without pool-overlap rows.

### 9. fu-scale reporting

Absolute fu error and fold error 10**|predicted - measured log10 fu|, binned by measured percent bound: <90, 90 to <99, 99 to <99.9, >=99.9. The bins are reporting-only and are not decision cutoffs.

### 10. Sealed test

The winner scores the test partition once, as a 75-member ensemble mean of log10 fu predictions. The test file stays unloaded until the winner is frozen. Development numbers are selection-biased; the sealed test score is the unbiased figure.

### 11. Race and pre-race requirements

The race uses development data only. Before training: the files read and written are listed, the loader is shown to read the frozen data by hash, a smoke test is run, and per-unit runtime is benchmarked with a projected total runtime, never through Slurm. The full race and any production job require a separate go-ahead.

## Not authorized

- any run, test execution, split run, race, Slurm submission or test scoring;
- GUI wiring;
- any README edit;
- any merge into main before Stanford finishes grading;
- reading any TDI test label file (D039);
- any change to D052 to D058 or to existing encoders, checkpoints or heads.

Authorized: writing the code, config, tests and data-pin files only.

## Governing principle

The PPB head is chosen on its own development evidence from a single shared partition, with ties to the simpler arm, and the sealed test partition is scored once.

---

# D060 — Addition 3: Band-Weighted Arm C Comparison on Development Data (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved for writing the module and tests only. No run is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D059 and `notes/Tripwire_CYP_016.md`. Arm C (LightGBM regression on the frozen embedding) leads the D059 development race and underpredicts binding extremes (fu-scale error in the >=99.9 percent bound band, 26 development structures, all overpredicted in fu). This entry authorizes a comparison of arm C trained with inverse-band-frequency row weights against unweighted arm C, judged on paired held-out development predictions.

### 1. Weights

Computed per member on that member's training fold only. Training rows are placed in the four D059 reporting bands by measured percent bound: <90, 90 to <99, 99 to <99.9, >=99.9. Weight w = N / (4 * n_band), with N the training-fold size and n_band the training rows in the row's band. No cap. Weights sum to N. Ceiling rows take the >=99.9 weight. An empty band in a training fold stops the run.

### 2. Model

Weights are passed to LightGBM as sample_weight. Every frozen arm C parameter is unchanged (300 trees, same seed, no early stopping). Validation rows are unweighted and scored as in the D059 race. The same 75 members and folds are used. The module is new; the frozen D059 files are untouched.

### 3. Reproduction check

The same run refits unweighted arm C and must reproduce the saved race arm C validation predictions (`analysis/cyp_016_ppb_race_20261213/ppb_race_val_predictions.csv`) within 1e-5, or the run stops.

### 4. Judgment

Per-member paired validation MAE difference on log10 fu (weighted minus unweighted), overall and per band, with member SD and number of members improved. Also reported: fu-scale median fold error and signed bias in the top two bands; results without ceiling rows and without pool-overlap rows.

### 5. Preference rule

Weighted arm C is preferred only if all hold: (a) mean paired overall MAE is lower; (b) mean paired MAE is lower in both the 99 to <99.9 and the >=99.9 bands; (c) the 90 to <99 band is no worse (equality passes this clause only). Otherwise unweighted arm C stays.

### 6. Limitations

The >=99.9 band holds 26 structures in about 26 scaffold groups, so tail results are noisy. The weights down-weight the 90 to <99 band (about 0.5, estimated from development totals) and up-weight the >=99.9 band about 12x, with an effective sample size near 270 of about 1,030 (estimates; the run prints actuals). The result is development-only and selection-biased. Any change of the D059 winner requires a separate decision. The sealed test is scored once, for whichever model is chosen.

### 7. Sequence

Module and tests written; tests run; one-member timing on local CPU (never Slurm); a separate go for the full run.

## Not authorized

- any run, including tests, timing and the full comparison, until separately approved;
- freezing the winner;
- the sealed test scoring;
- GUI wiring;
- any README edit;
- any merge into main before Stanford finishes grading;
- any change to D052 to D059 or to frozen files;
- reading any TDI test label file (D039) or any sealed-test table.

Authorized: writing the module and tests only.

## Governing principle

A change to the arm C training recipe is adopted only if paired held-out development evidence meets a rule fixed before the run; otherwise the frozen unweighted arm C stays.

---

# D061 — Addition 3: Single Linear Calibration of Unweighted Arm C, Development Data Only (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved for writing the module and tests only. No run is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D059, D060 and `notes/Tripwire_CYP_016.md`. Unweighted arm C stays after D060 and underpredicts binding extremes (overprediction of fu in the >=99.9 percent bound band). This entry authorizes a test of one positive-slope linear calibration on log10 fu of unweighted arm C, on development data only. Frozen unchanged: the encoder, the LightGBM settings, the development splits, the target. The sealed test stays closed; the GUI is unchanged.

### 1. Provenance constraint

The saved race predictions (`analysis/cyp_016_ppb_race_20261213/ppb_race_val_predictions.csv`, SHA-256 `e28f5a711157f2c06b4ff4825eefb11f6a295c60eb5088e163ac4348968e9f55`; 173,880 rows; arm C 19,320 rows = 75 cells x 250 to 265) are outer-validation predictions only. No inner held-out predictions inside any training partition exist: arm C has no inner split, and the inner slice of arm D is for early stopping only and was not saved. Pooling the existing outer predictions and leaving one scaffold out of a calibrator is not used, because the models that produced the other scores may have trained on that scaffold.

### 2. Design

For each of the 75 outer members, using only that member's training partition (about 1,028 structures):

1. The training partition is split into 5 inner folds of whole scaffold groups with the existing D055 grouped-fold assigner (`sub_data.assign_dev_folds`), one repetition, seed base equal to the member seed. 5 matches the outer design and is not tuned.
2. Unweighted arm C (frozen parameters, the same member encoder) is fit on 4 inner folds and predicts the held-out inner fold, giving one out-of-fold prediction per training structure.
3. y_cal = a + b*p is fit by closed-form least squares on those out-of-fold predictions (2 parameters, no tuning). The run stops if b is not positive; no clipping and no floor. Least-absolute-deviation fitting is not used because it requires solver choices.
4. (a, b) is applied to that member's saved outer arm C predictions (hash-verified, joined by cell and structure).

### 3. Control

Each member also refits unweighted arm C on its full training partition and must reproduce the saved outer arm C predictions within 1e-5, or the run stops.

### 4. Judgment

Paired per member on identical outer held-out rows, calibrated minus uncalibrated. Calibration passes only if all hold: (a) mean overall MAE on log10 fu is lower; (b) mean MAE is lower in both the 99 to <99.9 and the >=99.9 bands; (c) the 90 to <99 band is no worse (mean paired difference at most 0). Also reported: signed error and 10x-or-more misses in the two high bands (pooled member level and structure level), the per-member (a, b) distribution, and results without ceiling rows.

### 5. Outcome handling

A pass is development evidence only. A failure means the recommendation is to freeze unweighted arm C with the high-binding limitation documented. No automatic adoption, no second calibration, no sealed scoring.

### 6. Limitations

Inner models train on about 820 rows against about 1,028 for the outer fit, so the fitted slope may over-correct slightly. The tail bias measured by binning on the measured outcome includes regression to the mean that a calibration on predictions does not remove, so a small effect is plausible. The result is development-only and selection-biased.

### 7. Outputs and sequence

Outputs go to `analysis/cyp_016_ppb_calibrated_20261213`, with all intermediates (inner out-of-fold predictions, per-member (a, b), paired predictions, metrics, summary). Sequence: module and tests written; tests run; one-member timing on local CPU (never Slurm; estimate 10 to 15 s per member, about 12 to 19 minutes in total, an estimate and not a measurement); a separate go for the full run.

## Not authorized

- any run, including tests, timing and the full calibration, until separately approved;
- freezing the winner;
- the sealed test scoring;
- GUI wiring;
- any README edit;
- any merge into main before Stanford finishes grading;
- any change to D052 to D060 or to frozen files;
- reading any TDI test label file (D039) or any sealed-test table.

Authorized: writing the module and tests only.

## Governing principle

A post-hoc correction to arm C is adopted only if paired held-out development evidence, with the calibrator fit on out-of-fold predictions inside each training partition, meets a rule fixed before the run; otherwise the frozen unweighted arm C stays.

## Result note (2026-12-13)

This note records the outcome of the approved rule in section 4; it is not a new decision. The 75-member comparison was run; output is in `analysis/cyp_016_ppb_calibrated_20261213` (hashes in `notes/Tripwire_CYP_016_supporting.md`). The refit control held (maximum difference 5.0e-9, tolerance 1e-5), all fitted slopes were positive (mean 1.009, range 0.963 to 1.080), and no test file was loaded. Clauses: (a) overall MAE lower: false (paired difference +0.00036); (b) both high bands lower: true; (c) 90 to <99 band no worse: false (+0.0024). Outcome under the approved rule: calibrated arm C is not preferred; unweighted arm C stays. Effects were negligible relative to member-to-member spread. The winner is not frozen and the sealed test is not scored.

# D062 — Addition 3: pKa Feature Check Judged on the Novartis Test Set Shipped With the Pinned pkasolver Source (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved as the criterion for the pKa feature check. The full run is performed: PASS (MAE 0.854 against the limit of 1.0); outcome and limits in `notes/Tripwire_CYP_016.md` section 13, output in `analysis/cyp_016_pka_novartis_20261213/`. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D059, D061 and `notes/Tripwire_CYP_016.md` section 13. The package's five-anchor regression gate is no longer the judge of the pKa feature check. It is kept as a diagnostic only; its FAIL on both stacks (compatibility network on torch 2.14.1 and PyG 2.8.1; native old stack) stands as recorded.

pkasolver-lite (github.com/mayrf/pkasolver tag v0.3, commit `3ce0304fcedba64eccaafc35e7df49b8bc9d3ece`) is instead scored against the measured pKa on the Novartis test set shipped with the pinned source:

- file: `data/Baltruschat/novartis_cleaned_mono_unique_notraindata.sdf`, 280 records, SHA-256 `c927b64f8f5819c9515286384a23abf8d682a4aaba5796b14f310e10a22019d6`;
- path: the package's own pair-building and prediction path, unmodified, on the old native stack (x86_64 under Rosetta, torch 1.12.1, torch_geometric 2.0.1, rdkit 2025.9.3);
- driver: `cyp/scripts/pka_novartis.py`, SHA-256 `4e90cc0cb89654a6b700b6a023e4b2da3ca7696d6f2b60ba460862a928386936`; tests `cyp/tests/test_pka_novartis.py`, SHA-256 `e0e83712bad6488ca4b25e8fbb6a4895c4ca760a8d2df9e1882cd21920ed10ad`.

Pass criterion, fixed before the run: mean absolute error over scored records at most 1.0 pKa units. The published lite-model figures on this set (MAE 0.86, RMSE 1.13, monoprotic only) are a reference and not the threshold. Nothing is tuned after the run.

Unscored classes (no_pair, predict_failure) are reported with counts and are never dropped silently. The ChemAxon marvin_pKa field in the file is used only to build the protonated and deprotonated pair and is never a target. The overlap of the 280 records with the cpLogD v2.0 training file (SHA-256 `d03c831eb4e7234d514eee2ccfa62e80cb3b774410b18124c9f102cadcec8aea`) is checked as part of the run and is report-only.

Meaning of the outcome: a pass allows pKa to be offered as a candidate feature for the later matched development comparison. A fail leaves the comparison logD-only. Either outcome is development-side feasibility evidence and is not a PPB result.

## Not authorized

- any PPB fit using pKa;
- the matched development comparison (arm C versus arm C plus features), which needs its own explicit decision;
- using ChemAxon marvin_pKa as a target or a feature;
- changing the criterion, the stack, the package path or the record set after the run;
- freezing the winner, the sealed test scoring, GUI wiring, any README edit, any merge into main before Stanford finishes grading;
- any change to D052 to D061 or to frozen files;
- reading any TDI test label file (D039) or any sealed-test table.

## Governing principle

A feature is offered to a comparison only if the predictor meets an accuracy rule on independent measured values, fixed before the run, using the package's own unmodified path; otherwise it is not offered.

# D063 — Addition 3: pKa Candidate Features Narrowed to Lowest Acidic and Highest Basic pKa; Summed Net-Charge Feature Dropped (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved as a narrowing of candidates and an audit-only scope. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D062 and `notes/Tripwire_CYP_016.md` section 13. The summed net-charge pKa feature is dropped. The two candidate pKa features are the lowest acidic pKa and the highest basic pKa per structure, taken from the saved pkasolver-lite development outputs (`analysis/cyp_016_pka_coverage_20261213/pka_coverage_rows.jsonl`).

The candidates are audited from the saved development outputs only, as a report. If the saved outputs do not preserve enough detail to trace the selected sites, the audit stops and reports what is missing; it does not rerun inference.

## Not authorized

- any new pkasolver inference or rerun;
- any PPB fit using either candidate;
- the matched development comparison, including testing the candidates as noisy inputs on the same development folds without dropping rows, which needs its own explicit decision;
- any sealed-set access, reading any TDI test label file (D039) or any sealed-test table;
- any GUI change, freezing the winner, the sealed test scoring, any README edit, any merge into main before Stanford finishes grading;
- any change to D052 to D062 or to frozen files.

## Governing principle

A candidate feature is audited against what the saved outputs can establish before any decision to test it; a missing trace is reported, not reconstructed by rerunning.

# D064 — Addition 3: pKa Candidate Features Rejected in This Form Before Any Fitting; Comparison Stays logD-Only (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13

**Status:** Approved (wording corrected 2026-12-13). The pKa line for Addition 3 is rejected in this form before any fitting, on the basis of a site-plausibility audit of saved development outputs. This is not a failed PPB experiment and not a PPB result. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D062, D063 and `notes/Tripwire_CYP_016.md` section 13. The two pKa candidate features (lowest acidic pKa and highest basic pKa per structure, taken from pkasolver-lite v0.3 site outputs; the summed net-charge feature was dropped under D063) are rejected in this form before any fitting and are not carried into the PPB comparison. The comparison stays logD-only.

No pKa feature was fitted, scored against PPB or compared on the development folds. There is no PPB result for or against pKa. The rejection applies only to this feature construction as tested for site plausibility. It is not a finding on whether pKa carries PPB information and not a claim about pkasolver accuracy (the Novartis check under D062 passed on its own terms). Any other pKa source or construction is a new proposal needing its own decision.

The decision rule for the PPB comparison (the three-clause rule of D060 and D061, paired per member on identical held-out rows, with signed errors and 10x misses) is unchanged, and the sealed test set stays closed (no sealed file read, no sealed scoring); D064 alters neither.

Basis: the traced site-plausibility audit (rows in `analysis/cyp_016_pka_coverage_pairs_20261213`, outputs in `analysis/cyp_016_pka_site_audit_20261213`) flags a large share of selected sites as falling in groups or values not normally acidic or basic in water, mostly amide-type NH or N. Of 1,081 selected acid sites, 719 are flagged doubtful_group (and 56 doubtful_value). Of 1,219 selected base sites, 456 are flagged doubtful_group (346) or doubtful_value (110), about 37 percent. The group-gated variant (counting only sites in non-doubtful groups, missing otherwise) is not approved.

The pKa artifacts (scripts, pins, environments, outputs) are preserved unchanged.

## Not authorized

- the matched development comparison (arm C versus arm C plus logD), which needs its own explicit decision;
- any PPB fit, with or without pKa features;
- the group-gated pKa variant or any other pKa feature definition;
- freezing the unweighted arm C winner;
- the sealed test scoring;
- human PK lookup;
- exposure or GUI work, any README edit, any merge into main before Stanford finishes grading;
- any new pkasolver inference or rerun;
- reading any TDI test label file (D039) or any sealed-test table;
- any change to D052 to D063 or to frozen files.

## Governing principle

A candidate feature that the traced audit shows to be dominated by doubtful sites is not carried into a comparison; each further step needs its own explicit decision.

---

# D065 — Addition 3: Matched Development Comparison of Arm C Versus Arm C Plus Predicted cpLogD logD (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-13 (recorded 2026-12-14; the first recording attempt failed before any text was written)

**Status:** Approved for writing the module and tests (done), for one single-cell timing check on the local CPU (performed 2026-12-14) and, after the timing check, for the full 75-member run (performed 2026-12-14). Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D059, D060, D061, D064 and `notes/Tripwire_CYP_016.md` sections 12 and 13. This entry authorizes one matched development comparison of unweighted arm C against unweighted arm C plus one extra input column, the predicted cpLogD v2.0 logD at pH 7.4. The comparison serves the D059 race rules and follows the D060 and D061 precedent.

### 1. Design

A new module, `cyp/scripts/ppb_logd.py`, reuses the frozen `ppb_data`, `ppb_head`, `ppb_run` and `ppb_weighted` code unchanged. Unchanged from the race: the same 75 members (repetition, fold, seed), the same folds, the target log10 fu, the frozen updated-T121 encoder (600-dimension embedding) and every LightGBM parameter (300 trees, colsample_bytree 0.3, same seed, no early stopping). The only difference is the cpLogD v2.0 predictionMidpoint appended as the last input column. No column scaling is applied.

### 2. logD source

`analysis/cyp_016_cplogd_infer_3612379/predictions.tsv`, SHA-256 `608171fc04a60e8aa039c3e98ec4c70ab2ca0685e364b4d36b9e0f873b7fbc29` (1,288 of 1,288 development structures, HTTP 200). The run stops on any hash mismatch, duplicate, missing, non-200 or non-finite record. No row is dropped and no value is imputed.

### 3. Control

The unweighted arm C refit must reproduce the saved race predictions (`analysis/cyp_016_ppb_race_20261213/ppb_race_val_predictions.csv`, SHA-256 `e28f5a711157f2c06b4ff4825eefb11f6a295c60eb5088e163ac4348968e9f55`) within 1e-5, or the run stops.

### 4. Judgment

The D060 and D061 three-clause rule is unchanged, paired per member on identical held-out rows, arm C plus logD minus arm C: (a) mean overall MAE on log10 fu is lower; (b) mean MAE is lower in both the 99 to <99.9 and the >=99.9 bands; (c) the 90 to <99 band is no worse (mean paired difference at most 0). Also reported descriptively: signed error and 10-fold-miss counts (absolute log10 fu error at least 1) by band for both arms, members better, and member SDs.

### 5. Files and run

Module `cyp/scripts/ppb_logd.py`, SHA-256 `fe67e6c9de861f8dd744e1979d344fd1285622bd1c18a96cc27eeb27fd12d942`; tests `cyp/tests/test_ppb_logd.py`, SHA-256 `936bc97019b645bc0ab63aa55e7b9911d160a0068a2286b2e7e6653077262972`. A local CPU run is expected and no CoreHPC job; the D060 run took 341 s for 75 members on the local machine and a run of the same order is expected, to be confirmed by the timing check. Sequence: module and tests written (done); single-cell timing check; a separate explicit go for the full 75-member run.

### 6. Limitations

Earlier within-band Spearman correlation of predicted logD with log10 fu was weak (90 to <99: -0.17; 99 to <99.9: -0.10; >=99.9 below ceiling: +0.24; all rows: -0.45), so little gain is expected. Whether logD adds information beyond the embedding is untested. With colsample_bytree 0.3, each tree sees the extra column about 30 percent of the time, and the parameters are deliberately not changed. 95.5 percent of development structures are in the cpLogD training set, whose labels are calculated ChemAxon logD and not PPB. Enantiomers share one predicted value and folds keep compounds together. The result is development-only and selection-biased.

### 7. Alternatives considered and not chosen

A stacked or residual linear step on inner out-of-fold predictions (D061-style) needs more machinery and is a possible follow-up only if concatenation shows signal. Column scaling is unnecessary for trees.

## Not authorized

- the full 75-member run, until the timing check has been seen and a separate explicit go is given;
- any pKa feature (D064);
- any PPB fit beyond this comparison;
- freezing arm C plus logD or any change to the D059 winner (a preferred result needs its own decision);
- the sealed test scoring or reading any sealed file;
- a cpLogD run on the sealed structures (required before any sealed scoring of arm C plus logD; needs its own go);
- GUI wiring, any README edit, any merge into main before Stanford finishes grading;
- human PK lookup or exposure work;
- reading any TDI test label file (D039);
- any change to D052 to D064 or to frozen files.

## Governing principle

An added input is adopted only if paired held-out development evidence meets a rule fixed before the run; otherwise the frozen unweighted arm C stays.

---

# D066 — Addition 3: Unweighted Arm C Frozen as the PPB Regression Head Winner; Arm C Plus Predicted cpLogD logD Not Adopted (CYP arm, additive; exploratory branch)

**Decision date:** 2026-12-14

**Status:** Approved and frozen. The frozen artifact is written. The single sealed-test scoring of the frozen winner was run once on 2026-12-14 (notes/Tripwire_CYP_016.md section 17; output analysis/cyp_016_ppb_test_20261214); no further run is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D059, D060, D061, D064, D065 and `notes/Tripwire_CYP_016.md` sections 7, 9, 10 and 14. This entry freezes the winning arm of the D059 race and its parameters only.

### 1. Frozen winner

Unweighted arm C: LightGBM regression on the 600-dimension frozen updated-T121 embedding, embedding only, with no extra input columns; target log10 fu; scored as the mean of the 75-member ensemble. LightGBM parameters are those of the D059 configuration (`cyp/artifacts/d059_ppb/ppb_config_v1.json`).

### 2. Basis

- The D059 development race: mean validation MAE on log10 fu of 0.3947 for arm C, against 0.4241 (A), 0.4345 (D), 0.4773 (B) and 0.5781 for the train-mean baseline (development-only and selection-biased).
- Three later paired development comparisons: band-weighted arm C (D060) and single-linear-calibrated arm C (D061) did not pass the three-clause rule; arm C plus predicted cpLogD logD (D065) met the three-clause rule by a small margin (mean paired overall MAE difference -0.0059, about 1.5 percent relative; 61 of 75 members better).

### 3. Arm C plus predicted cpLogD logD is not adopted

The D065 variant is not adopted. This is a decision not to adopt the variant preferred by the three-clause rule, taken on grounds outside that rule; it is not a failure of the D065 comparison. The grounds are:
- the gain is small and development-only;
- 95.5 percent of development structures are in the cpLogD predictor's training set, so development logD values sit close to the predictor's own training labels and the gain may not carry to sealed structures;
- the top band (>=99.9 percent bound) remains overpredicted in fu by about 10-fold;
- adoption would add a runtime dependency on the cpLogD predictor and would require a cpLogD run on the sealed structures before any sealed scoring.

pKa features remain rejected in this form (D064).

### 4. Frozen artifact

`cyp/artifacts/d059_ppb/ppb_winners_v1.json`, SHA-256 `2fadd2773f529f22ba82d39a5171c6ced3dc38bae1ebffb35ada844b5ffbdb1b`: winner C, the arm-to-model mapping, the LightGBM parameters from the D059 configuration, and the race and variant provenance hashes. The file loads through `ppb_run.load_winners`.

### 5. Documented limitation

Carried forward, not corrected: in development, predicted fu is typically about 3-fold too high at 99 to <99.9 percent bound and about 10-fold too high at >=99.9 percent bound. Development figures are selection-biased; the sealed test score is the unbiased figure (D059 section 10).

## Not authorized

- the single sealed-test scoring (needs its own explicit decision and go; the sealed test files stay unopened);
- any further PPB fitting;
- any change to the D059 rule package;
- the human PK lookup, exposure work and GUI wiring (each needs its own go);
- any README edit;
- any merge into main before Stanford finishes grading;
- reading any TDI test label file (D039);
- any change to D052 to D065.

## Governing principle

The PPB head is the arm frozen on its own development evidence; a variant that meets the development rule is adopted only if its gain, its dependencies and its transfer to sealed structures justify it, and the sealed test partition is scored once.

---

# D067 — hERG Liability Annotation on the Exposure-Shift Flag: Planning Scope and Audit-Stage Data Steps (Tripwire hERG, additive; exploratory branch)

**Decision date:** 2026-12-15

**Status:** Approved for planning scope and the audit-stage data steps listed below only. The race contract, the cutoff rule specifics, the release choice and the flag coverage are not decided. No download of model data, run, training, scoring, sealed-label access, PK lookup, GUI edit or README edit is authorized by this entry. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D055, D056 and `notes/Tripwire_hERG_001.md`. This entry fixes the planning frame of a hERG liability annotation and a set of audit-stage data rules. It does not fix a model race.

### 1. Annotation frame

The proposal is a hERG liability annotation on the existing exposure-shift flag: when the report flags a possible exposure shift and the affected molecule has predicted hERG liability, the same flag is annotated. The exposure estimate, the verdict and the composite line are unchanged. Absence of the annotation does not mean safe. Percent hERG block stays out of v1.

Binary assay label: IC50 below 10 uM is a blocker. Outputs: a continuous blocker score from the head and a yes/no flag at a cutoff fixed on development data.

### 2. Affected molecule

The affected molecule for the annotation is the victim, the molecule whose exposure shifts.

### 3. Partition mapping

If the chosen release has no partition column, the GitHub CardioTox partition files (Abdulk084/CardioTox) are approved for InChIKey membership mapping of the partitions only.

### 4. Prevalence-adjusted precision

A prevalence-adjusted precision is reported beside the dataset precision. The training data are about 53 percent blockers, so dataset precision overstates precision at a lower real-world prevalence. The adjusted figure is a report-only baseline and is not a selection rule.

### 5. Precision floor and minimum flagged count

The hERG-specific precision floor and the minimum flagged-example count are held until the data audit is complete and are not set by this entry. The P-gp precision floor of 0.85 is not reused by default.

### 6. Assay-type audit

The assay-type audit may use ChEMBL and BindingDB lookups for assay information when the release file's own columns do not carry assay type.

## Pending (an explicit decision entry is required for each)

- Choice of release: Harvard Dataverse doi:10.7910/DVN/VPZUHM (herg_karim_drugid.tab) versus TDC hERG_Karim.
- Whether the annotation covers predicted exposure increases only or any exposure shift.
- The race contract, the cutoff rule specifics and the development-matrix split.

## Not authorized

- any download of model data, fitting, training or scoring;
- reading or opening any sealed label file;
- the human PK lookup, exposure work, GUI wiring or any README edit;
- any merge into main before Stanford finishes grading;
- reading any TDI test label file (D039);
- any change to D052 to D066.

## Governing principle

The annotation adds information to the existing flag without changing the exposure estimate, and every rule that affects selection or the cutoff is fixed on development data before any fitting.

## Dated note, 2026-12-15: release choice resolved

The first Pending item (choice of release) is resolved by this note; the original text above is unchanged.

The release question was decided conditionally: if provenance is the only differentiator between the Dataverse deposit and TDC hERG_Karim, the Dataverse release is used. The data audit found provenance and hosting to be the only differentiator (the two files are byte-identical in their ingested form; see `notes/Tripwire_hERG_001.md` and `notes/Tripwire_hERG_001_supporting.md`). The pinned release is therefore Harvard Dataverse doi:10.7910/DVN/VPZUHM, version 2.0, file herg_karim_drugid (file ID 6749376).

Scope is unchanged from the entry above: planning and audit-stage only. The remaining Pending items stay pending: whether the annotation covers exposure increases only or any shift; the race contract, the cutoff rule specifics and the development-matrix split. The precision floor and minimum flagged count remain held until the data audit is closed. No durable pin location is set by this note. No download of model data, fitting, training or scoring is authorized by it.

## Dated note, 2026-12-15: durable pin and assay-type lookups

Within the scope of this entry, the Dataverse release file is pinned in the repository at `cyp/data/herg_karim_dataverse_vpzuhm_2026-12-15/` (file hashes in `SHA256SUMS` and `PROVENANCE.txt` in that directory). The partition mapping is `partition_assignment.csv` in the same directory; the loader reads the raw file in row order and takes partitions from that file, and TDC get_split is not used. The GitHub CardioTox files are used for membership mapping only and are not stored in the repository.

The ChEMBL and BindingDB assay-type lookups under item 6 are run. Their pulls are held in transient scratchpad and are not pinned. Results and caveats are in `notes/Tripwire_hERG_001.md` and `notes/Tripwire_hERG_001_supporting.md`.

The durable pin location Pending item is resolved by this note. The remaining Pending items stay pending: whether the annotation covers exposure increases only or any shift; the race contract, the cutoff rule specifics and the development-matrix split; the precision floor and minimum flagged count; whether to pin the ChEMBL and BindingDB pulls; how assay class is treated in the race. No download of model data, fitting, training or scoring is authorized by this note.

## Dated note, 2026-12-15: pooled race, exposure increases only, timing of the precision floor; pins and panel overlap done

Within the scope of this entry (planning and audit stage; no run authorized), the following are decided. The original text above is unchanged.

1. Race structure and assay class. The race stays pooled: one pooled development matrix and one winner. Electrophysiology, binding and unknown assay-class slices are report-only and have no effect on arm selection, the cutoff or the freeze. This resolves the Pending item on how assay class is treated in the race. The exact definition of the unknown slice is not decided. The working interpretation, offered for confirmation only, is that unknown includes compounds with only flux/fluorescence or other/unspecified assay descriptions, mixed-class compounds, and compounds with no ChEMBL assay description, assigned by each compound's ChEMBL exact-IC50 assay classes using the heuristic keyword classes; only about 60 percent of file compounds match ChEMBL. An explicit decision on the slice definition is required before the race contract.

2. Flag coverage. The annotation applies to predicted exposure increases of the victim only. This resolves the Pending item on exposure increases versus any shift.

3. Precision floor, minimum flagged count and cutoff. These are determined from development-set results and are not set by this note. The P-gp values are not reused by default. This replaces the audit-complete timing stated in item 5 of the entry above. The hERG-specific targets still require an explicit decision entry before the sealed test.

4. Audit-stage data steps. The overlap of the 36-drug P-gp reference panel with the hERG file and the durable pins of the ChEMBL and BindingDB pulls are within scope and are done: `cyp/data/chembl37_herg_chembl240_ic50_2026-12-15/` and `cyp/data/bindingdb_herg_q12809_2026-12-15/` (hashes in `SHA256SUMS` and `PROVENANCE.txt` in each directory). This resolves the Pending item on pinning the pulls. Results are in `notes/Tripwire_hERG_001.md` and `notes/Tripwire_hERG_001_supporting.md`.

Remaining Pending items: the exact definition of the report-only slices; the race contract and the development-matrix split; the cutoff, precision floor and minimum flagged count after development results; whether and how the annotation and its limitation line are worded. No download of model data, fitting, training or scoring is authorized by this note.

---

# D068 — hERG Blocker Head: Race Contract, Development Split and Report-Only Assay-Class Slices (Tripwire hERG, additive; exploratory branch)

**Decision date:** 2026-12-15

**Status:** Approved for writing the code, config, tests and split artifacts only. No run, execution, Slurm submission, test scoring or sealed-partition load is authorized. Tests, the split run, local timing and the development race are later separate steps. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D055, D056, D067 and its dated notes, and `notes/Tripwire_hERG_001.md`. This decision fixes the hERG race contract under D067 and resolves the D067 Pending items on the report-only slice definition, the race contract and the development-matrix split. D067 text is unchanged.

### 1. Data

- Source: the pinned tab in `cyp/data/herg_karim_dataverse_vpzuhm_2026-12-15` (SHA-256 `b47cbff0d65bbb5c6ade5ecd4c5bab20158c6cbf631a68f355efbe7e5fafc099`), read in row order with `partition_assignment.csv` (SHA-256 `98fc11834e83e5153cfd5ec5bc2a16678c1ad120cca7e3096d52e0856b96c011`). Both hashes are written in the frozen config and checked at load. TDC get_split is not used.
- Label Y: 1 = IC50 below 10 uM. The head gives a continuous blocker score; the yes/no flag is that score at a cutoff fixed on development data.
- Hygiene as D056: unparseable rows are dropped; the same full InChIKey with the same label is collapsed; the same full InChIKey with conflicting labels is dropped and counted. The grouping identity is the InChIKey connectivity block. Connectivity blocks holding rows with conflicting labels (stereoisomer or form variants) are kept as separate rows in one group and reported.

### 2. Split

- Only the training block (partition train) is split, by the D055 and D056 method: Bemis-Murcko scaffold groups without chirality; groups sharing a connectivity block kept together; groups of at least 8 compounds go to development; about 20 percent of the small groups form the sealed internal holdout; no label stratification; date seeds copied from the P-gp config. [Superseded by the Correction (2026-12-15, same day): holdout size, below.] ~~The D055 rule is kept as is, so the holdout is a smaller fraction of the training block than 20 percent; a larger fraction is not adopted.~~
- External test sets I (44), II (41) and III (740) remain separate sealed partitions, are never merged into development, and are not loaded before the winner is frozen.
- Development matrix: 5 repetitions times 5 folds times 3 seeds, 75 members. The run stops if any development validation fold lacks a class.

### 3. Race arms and metric

- Arms as D056: A class-weighted L2 logistic on the frozen updated-T121 embedding (D056 grid, selection and tie rule); B LightGBM on ECFP4 radius 2, 2,048 bits; C LightGBM on the 600-dimensional embedding; D single-output Chemprop-style head on the frozen encoder through the unchanged pgp_head. Settings are those of `cyp/artifacts/d056_pgp/pgp_config_v1.json` (SHA-256 `62f9b04936af879b47f93e1a1b435041d2689d85c11903b8c79c8c746f6e10e1`).
- No fine-tuning. The fine-tune trigger is reported only.
- Member-to-checkpoint rule as D055 section 4: the updated-T121 cell with the same repetition, fold and seed; encoder state hashes before and after; the reference gate applies.
- Primary metric: mean per-member validation AUPRC, with prevalence beside it and AUPRC minus prevalence; AUROC secondary. Ties go to the simpler arm in the order A, B, C, D.
- The race is pooled: one development matrix, one winner.

### 4. Report-only assay-class slices

Four buckets, defined on each file compound by its ChEMBL exact-relation ("=") hERG IC50 values (pin `cyp/data/chembl37_herg_chembl240_ic50_2026-12-15`, matched on full InChIKey) and the heuristic keyword assay classes:

- electrophysiology: all values in the electrophysiology class;
- binding: all values in the binding class;
- both: values in both the electrophysiology and the binding class (any further class allowed);
- unknown: everything else (mixed with other classes only, flux/fluorescence, other/unspecified, and compounds without a ChEMBL exact value).

The slices never affect selection, the cutoff or the freeze. The "both" slice is small, so its per-member values are noisy. The keyword rules and a slice-table hash are frozen before the race.

### 5. Cutoff and precision floor

- The cutoff is the lowest score cutoff that maximizes pooled development recall subject to a precision floor and a minimum flagged count, on scores that are the mean over the 15 members that held each compound out.
- The precision floor and the minimum flagged count are proposed from the development precision and recall table in a separate decision entry before freezing. The P-gp value of 0.85 is not reused by default. If no cutoff qualifies, the head stays research-only.
- A report-only prevalence-adjusted precision is given at assumed blocker rates of 0.20, 0.10 and 0.05 beside the dataset rate, labelled illustrative (it assumes the sensitivity and false-positive rate carry over; no selection role). External test III has a measured prevalence of 4.6 percent (34 of 740), which gives a measured low-prevalence precision check.

### 6. Later sealed scoring (separate explicit step)

After the winner and cutoff are frozen and read back, the winner scores the internal holdout and external sets I, II and III once each as a 75-member ensemble mean, reporting AUPRC, prevalence, precision, recall and flag count for each, with no retuning. Sets I and II are descriptive only; pooling of the external sets is not used. Diagnostics: with and without the 8 connectivity blocks shared between external sets I and II and the training block (6 and 2), and with and without the 102 blocks shared with the CYP inhibition pool.

### 7. Code and checks

Authorized to be written: herg_data.py, herg_run.py, herg_config_v1.json, a slice-table builder and tests (test_herg_pipeline.py), adapted from the P-gp versions; the frozen P-gp files are unchanged. Checks required before any run: pinned inputs and config hashes verified at load, the fold-support check, the encoder reference gate, a smoke test, and a one-member interactive CPU timing extrapolated to 75 members against the requested wall time, never benchmarked through Slurm. Code and input hashes are verified before any Slurm submission.

## Authorized

Writing the code, config, tests, slice-table builder and split artifacts listed in section 7. Later, in separate explicit steps: tests, the split run, local timing, the development race, the winner and cutoff freeze, and one sealed scoring.

## Not authorized

- any run or execution;
- test scoring;
- loading any sealed partition or the external sets before the winner is frozen;
- any Slurm submission;
- reading any sealed or TDI label file;
- any change to D052 to D056 or the frozen P-gp files;
- annotation, GUI or README changes;
- PK work;
- percent-block modelling.

## Correction (2026-12-15, same day): holdout size

The D055 rule (sub_data.assign_test) takes whole small groups in seeded random order until the sealed internal holdout reaches about 20 percent of compounds. The holdout is drawn only from small groups and is about 20 percent of the training-block compounds, not a smaller fraction. The decision to keep the D055 rule unchanged stands. The exact holdout fraction and fold support come from the split run.

## Dated note, 2026-12-15: smoke-test requirement met by the one-member timing run; development race authorized to run locally

The original text above is unchanged except for the correction note.

1. Smoke test. The one-member interactive CPU timing run (cell 0: build, reference gate, embedding of all 9,914 development structures, head fit) counts as the smoke test required by section 7. No separate few-cell smoke run is required and `herg_run.py` is not changed. This waiver covers only the smoke-test requirement and does not extend to any other section 7 check. The timing run did not exercise writing and reading validation predictions across members, the race summary, or the threshold step on real output.

2. Development race. The 75-member development race may be run next, locally on CPU, with no Slurm submission, output `analysis/herg_001_race_20261215`. The timing result, reference gate and input hashes are in `notes/Tripwire_hERG_001.md` and `notes/Tripwire_hERG_001_supporting.md`.

Not authorized by this note: any Slurm submission; loading or scoring any sealed partition or the external sets; test scoring; freezing the winner or the cutoff; setting the precision floor and minimum flagged count (a separate explicit decision entry remains required); any change to D052 to D056 or the frozen P-gp files; annotation, GUI or README changes; PK work; percent-block modelling.

## Pending

The precision floor and minimum flagged count; the wording of the annotation and its limitation line; flag integration (a separate step after the sealed scoring).

## Governing principle

The winner and cutoff are chosen on development evidence only from one shared partition, ties go to the simpler arm, and sealed partitions are scored once.

---

# D069 — hERG Arm C: Development-Only Nested LightGBM Capacity-Ladder Challenger Study (Tripwire hERG, additive; exploratory branch)

**Decision date:** 2026-12-16

**Status:** Approved as a development-only study. Authorized: writing `cyp/scripts/herg_challenger.py` and `cyp/tests/test_herg_challenger.py` (adapted from `herg_run.py`; frozen files unchanged); frozen-encoder embedding inference for the 75 members with the embeddings saved for reuse; one one-member interactive CPU timing of rung 3 before any full run. No Slurm submission is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading. D069 is the next free number at the time of writing; the separate precision-floor and minimum-flagged-count decision (D067, D068 Pending) is not part of this entry and takes the next free number when made.

## Decision and scope

Context: D055, D056, D067, D068 and `notes/Tripwire_hERG_001.md`. This decision authorizes a nested development study of whether more LightGBM capacity improves hERG arm C (LightGBM on the 600-dimensional frozen updated-T121 embedding). Arm C, its configuration, its frozen cutoff 0.6335750873333333 and all D068 files remain unchanged. The study is development evidence only and is not independent validation. Labels, split, encoder, data and class weights are unchanged.

Reason: the LightGBM settings of arm C are the untuned TDI configuration (frozen 2026-12-10 in the TDI head race, item 5 of that decision; copied unchanged into D055, D056 and D068). No training metrics were recorded in the race, so underfitting is a hypothesis, not a conclusion.

### 1. Capacity ladder

Three rungs, replacing an earlier 12-point proposal:

| Rung | num_leaves | max_depth | min_child_samples |
|---|---|---|---|
| 1 (current arm C) | 15 | 4 | 20 |
| 2 (depth alone) | 15 | 6 | 20 |
| 3 (extra leaves at the deeper setting) | 31 | 6 | 20 |

Fixed: objective binary, n_estimators 300, learning_rate 0.03, subsample 0.8 with subsample_freq 1, colsample_bytree 0.3, reg_lambda 5.0, deterministic, force_row_wise, no class weights, no early stopping, seed equal to the member seed, one LightGBM thread. At max_depth 4 a tree holds at most 16 leaves, so num_leaves above 16 is inert at depth 4; depth 6 allows up to 64 leaves.

### 2. Nested design

- Outer members: the 75 existing members (repetitions 1 to 5, folds 1 to 5, 3 seeds), each mapped to the updated-T121 cell with the same repetition, fold and seed.
- Outer training pool: the four other development folds of the member's repetition. Inner folds: those same four existing folds (train on three, validate on one; pooled inner out-of-fold scores). No new split. No scaffold group or connectivity block is split across folds in any repetition.
- Per outer member and rung: 4 inner fits and 1 outer refit on the whole outer training pool. Total 75 x 3 x (4 + 1) = 1,125 fits (900 inner, 225 outer).
- Selection per outer member: highest inner pooled AUPRC; ties go to the lower rung. Outer labels never enter selection or any cutoff.
- Encoders were trained on CYP inhibition-pool molecules and never saw hERG labels; 59 development structures overlap the pool structurally.
- Every inner fit records training and inner-validation AUPRC and log loss at every boosting round. The rung-1 inner fits supply the current-configuration metrics; no separate rerun.

### 3. Reading rule

Improvement in both training and inner validation with more capacity supports underfitting. Better training without better inner validation is a reason not to add capacity. Rung 2 minus rung 1 is the effect of depth alone; rung 3 minus rung 2 is what extra leaves add. Fixed-rung comparisons against arm C are descriptive only.

### 4. Win rule (fixed before fitting)

Formal comparison: the nested-selected challenger against the saved original arm C on the same outer development folds.

Comparison A: target false-positive rate 0.1163 (original arm C at its frozen cutoff: 549 false positives of 4,720 non-blockers; recall 0.5995). Within each outer member, the challenger and the rung-1 fits each take a cutoff from their own inner out-of-fold scores such that the inner false-positive rate is at most 0.1163; the cutoff is applied to the member's outer fold; recall and realized false-positive rate are reported per member; the comparison is paired over the 75 members with a bootstrap over scaffold groups.

The challenger wins only if all of the following hold:

1. mean paired recall gain of at least +0.02 with a 95 percent interval excluding 0;
2. challenger realized false-positive rate no more than 0.01 above that of rung 1;
3. gain positive in at least 4 of the 5 repetitions;
4. comparison B (pooled 15-member-mean scores; challenger recall at false-positive rate 0.1163; outer labels used only to evaluate) has the same sign and a gain of at least +0.02;
5. pooled out-of-fold AUPRC within -0.005 of arm C's.

Reported alongside: AUPRC; non-basic and basic subgroup counts and miss rates (current arm C: non-basic 871 misses of 1,187 blockers, 0.734; basic 1,209 of 4,007, 0.302; rough SMARTS proxy); the clear functional subset (22 non-basic). Any challenger operating cutoff is chosen from inner scores, never from outer labels; the numeric cutoff of arm C is not assumed to transfer.

### 5. Checkpoint mapping check

From the race summary: 75 unique (repetition, fold, seed) and 75 unique checkpoint hashes; all 75 reference gates within 1e-5 (maximum 1.20e-06); all 25 split manifests equal the recorded hashes and `FREEZE_RECORD.json` on disk. Not checked against CoreHPC manifests; checkpoint files not re-hashed.

### 6. Limitations

Development-only and selection-biased; not independent validation. Inner fits train on about 60 percent of development data against about 80 percent for outer fits. No hERG embeddings are saved yet and per-fit LightGBM time is unmeasured.

## Not authorized

- any Slurm submission;
- any change to arm C, its configuration or its cutoff 0.6335750873333333, or to any D068 file;
- selecting a winner or freezing anything;
- the full 1,125-fit run before the one-member rung-3 interactive CPU timing has been seen;
- loading the internal holdout or external sets I, II and III, or any sealed set;
- reference-panel access;
- flag integration, GUI or README changes;
- setting the precision floor and minimum flagged count (a separate explicit decision entry remains required);
- any change to D052 to D056, D067, D068 or the frozen P-gp files.

## Governing principle

A challenger configuration is judged only on evidence in which its selection and cutoff never use the outer labels, against thresholds fixed before fitting; otherwise the frozen arm C stays.

---

# D070 — hERG Rung 3 Head: Precision Floor 0.85, Minimum Flagged Count 500 and Development Cutoff; Head Chosen for the Sealed Scoring (Tripwire hERG, additive; exploratory branch)

**Decision date:** 2026-12-16

**Status:** Approved as a decision on the precision floor, the minimum flagged count, the development-derived cutoff and the choice of head for the later sealed scoring. Nothing is frozen by this entry. No run, Slurm submission, test scoring or sealed-partition load is authorized. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D068 section 5, D069 and `notes/Tripwire_hERG_001.md`. This decision sets the two values that D067 and D068 left pending, for the hERG head built on the arm C embeddings with the D069 rung 3 setting (num_leaves 31, max_depth 6, min_child_samples 20, 300 rounds).

### 1. Precision floor and minimum flagged count

The cutoff rule of D068 section 5 is applied with a precision floor of 0.85 and a minimum flagged count of 500, on the pooled development scores that are the mean over the 15 members that held each structure out. The floor and the count are not relaxed. If no cutoff qualified, the head would stay research-only; one qualifies.

### 2. Development-derived cutoff

The cutoff under this rule is 0.616494325213164. It flags 3,978 distinct structures: TP 3,382, FP 596, FN 1,812, TN 4,124; precision 0.85018; recall 0.65114; false-positive rate 0.12627. Evidence: `analysis/herg_001_challenger_threshold_20261216/rung3_threshold_table.csv` (SHA-256 `081c002cfc107690f85e12488980119c6f04360559594f11fdb461e481874d24`); report SHA-256 `d22231165caec05ff779692186540abdb98a6f450d07dbfaf7a953ad8c1b7130`; member manifest SHA-256 `b91506dd87bf0e54af09c2a2e7641e7c4a896199c8197829428291e2ae83cb6d`; pooled scores SHA-256 `aa55e08fa733a292594a0309dd1b7667ebf76065b172613808b0e53fbf6a3bda`. It is a development estimate with 15 held-out scores per structure; the later sealed ensemble averages 75 members, so its score distribution differs.

### 3. Head chosen for the sealed scoring

The head to be evaluated in the later sealed scoring is the challenger rung 3 head. The old arm C cutoff 0.6335750873333333 is superseded for the hERG head only as a reference; it is not changed or deleted from any record, and arm C, its configuration and D068 files remain unchanged.

## Authorized

Recording the floor, the count, the development cutoff and the choice of head.

## Not authorized

- freezing the winner, the head configuration or the cutoff; the frozen-head configuration with readback, a test path for the rung 3 head and the explicit sealed-scoring authorization are separate later steps;
- any sealed scoring, loading of the internal holdout or external sets I, II and III, or reading any sealed or TDI label file;
- any Slurm submission;
- any change to arm C, its cutoff 0.6335750873333333, D052 to D056, D067 to D069 or the frozen P-gp files;
- flag wording, flag integration, annotation, GUI or README changes, and the README rationale (not decided here);
- PK work; percent-block modelling.

## Pending

The wording of the annotation and its limitation line; flag integration (a separate step after the sealed scoring); the frozen-head configuration, test path and sealed-scoring authorization.

## Governing principle

The floor and count are fixed before any sealed scoring and are not relaxed afterward; a cutoff is derived from development evidence only, and if none qualifies the head stays research-only.

---

# D071 — hERG Rung 3 Head Ships as the hERG Head for v1; Flag Wording and Flag Integration Deferred (Tripwire hERG, additive; exploratory branch)

**Decision date:** 2026-12-16

**Status:** Approved as a decision that the rung 3 head ships as the hERG head for v1. The flag wording, the limitation line, flag integration and the README rationale remain pending. Work stays on branch tripwire-extension; no merge into main before Stanford finishes grading.

## Decision and scope

Context: D067, D068, D069, D070 and `notes/Tripwire_hERG_001.md`. The hERG head for v1 is the rung 3 head: LightGBM on the 600-dimensional frozen updated-T121 embedding with num_leaves 31, max_depth 6, min_child_samples 20 and 300 rounds, as set in D069 and D070. The frozen head configuration is `cyp/artifacts/d068_herg/herg_head_rung3_v1.json` (SHA-256 `c9e04c0514770631df9ef9ea424290b5caaf2d367e9bbd0c984514b3c840975a`). A structure is flagged when its score, the mean of the 75 member predictions, is at least the cutoff 0.616494325213164. The D070 precision floor 0.85 and minimum flagged count 500 are unchanged. The head, the cutoff and the sealed result are unchanged by this decision.

Evidence: the single sealed scoring of this head and cutoff in `analysis/herg_001_sealed_20261216` (one scoring of the frozen head and cutoff, authorized in conversation immediately before it ran; hashes in `notes/Tripwire_hERG_001_supporting.md`). The sealed scoring is not repeated.

Precision depends on prevalence. External test III (prevalence 0.0459) gives precision 0.145 at recall 0.559, against holdout precision 0.8755 at prevalence 0.537. Any flag wording must account for this dependence. The wording itself is not decided here.

## Not authorized

- any repeat or further sealed scoring, any retuning, or any change to the head, its configuration, the cutoff, the floor or the count;
- the flag wording and limitation line, which are deferred until the backend is wired to the front end;
- flag integration, which follows that wiring and is a separate step;
- any README, GUI or annotation change; the README rationale for leaving percent hERG block out of v1 stays pending;
- PK work; percent-block modelling;
- any Slurm submission;
- any merge into main;
- reading any sealed or TDI label file;
- any change to D052 to D056, D067 to D070 or the frozen P-gp files.

## Pending

The wording of the annotation and its limitation line; flag integration; the README rationale.

## Governing principle

A head ships on a cutoff and floor fixed from development evidence before the single sealed scoring; the sealed result informs how the flag is worded and does not alter the head or cutoff.

---

# D072 — Victim-Side P-gp Substrate Head: Planning and Prefit Scope (Tripwire-CYP, additive; exploratory branch)

**Decision date:** 2026-12-16

**Status:** Approved as a decision on the design and the scope of planning and prefit work only. Nothing is frozen by this entry. No model inference, fitting, cutoff choice, Slurm submission, sealed-label read or report wiring is authorized. Work stays on branch tripwire-extension; no commit and no merge into main before Stanford finishes grading.

## Decision and scope

Context: D055, D056 and `notes/Tripwire_CYP_017.md`. A victim-side P-gp substrate head is built. Its purpose is that a future report may add a possible transporter-interaction note when the perpetrator is flagged as a P-gp inhibitor and the affected drug is predicted to be a substrate. The head provides no exposure estimate and no verdict change; the report is not wired in this pass.

### 1. Source

Esposito et al. 2020 only (J Chem Inf Model 60:4730, doi 10.1021/acs.jcim.0c00525), supplementary file si_002, `public_dataset_human_pgp_1114_compounds.csv` (supplement URL https://doi.org/10.1021/acs.jcim.0c00525.s002). No pooling with the Wang data. The license is verified before pinning, and the source and file hashes are recorded in the repository data-pin convention. The expected content is 1,115 deposited rows, with measured efflux ratio at least 5 for substrates and at most 1 for non-substrates.

### 2. Hygiene

The D055 hygiene applies: same-label duplicates are collapsed by full InChIKey (25 rows expected), and the single exact-structure conflict (CHEMBL1089502 / CHEMBL1089302, 2 rows) is removed. The expected clean set is 1,088 structures (703 substrates, 385 non-substrates). The alfentanil record (CHEMBL634) and the assay's stated efflux-ratio orientation are flagged for review and are neither flipped nor dropped. The work stops if the counts do not reconcile.

### 3. Split and overlap

The saved D055 substrate and D056 P-gp split configurations are used with the repository allocator and seeds: test seed 20261211, fold seed base 20261212, test fraction 0.2, large-group minimum 8, 5 folds by 5 repetitions, 3 member seeds. Large groups are forced to development; the holdout is drawn from small groups only; remaining small groups go to development. The work stops rather than change the split if class support fails or overlap handling is unresolved. Overlap is checked against the existing training pools, the protected sets and the candidate reference panel, using permitted structure manifests only. The 38-drug substrate list is inspected as candidate positives only. Inhibition controls are not used as substrate negatives without separate evidence.

### 4. Comparators

Four comparators in new modules, on the same grouped folds and seeds: A, class-weighted logistic regression on the frozen updated-T121 embeddings; B, LightGBM on ECFP4; C, LightGBM on the frozen embeddings; D, a single-output head on the frozen encoder. Ranking is by mean development AUPRC with prevalence reported; exact ties are broken in the order A, B, C, D. No hERG tuning setting or cutoff is carried over. Existing pipelines are unchanged.

### 5. Stop point

The pass stops before model inference, fitting, cutoff choice, job submission, any sealed-label read and report wiring. The precision floor and the minimum flagged count are not set; they are decided at the prefit review.

## Not authorized

- model inference, fitting, cutoff choice, the precision floor or minimum flagged count (pending the prefit review);
- Slurm submission;
- reading any sealed or TDI label file;
- report, GUI or README wiring; any exposure estimate or verdict change;
- Wang pooling or any source other than the Esposito file;
- flipping or dropping the alfentanil record or the stated orientation without a separate decision;
- use of inhibition controls as substrate negatives without separate evidence;
- any change to D055, D056 or the existing pipelines;
- any commit or merge.

## Pending

Obtaining the supplement file and verifying its license; the real-data hygiene, split and overlap results; whether other training pools join the overlap check; the precision floor and minimum flagged count at the prefit review.

## Governing principle

A substrate head is judged on grouped development evidence against rules fixed before fitting, and the work stops rather than alter the split, the labels or the source when its checks do not reconcile.

## Note (2026-12-17) — Protected-set purge, reserved reference compounds and rebuilt split

Scope: data preparation and split of the P-gp substrate head only. Status: Approved; nothing is frozen; the D072 stop point and the not-authorized list above are unchanged.

1. Before the split, every Esposito row whose connectivity block (same structure normalization as the existing audit) matches a protected test in CYP substrate 014, P-gp inhibition 015 v1, PPB 016 or hERG 001 is removed. The union is deduplicated and shared hits count once. The hERG external sets and the TDI test are checked only against existing, permitted structure-only manifests. Any set that cannot be checked is named and the audit is marked incomplete. Sealed labels are not opened and no protected set is modified.
2. Reserved reference compounds stay out of training. The 36-drug inhibition panel is not a source of substrate negatives. From the 38-drug candidate list only independently supported positives are kept outside both fit and holdout for the reference check. The aliskiren disagreement between the candidate list and the Esposito label is documented without relabeling. The docetaxel holdout label is not opened. PXR, qHTS and ActFound are added to the structure-only training-pool audit; their matches are reported and are not purged unless they also match a protected test or a reserved reference compound.
3. Dev, holdout and the dev folds are rebuilt with the same splitter and seeds (test seed 20261211, fold seed base 20261212, large-group minimum 8, test fraction 0.2). Existing labels and the alfentanil (CHEMBL634) review flag are unchanged.

Interpretation assumptions (assistant-made, not separately decided; an explicit decision entry is required if any should change): (a) independently supported means the candidate-list row carries no contested note; (b) matches to the 36-drug panel are also purged; (c) the 750-structure challenge file `cyp-challenge-TEST-BLINDED.csv` stands in for the TDI test structures, as in CYP-014, and equality with the sealed TDI test structure set is not verified; (d) the PXR blinded test structures are reported only and not purged.

Not authorized by this note: any encoder gate, smoke test, inference, fitting, cutoff, precision floor or minimum flagged count, job submission, sealed scoring or sealed-label read, report wiring, commit or merge; any relabeling of Esposito rows; purging of training-pool matches that are not protected or reserved; treating the audit as complete while hERG external sets I to III and the ActFound corpus remain unchecked.

Evidence and results: `notes/Tripwire_CYP_017.md` and `notes/Tripwire_CYP_017_supporting.md`.

## Note (2026-12-17, later) — Reference panels, protected PXR test, hERG external sets and TDI proxy

Scope: data preparation, split and reference check of the P-gp substrate head only. Status: Approved; nothing is frozen; the D072 stop point and the not-authorized list above are unchanged.

1. The 36-drug inhibition panel stays reserved. Its controls are not a source of substrate negatives.
2. For the 38-drug candidate list, a candidate counts as a positive only if a checked source states P-gp substrate status. Absence of a contested note is not evidence. Aliskiren stays reserved and is reported separately as a disagreement with the Esposito label, outside the headline positive-panel result; its label is not changed. This replaces interpretation assumption (a) of the earlier note.
3. The PXR blinded test structure set is a protected test (zero matches; no split change). The PXR dose-response-curve file is audited only if it contributed to a checkpoint in scope. ActFound is out of scope and its corpus is not pulled from CoreHPC. This replaces interpretation assumption (d) of the earlier note.
4. The hERG external sets I to III are checked only where membership can be verified without opening sealed labels. A new overlap is reported and the split is not changed.
5. Equivalence of the TDI test with the 750 blinded challenge structures must be verified from recorded provenance or a structure-only manifest. Until it is verified, zero overlap with the blinded challenge list is a proxy check only and the audit is incomplete. This replaces interpretation assumption (c) of the earlier note.
6. The 8 connectivity-block overlaps between the Esposito data and the hERG external sets (set I: 1 development compound; set II: 0; set III: 6 development and 1 holdout compounds) are reported only. No purge, no change to the split and no relabeling follow from them. The hERG external sets remain report-only references.

Interpretation (assistant-made, not separately decided; an explicit decision entry is required if it should change): evidence tiers for the 38-drug list, with the headline tier defined as a checked source stating substrate status without hedging, including FDA table footnotes and in vitro label statements; the headline tier is what is reserved.

Not authorized by this note: any encoder gate, smoke test, inference, fitting, cutoff, precision floor or minimum flagged count, job submission, sealed scoring or sealed-label read, report wiring, commit or merge; relabeling of any Esposito row, including aliskiren; purging of hERG external, training-pool or non-headline matches; use of inhibition controls as substrate negatives; treating the audit as complete while the TDI equivalence is unverified.

Evidence and results: `notes/Tripwire_CYP_017.md`, `notes/Tripwire_CYP_017_supporting.md` and `cyp/artifacts/d072_pgpsub/candidate_evidence_v1.csv`.

## Note (2026-12-17, prefit review) — Cutoff procedure: precision floor and minimum flagged count left open

Scope: the cutoff procedure of the P-gp substrate head only. Status: Approved; nothing is frozen; the D072 stop point and the not-authorized list above are unchanged.

1. The precision floor and the minimum flagged count remain open. The values 0.85 and 42 are proposals only and bind nothing. This does not authorize a fit and does not clear any outstanding prefit check.
2. After a separately approved race, the saved out-of-fold development predictions of the winning arm are used to build a tradeoff table: exact score cutoff, distinct flagged count, precision, recall and false-positive rate.
3. The floor and the minimum count are chosen after the table is reviewed and are recorded as development-tuned, as for the hERG head, not preregistered.
4. The cutoff is the one that maximizes development recall while meeting both constraints. If no cutoff qualifies, the head stays research-only.
5. The holdout (209 structures, 206 compounds) stays sealed until the model and cutoff are locked and scoring is separately approved. It is not used to choose the floor, the count or the cutoff.
6. `cyp/scripts/pgpsub_run.py` has no table-only mode, by design. Writing one requires a separate approval.

Not authorized by this note: any race, fit, inference, job submission, sealed scoring or sealed-label read, change to the split, report wiring, commit or merge.

Evidence: `analysis/cyp_017_pgpsub_prefit_review_20261217.md` (sections 2 and 3). The earlier version of the review, which proposed 0.85 and 42, is superseded.

## Note (2026-12-17, tradeoff table) — Precision floor 0.86 and minimum flagged count 42 set; development cutoff for arm C

Scope: the cutoff procedure of the P-gp substrate head only. Status: Approved as development-tuned values; nothing about the model is frozen; the D072 stop point and the not-authorized list above are unchanged.

1. After review of the development tradeoff table, the precision floor is 0.86 and the minimum flagged count is 42. These replace the open status and the earlier 0.85 proposal; the count 42 is unchanged. Both values were chosen after seeing development results from the race winner (arm C, LightGBM on the frozen embedding) and are development-tuned, not preregistered, as for the hERG head.
2. The cutoff is the one that maximizes development recall while meeting both constraints; if none qualifies the head stays research-only. Applied to the development table (pooled score = mean of each structure's 15 held-out predictions; flag when score is at least the cutoff), the cutoff is 0.6590085246666668: 518 distinct structures flagged (446 true positives, 72 false positives, 97 false negatives, 209 true negatives), precision 0.8610, recall 0.8214, false-positive rate 0.2562. The count constraint does not bind. One more flagged structure (519) gives precision 0.8593, below the floor. Report-only precision re-weighted to assumed prevalences is 0.445 at 0.2, 0.263 at 0.1 and 0.144 at 0.05.
3. These are development-matrix numbers and are selection-biased (arm C is the best of four arms; arm A is the best of an l2 grid). Development recall at neighbouring floors, for reference: 0.85, 0.856 (547 flagged); 0.87, 0.779 (486); 0.88, 0.705 (435); 0.90, 0.654 (394).
4. The tradeoff mode in `cyp/scripts/pgpsub_run.py` was added for this table. The holdout was not loaded.

Not authorized by this note: a final model fit on all development data; holdout scoring (the 209-structure holdout stays sealed until the model and cutoff are locked and scoring is separately approved); use of the holdout to choose or change the floor, the count or the cutoff; report wiring; commit or merge. The CHEMBL634 ER treatment, the TDI test equivalence (proxy only) and the evidence-tier interpretation remain open.

Evidence: `analysis/cyp_017_pgpsub_tradeoff_20261217/` (`pgpsub_tradeoff_table.csv`, summary json); hashes in `notes/Tripwire_CYP_017_supporting.md`.

## Note (2026-12-17, holdout scorer) — Scorer design for the 209-structure holdout

Scope: the holdout scorer of the P-gp substrate head only. Status: Approved as a design and for writing and synthetic testing of code; nothing is frozen; the D072 stop point and the not-authorized list above are unchanged.

1. The scorer is the 75 arm C members that produced the development out-of-fold predictions: for each member, the frozen updated-T121 encoder of its cell with the arm C LightGBM head refit on that member's training fold. No refit on all development data is used, because it would be a different model from the one on which the cutoff was set.
2. Every holdout structure is scored by all 75 members; none was trained on holdout rows. The structure score is the mean of the 75 member scores. A structure is flagged when the mean is at or above the stored cutoff 0.6590085246666668 (precision floor 0.86, minimum flagged count 42; not reopened). The development cutoff was set on a mean of 15 held-out member scores per structure; the holdout mean over 75 has the same expected score and less spread.
3. Three modes are written in `cyp/scripts/pgpsub_run.py` and tested on synthetic data: `fit-heads` (development data only; refits the 75 heads, stops unless they reproduce the saved race out-of-fold predictions within tolerance, saves each head and checks the reload, and writes a scorer manifest with head, checkpoint, state, config and script hashes, the cutoff re-derived by the rule from the tradeoff table and the expected holdout hash); `score-holdout` (requires both inference and holdout-scoring authorization flags; verifies the manifest, scripts and hashes; reads holdout identity columns only, not the label column; writes member and mean scores, no labels); `evaluate` (requires the holdout-label authorization flag; joins labels once to the frozen scores; reports confusion counts, precision, recall, false-positive rate, prevalence-adjusted precision, AUPRC, AUROC and a group-level bootstrap interval; applies no pass or fail rule).
4. What counts as a holdout pass or fail is not decided; `evaluate` records pass/fail as null. A development-only averaging-count check (5, 10 and 15 members) is not decided and not written.

Not authorized by this note: running `fit-heads` on real data; holdout scoring; reading holdout labels; any change to the floor, count or cutoff; report wiring; commit or merge. Each of the first three requires its own separate approval.

Evidence: `notes/Tripwire_CYP_017.md` section 9.4 and `notes/Tripwire_CYP_017_supporting.md`.

## Note (2026-12-17, fit-heads run) — Result of the development-only `fit-heads` run; one-line code change

Scope: the holdout scorer of the P-gp substrate head only; a result and a code change within the approved `fit-heads` scope, not a new decision. Status: the scorer is pinned for review; nothing is frozen beyond the manifest; the D072 stop point and the not-authorized list above are unchanged.

1. `fit-heads` ran on development data only, locally on CPU without Slurm, and succeeded on its third attempt after two segmentation faults. All 75 refit heads reproduced the saved race arm C out-of-fold predictions within the 1e-8 tolerance (maximum absolute difference 4.9996e-09, the 8-decimal rounding bound), saved structure IDs matched each member's validation fold, and the cutoff 0.6590085246666668 was re-derived by the rule from the tradeoff table (floor 0.86, minimum count 42; 518 flagged; 446 true positives, 72 false positives, 97 false negatives, 209 true negatives). The scorer manifest pins the heads, config, split, scripts and the expected holdout hash; the holdout file was not opened.
2. Code change within the approved scope: the booster predict used by the reload check and by holdout scoring passes one thread, because reloading a saved head and predicting with the default thread pool conflicts with the torch OpenMP runtime in the same process. The rerun used this code, which differs by this one line from the version reviewed before the run.

Not authorized by this note: holdout scoring; reading holdout labels; `evaluate`; any change to the floor, count or cutoff; report wiring; commit or merge. The holdout pass/fail rule, the development-only averaging-count check, the TDI equivalence (proxy only), the CHEMBL634 ER treatment and the evidence-tier interpretation remain open.

Evidence: `analysis/cyp_017_pgpsub_heads_20261217/pgpsub_scorer_manifest.json`; `notes/Tripwire_CYP_017.md` section 9.5 and `notes/Tripwire_CYP_017_supporting.md`.

## Note (2026-12-17, label-free holdout scoring) — `score-holdout` run

Scope: the holdout scorer of the P-gp substrate head only; a run result, not a new decision. Status: label-free scores exist for the 209-structure holdout; no holdout label has been joined and no holdout performance is known; the D072 stop point and the not-authorized list above are unchanged except as stated here.

1. `score-holdout` ran locally on CPU without Slurm, using the pinned scorer manifest and the pinned holdout file, and succeeded with the environment variable `OMP_NUM_THREADS=1` set; the same command without it ended in a segmentation fault in the OpenMP runtime before any output was written. The variable is required for this process on this machine.
2. Each of the 209 holdout structures was scored by all 75 members; the structure score is the mean of the 75 member scores; a structure is flagged when the mean is at or above the stored cutoff 0.6590085246666668. 138 of 209 structures are flagged (a count of flags only). The score files carry no label field and the summary records that holdout labels were not loaded.

Not authorized by this note: `evaluate` or any join of holdout labels; any change to the floor, count or cutoff; report wiring; commit or merge. The holdout pass/fail rule is not decided and requires an explicit decision entry before `evaluate`. The development-only averaging-count check, the TDI equivalence (proxy only), the CHEMBL634 ER treatment and the evidence-tier interpretation remain open.

Evidence: `analysis/cyp_017_pgpsub_holdout_scores_20261217/`; `notes/Tripwire_CYP_017.md` section 9.6 and `notes/Tripwire_CYP_017_supporting.md`.

## Note (2026-12-17, single descriptive holdout evaluation) — Holdout evaluated once; pass/fail item closed as descriptive only

Scope: the holdout evaluation of the P-gp substrate head only. Status: Approved; the evaluation was run once and is final for the holdout; the D072 not-authorized list above is unchanged except as stated here.

1. The holdout evaluation is descriptive only. No pass or fail rule is set; the open pass/fail item is closed as descriptive only, no rule, and `evaluate` records pass/fail as null.
2. The 209-structure holdout was evaluated once with the frozen scores (mean of 75 member scores) at the cutoff 0.6590085246666668. The cutoff, the precision floor 0.86 and the minimum flagged count 42 were fixed before this evaluation and were not changed by it.
3. The holdout is now opened. It is not used to change the model, the cutoff, the floor or the count.
4. Results are descriptive: 138 of 209 structures flagged (127 substrates; prevalence 0.6077); TP 111, FP 27, FN 16, TN 55; precision 0.8043, recall 0.8740, false-positive rate 0.3293, AUPRC 0.915, AUROC 0.873; group-level bootstrap 95 percent intervals in the evaluation file. Development values at the same cutoff (dev-tuned, selection-biased) were precision 0.861, recall 0.821 and false-positive rate 0.256.

Not authorized by this note: any change to the head, the cutoff, the floor or the count; any second scoring or re-evaluation used for selection; report wiring; commit or merge. The development-only averaging-count check, the TDI equivalence (proxy only), the CHEMBL634 ER treatment and the evidence-tier interpretation remain open.

Evidence: `analysis/cyp_017_pgpsub_holdout_eval_20261217/pgpsub_holdout_evaluation.json`; `notes/Tripwire_CYP_017.md` section 9.7 and `notes/Tripwire_CYP_017_supporting.md`.

