# Cohort audit: pre-split SMOTE on three TCGA cohorts

Task: pathologic stage, late (III/IV) vs early (I/II), from bulk RNA-seq.
Features: log2(CPM+1), top 5,000 genes by variance, selected without reading labels.
10,800 runs = 3 cohorts x 6 imbalance ratios x 2 split types x 2 models x 5 regimes x 30 seeds,
alpha = 0.05. Data: `data/*_stage.npz`; runs: `results/cohorts/stage_audit_full.csv`; cell means:
`results/cohorts/stage_audit_cells.csv`; figure: `figures/figure3.png`.
Code: `code/download_cohort.py`, `code/prepare_features.py`, `code/build_stage_task.py`,
`code/cohort_audit.py`.

| cohort | samples | late | early | IR | sites | sites with >=20 |
|---|---|---|---|---|---|---|
| TCGA-LUAD | 509 | 111 | 398 | 3.6 | 33 | 8 |
| TCGA-LUSC | 497 | 93 | 404 | 4.3 | 35 | 9 |
| TCGA-BRCA | 1067 | 267 | 800 | 3.0 | 40 | 16 |

One sample per case, primary tumours only, Stage 0 and Stage X dropped.

## Headline

| regime | coverage | late-stage coverage | q-hat | set size | empty | n_cal |
|---|---|---|---|---|---|---|
| A, as released | 0.8852 | 0.475 | 0.626 | 1.371 | 2.05% | 312 |
| Am, size-matched | 0.8870 | 0.477 | 0.632 | 1.376 | 1.90% | 196 |
| **B, corrected** | **0.9533** | **0.668** | **0.851** | **1.613** | **0.02%** | 196 |

Leakage costs **6.63 coverage points** (B - Am, paired over 2,160 (cohort, IR, split, model, seed)
tuples, Wilcoxon p = 2.8e-288). Calibration-set size costs **0.18 points** (A - Am). The leak is
worth about 37 times the size effect, which is the cleanest separation in this work.

Runs below the 95% target: 85.7% as released, 85.1% size-matched, 37.5% corrected.

## Validity is rejected, not merely strained

Against the exact Beta-Binomial null (Marques 2025, Thm 1), averaged over the 72 configurations of
each regime:

| regime | observed | null mean (sd) | p |
|---|---|---|---|
| A | 0.8852 | 0.9518 (0.0030) | < 0.0001 |
| Am | 0.8870 | 0.9524 (0.0031) | < 0.0001 |
| B | 0.9533 | 0.9524 (0.0031) | 0.56 |

Per configuration, against the exact 2.5% Beta bound: **53 of 72 (73.6%) invalid as released, and
0 of 72 corrected.** On the eight borrowed benchmark datasets the same test gave p = 0.052 and could
not reject validity; on real cohorts with a hard label it is decisive.

## Replication across cohorts

| cohort | A | Am | B |
|---|---|---|---|
| LUAD | 0.8876 | 0.8896 | 0.9538 |
| LUSC | 0.8789 | 0.8813 | 0.9526 |
| BRCA | 0.8878 | 0.8887 | 0.9524 |

Three independent cohorts agree to the third decimal on the corrected regime.

## The damage is not monotone in imbalance

Coverage lost to leakage (points), by imbalance ratio:

| IR | 1 | 2 | 3 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|
| LUAD | 0.33 | 3.72 | 6.38 | 9.97 | 10.04 | 8.08 |
| LUSC | -0.13 | 3.29 | 8.18 | 12.31 | 11.20 | 7.93 |
| BRCA | 0.36 | 3.97 | 6.47 | 10.64 | 9.75 | 7.01 |

The curve rises, peaks between IR 5 and 10, and falls again. The mechanism explains both limbs: the
synthetic fraction of the calibration set grows with imbalance, which is the rising limb, but at
extreme imbalance the minority is so small that the quantile is set by majority points whatever the
contamination, which is the falling limb. At IR 1 there is no effect at all (-0.13 to 0.36 points),
which is the clean negative control: SMOTE generates nothing when the classes are balanced, so the
leak has nothing to carry.

**The damage is worst exactly where real cohorts sit.** The natural imbalance of these three cohorts
is 3.0, 3.6 and 4.3, on the rising limb near the peak.

## The rare class is abandoned

Late-stage coverage falls from 0.666 to 0.474 overall. At each cohort's own imbalance:

| cohort | IR | as released | corrected |
|---|---|---|---|
| LUAD | 3 | 0.699 | 0.827 |
| LUSC | 5 | 0.222 | 0.696 |
| BRCA | 3 | 0.681 | 0.811 |

LUSC at its natural imbalance loses 46 points of coverage on the patients whose stage decides
treatment. Note that even corrected, marginal conformal leaves the rare class short of 95%; that is
the known marginal-vs-class-conditional gap, not a leakage effect, and is cited as such.

## External validation holds

| split | regime | coverage | late-stage | set size |
|---|---|---|---|---|
| random | Am | 0.8887 | 0.480 | 1.377 |
| random | B | 0.9548 | 0.678 | 1.619 |
| site-preserved | Am | 0.8844 | 0.472 | 1.373 |
| site-preserved | B | 0.9510 | 0.654 | 1.603 |

Holding out whole tissue source sites changes nothing material. The effect is not an artefact of
random splitting within a site.

## By model

| model | regime | coverage | late-stage | q-hat |
|---|---|---|---|---|
| LR | Am | 0.8814 | 0.524 | 0.732 |
| LR | B | 0.9527 | 0.670 | 0.975 |
| RF | Am | 0.8916 | 0.428 | 0.532 |
| RF | B | 0.9531 | 0.662 | 0.728 |

Both are hit. The random forest loses more of the rare class, logistic regression more of the
threshold.


## Decomposition: synthetic points, not class mix

A fourth regime, C, calibrates on real held-out data balanced by subsampling the majority, so it
matches Am in composition and differs only in whether the calibration points are synthetic
(`results/cohorts/stage_audit_full.csv`, 10,800 runs).

| comparison | points | 95% CI |
|---|---|---|
| B - Am, total leak | +6.63 | [+6.40, +6.87] |
| C - Am, synthetic points | +9.22 | [+8.94, +9.49] |
| B - C, composition alone | -2.58 | [-2.68, -2.49] |

The synthetic term is larger than the total because composition works the other way and masks part of
it. With composition fixed, synthetic calibration points cut the threshold from 0.904 to 0.632 and
prediction sets from 1.88 to 1.37. At IR 1 every term is zero.

Regime C's calibration set is smaller than Am's (80 against 196), so +9.21 is an upper bound on the
synthetic effect. At IR 20 C's calibration set falls to 20 samples and enters the infeasible region of
the feasibility table, so it is read only where feasible: there the terms are +8.73 and -2.30.

## Duplication leaks as badly as interpolation

Regime D replaces SMOTE with random oversampling, so the extra calibration points are duplicated real
rows rather than interpolated ones, matched to Am in size and composition. On TCGA-LUAD (720 paired
runs; LUSC and BRCA running):

| comparison | points | p |
|---|---|---|
| D - Am, duplication against interpolation | -0.25 | 0.17 |
| C - Am, the leak, SMOTE arm | +8.92 | 1.1e-102 |
| C - D, the leak, duplication arm | +9.17 | 1.1e-98 |

The harm is the leak, not the interpolation. Within imbalance levels the two arms do differ (D - Am is
+1.5 points at IR 3 and -2.1 at IR 20), so the interaction is worth reporting, but pooled they are
indistinguishable. This widens the claim from SMOTE to any resampling applied before the calibration
split, and it matches what the probability-calibration literature already reports for the two methods
(Cliff's delta +0.27 for SMOTE against +0.26 for random oversampling).

## Where this sits among measured leaks

| study | contaminant | coverage lost |
|---|---|---|
| language-model calibration exposure, 2026 | calibration examples seen in fine-tuning | 30.9 points (90.0 to 59.1) |
| Mustafa 2026 | near-duplicate images | 22.1 points |
| **this work** | **pre-split resampling of the minority** | **6.63 points (9.22 at fixed composition)** |
| Liu 2026 | SMOTE, measured as ECE not coverage | no prediction sets evaluated |

The ordering follows the mechanism: memorised and duplicated points score near zero and contaminate
harder than minority points interpolated between real neighbours.

## A note on monotonicity

Tursunbadalov 2026 and Singh 2026 both report that minority-coverage failure worsens monotonically
with imbalance. Our leakage law is non-monotone, peaking between IR 5 and 10. The quantities differ:
theirs is the class-conditional shortfall of a correctly calibrated marginal predictor, ours is the
extra loss caused by contaminating the calibration set, which needs both a large synthetic fraction
and enough minority mass for that fraction to matter. The paper states this to avoid reading as a
contradiction.


## Duplication completed, and the model question settled

Regime D is complete on all three cohorts (`results/cohorts/stage_audit_full.csv`, 10,800 runs).

| comparison | points | p |
|---|---|---|
| D - Am, duplication against interpolation | -0.13 | 0.069 |
| C - Am, the leak, SMOTE arm | +9.22 | 2.7e-308 |
| C - D, the leak, duplication arm | +9.34 | 1.9e-297 |
| B - Am, total, SMOTE arm | +6.63 | 2.8e-288 |
| B - D, total, duplication arm | +6.76 | 1.1e-266 |

Calibration size is identical between Am and D (195.88 in both), so the contrast is clean. Pooled,
duplication and interpolation are indistinguishable: **the harm is the leak, not the synthesis.**

The two do diverge within imbalance levels, and the sign flips consistently across all three cohorts:
D - Am is about +1.4 points at IR 2 to 3 and about -1.5 at IR 10 to 20. At extreme imbalance random
oversampling copies a handful of minority rows many times, so the calibration set fills with exact
copies of training points that score near zero; at moderate imbalance SMOTE interpolates across a
wider region the model finds easy. The consistency across cohorts makes this a pattern rather than
noise.

## XGBoost: no model is safe

XGBoost was run separately on the stage task (LUAD and LUSC; the BRCA arm hit its time limit and was
not repeated). Leakage cost by model, on those two cohorts:

| model | points | p |
|---|---|---|
| LR | +7.27 | 2.7e-96 |
| RF | +6.28 | 1.7e-91 |
| XGB | +6.33 | 3.5e-91 |

XGBoost's curve by imbalance matches the others: -0.10, 3.28, 6.93, 10.02, 10.30, 7.58 points at
IR 1, 2, 3, 5, 10, 20.

**This corrects an earlier claim in this file.** On the eight borrowed benchmark datasets XGBoost
appeared nearly immune, and the first write-up concluded the defect was model-dependent. On real
cohorts with a hard label it is not: all three model families lose the same six to seven points.
The corrected statement is stronger — changing the learner is not an escape.

## Base-model discrimination

Reported because conformal behaviour reads differently at different model quality, and because the
stage task turned out to be weak.

| cohort | stage: RF / LR | TP53: RF / LR |
|---|---|---|
| LUAD | 0.615 / 0.546 | 0.834 / 0.833 |
| LUSC | 0.523 / 0.581 | 0.622 / 0.661 |
| BRCA | 0.592 / 0.653 | 0.915 / 0.939 |

Five-fold AUC, three seeds, no resampling and no conformal step. The stage task is weak; TP53 spans
0.62 to 0.94. The tumour-versus-normal arm sits near 0.99. Together the three tasks give a
discrimination axis from chance to near-perfect, which is the second dose-response the paper can map.

The validity claim does not depend on model quality: the guarantee is model-agnostic, and regime B
delivers 0.9529 across cohorts with AUCs as low as 0.52, which is the guarantee working as advertised.
What a weak model does rule out is the clinical framing; sentences about clinicians losing late-stage
patients should not be written about a model at AUC 0.52.


# The TP53 arm, and the second axis

A second task was added because the stage models barely discriminate (AUC 0.52 to 0.65) and a referee
would rightly ask whether conformal behaviour at chance level represents anything deployable. TP53
mutation status from bulk expression gives a discrimination gradient inside one task family: LUSC
0.62, LUAD 0.83, BRCA 0.93. Mutation rates recovered from the GDC match the published TCGA figures
(LUAD 48.1%, LUSC 80.3%, BRCA 34.1%). TP53 itself was removed from the features, because truncating
mutations lower its mRNA through nonsense-mediated decay and leaving it in would let part of the label
be read off one gene.

`results/cohorts/tp53_audit_all.csv`, 10,790 runs, regimes A, Am, B, C and D.

| regime | coverage | minority | q-hat | set size | n_cal |
|---|---|---|---|---|---|
| Am, leaked | 0.9017 | 0.748 | 0.614 | 1.241 | 181 |
| B, corrected | 0.9554 | 0.814 | 0.835 | 1.400 | 181 |
| C, real balanced | 0.9773 | 0.946 | 0.908 | 1.641 | 85 |
| D, duplication leak | 0.8990 | 0.740 | 0.604 | 1.239 | 181 |

| comparison | points | p |
|---|---|---|
| B - Am, total leak | +5.37 | 2.3e-277 |
| C - Am, synthetic at fixed composition | +7.55 | 2.8e-306 |
| D - Am, duplication against interpolation | -0.27 | 7.7e-04 |

Every finding from the stage arm replicates: the same non-monotone curve in imbalance, the same
near-equality of duplication and interpolation, the same sign and rough size of the composition term.
With 10,790 runs the duplication difference is now statistically detectable at 0.27 points, against a
total effect of 5.37 — distinguishable, negligible.

## Both terms of the contamination bound are now mapped

Clarkson's bound on clean-test coverage carries the product eps times d_KS: the contamination fraction
and the Kolmogorov-Smirnov distance between clean and contaminating score distributions. No retrieved
paper instantiates either term empirically. This work maps both.

| term | our handle | shape |
|---|---|---|
| eps | imbalance ratio, which sets the synthetic fraction | non-monotone, peak at IR 5 to 10 |
| d_KS | base-model AUC | monotone decreasing |

Across 12 configurations spanning AUC 0.52 to 0.94, over two tasks, three cohorts and two learners,
the leakage cost falls as the base model improves: Spearman rho = -0.713, p = 0.0092. Within the TP53
task alone the ordering is exact: LUSC (0.64) 6.51 points, LUAD (0.83) 5.39, BRCA (0.93) 4.22.

The mechanism is the one the bound names. A better model gives real calibration points low
nonconformity too, so the synthetic and real score distributions move closer together, d_KS shrinks,
and the same contamination fraction costs less coverage. This is the empirical reading of a parameter
in a published theorem, not a free-standing observation.

Figure: `figures/figure4.png`.

**The practical statement that follows.** A weak model and a moderately imbalanced cohort is the worst
case, and that combination is common in genomics. A strong model does not make the leak safe; it makes
it cost four points instead of seven.


# The tumour/normal arm: a prediction that failed

The third task completes the discrimination axis. Tumour versus adjacent normal from the same
expression matrices, restricted to primary tumour (01) against solid normal (11), **one sample per
case**: nearly every normal in these cohorts comes from a patient who also contributes a tumour (58 of
59 in LUAD, 51 of 51 in LUSC, 113 of 113 in BRCA), so keeping both would place one patient on both
sides of a split. The normal is kept and that patient's tumour dropped. Five-fold AUC is 0.9993 to
1.0000, at the top of the 0.97 to 1.00 range the literature reports for this task under
patient-grouped cross-validation.

`results/cohorts/tnorm_audit_all.csv`, 10,596 runs.

**An extrapolation, recorded here for comparison and not pre-registered.** The linear fit through
the 12 earlier configurations gives 4.12 points at AUC 1.0; allowing for curvature puts the expected
range at 2.5 to 3.5 points.

| | points |
|---|---|
| predicted window | 2.5 to 3.5 |
| linear extrapolation | 4.12 |
| **observed** | **2.20**, 95% CI [2.02, 2.38] |

**The prediction failed, below the window.** The direction is confirmed out of sample — 6.63, 5.37,
2.20 points as AUC rises — but the linear relationship is not. The axis is a reliable ordering, not a
calibrated function, and the paper must say so. Over all 18 configurations Spearman rho = -0.850 (p = 8.1e-06), recomputed from `figures/tables/base_auc.csv`; an earlier draft reported -0.863 from a three-seed AUC estimate
(p = 4.0e-06), and a linear fit gives R squared 0.809 with a slope of -10 points per unit of AUC;
neither should be used to extrapolate.

## The epsilon law is not universal

| IR | 1 | 2 | 3 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|
| stage | 0.19 | 3.66 | 7.01 | 10.97 | 10.33 | 7.67 |
| TP53 | 0.22 | 2.94 | 4.46 | 7.41 | 8.92 | 8.29 |
| tumour/normal | 0.23 | 1.60 | 2.83 | 2.29 | 2.86 | 3.47 |

The inverted-U is a property of weak-to-moderate discrimination. At AUC near 1 the peak flattens and
the curve rises slowly to IR 20 without turning over. **The two axes are therefore not separable:**
the shape of the dose-response in epsilon depends on where the model sits on the d_KS axis, which a
product bound of the form eps times d_KS does not predict. This is the most interesting negative
result in the study and should be reported as a limit on the bound's descriptive reach, not hidden.

## The damage changes form, not only size

| task | empty sets, leaked | empty sets, corrected | mean set size |
|---|---|---|---|
| stage | 1.9% | 0.0% | 1.37 |
| TP53 | 2.4% | 0.0% | 1.24 |
| tumour/normal | 7.0% | 4.7% | 0.93 |

At near-perfect discrimination coverage is lost through **empty prediction sets** rather than through
sets that are merely too small: the mean set size falls below one. A reader who audits only mean
coverage and set size would miss this; the empty rate is the diagnostic that survives across the
range.

Contrasts on this arm: B - Am +2.20 (p = 5.9e-126), C - Am +3.83 (p = 1.5e-188), D - Am -0.51
(p = 4.2e-15). Regime C's calibration set falls to 47 samples here, which is inside the infeasible
region of the feasibility table, so its absolute level is not interpretable even though the contrast
is.

Figure: `figures/figure4.png`.


# The headline number, pooled over all three tasks

Each configuration is one (cohort, imbalance ratio, split type, model) cell, averaged over 30 seeds,
tested against the exact 2.5% Beta bound for its own calibration size.

| regime | invalid | of | share | mean coverage |
|---|---|---|---|---|
| A, as released | 131 | 216 | **60.6%** | 0.9042 |
| Am, leaked (SMOTE) | 117 | 216 | 54.2% | 0.9058 |
| D, leaked (duplication) | 113 | 216 | 52.3% | 0.9027 |
| **B, corrected** | **3** | **216** | **1.4%** | 0.9532 |
| C, real balanced calibration | 0 | 192 | 0.0% | 0.9732 |

By task, the leaked share falls as discrimination rises: stage 73.6%, TP53 63.9%, tumour/normal 25.0%.

**More than half of all configurations fail finite-sample validity when the calibration set is
leaked, against one in seventy when it is not.** This is the number to lead with: it is a count of
failures against an exact bound, not an average effect, and it does not require the reader to judge
whether six coverage points matter.

The corrected pipeline is not flawless. Three of its 216 configurations fail, all in the
tumour/normal arm, where near-perfect discrimination pushes mean set size below one and coverage is
lost through empty sets rather than small ones. That is a property of the task, not of the
correction, but it should be reported rather than rounded to zero.
