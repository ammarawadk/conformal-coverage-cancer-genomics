# Methodology audit

An audit of the leakage study's own methodology. Each risk to the design is stated, then tested
where the data allow it, then either cleared or carried forward as a limitation. Claims the data do
not settle are marked as open, and the failed prediction is recorded with the rest.

Scope: the three-cohort TCGA stage audit (`results/cohorts/stage_audit_full.csv`, 10,800 runs) and the
feasibility table (`results/feasibility/gdc_conformal_feasibility.csv`).

## Risks tested and cleared

### Calibration size does not drive the peak

The headline law is non-monotone: leakage costs little at IR 1, peaks between IR 5 and 10, and falls
again. Because the subsampling that sets the imbalance ratio also changes the sample size, n_cal
follows a curve of the same shape (LUAD: 82 at IR 1, 175 at IR 5, 148 at IR 20). The peak could
therefore be an artefact of calibration size.

Least squares on the 18 cohort-by-IR cells, gap on log IR, log squared IR and n_cal:

| term | coefficient | t |
|---|---|---|
| log IR | +10.53 | +8.87 |
| log IR squared | -2.51 | -6.88 |
| n_cal | -0.0024 | -0.65 |

R squared 0.903. The two imbalance terms carry the fit and n_cal contributes nothing. The marginal
correlation of n_cal with the gap (Spearman rho = 0.42, p = 0.083) is induced by both tracking IR.
**Cleared**, and the regression belongs in the paper, not only in this file.

### Within a cell, size is already matched

Regime Am exists precisely so that the leaked and corrected calibration sets have the same n. Across
all runs A minus Am is 0.18 points while B minus Am is 6.63, a ratio of about 37 to 1. Whatever the
calibration size does, it is not what the comparison measures.

## Risk tested and resolved

### Calibration class composition differs between regimes

This was the strongest objection available to a referee and the first write-up understated it.
Regimes A and Am calibrate on a SMOTE-balanced pool, so their calibration sets are about half
minority. Regime B calibrates on real training data, which is 1/(1+IR) minority: 25% at IR 3, 9.1% at
IR 10, 4.8% at IR 20. Am and B were matched in size and in nothing else, so the measured effect could
have been the calibration set's class mix rather than the syntheticness of its points.

**Regime C settles it.** Calibration comes from the real held-out half of the training split, with the
minority kept whole and the majority subsampled to match it, so the set is real *and* balanced. C
differs from Am only in whether its calibration points are synthetic. Over 10,800 runs on the three
cohorts:

| comparison | points | 95% CI | what it isolates |
|---|---|---|---|
| B - Am | +6.63 | [+6.40, +6.87] | the total leak effect |
| C - Am | +9.21 | [+8.95, +9.49] | synthetic points, composition held fixed |
| B - C | -2.57 | [-2.67, -2.49] | composition alone, both sets real |

The composition term is **negative**: a real but imbalanced calibration set gives slightly lower
coverage than a real balanced one. Composition therefore cannot explain the leak; it works in the
opposite direction and masks part of it. Restricting to the imbalance levels where C is itself
feasible gives +8.73 and -2.30, which does not change the reading.

The mechanism is now measured rather than described. With composition held fixed, synthetic
calibration points depress the conformal threshold from 0.904 to 0.632, and prediction sets shrink
from 1.88 to 1.37:

| regime | calibration set | q-hat | set size | coverage |
|---|---|---|---|---|
| Am | leaked, balanced | 0.632 | 1.375 | 0.8865 |
| C | real, balanced | 0.904 | 1.881 | 0.9787 |
| B | real, natural | 0.851 | 1.611 | 0.9529 |

At IR 1 all three terms are zero (+0.19, +0.26, -0.07), so the negative control survives the
decomposition.

**Caveat that must be stated.** Balancing real data by subsampling the majority shrinks the
calibration set, so C is smaller than Am (80 against 196 pooled). The mean effect of calibration size
on coverage is below half a point in theory and 0.18 points in our own A-versus-Am comparison, so it
cannot account for nine points; but +9.21 should be reported as an upper bound on the synthetic
effect, not a point estimate.

**C diagnoses its own limit with this work's own criterion.** At IR 20 its calibration set falls to 20
samples, at the edge of where ceil(0.95(n+1)) <= n fails, which is the infeasible region mapped by the
feasibility table in the companion analysis. The control is read only where it is feasible, and the
coincidence is worth one sentence in the paper as an internal consistency check.

### Interpolation or any pre-split resampling

Regime C shows that leaked calibration points carry the effect, but not whether *synthetic* points are
special. Regime D answers that: random oversampling duplicates real minority rows before the split, so
D is Am with duplication in place of interpolation, matched in size, composition and proper-training
set.

On TCGA-LUAD (720 paired runs; LUSC and BRCA still running):

| comparison | points | p | what it isolates |
|---|---|---|---|
| D - Am | -0.25 | 0.17 | duplication against interpolation |
| C - Am | +8.92 | 1.1e-102 | the leak, SMOTE arm |
| C - D | +9.17 | 1.1e-98 | the leak, duplication arm |

**Duplication leaks as badly as interpolation.** The causal claim is therefore not "synthetic points"
but "any resampling that precedes the calibration split", which is broader and easier to act on. The
two arms do diverge within imbalance levels (D - Am is +1.5 points at IR 3 and -2.1 at IR 20), so an
interaction exists and should be reported, but the pooled difference is null.

Completed on all three cohorts: D - Am is -0.12 points (p = 0.083), C - Am is +9.21 and C - D is
+9.33. The causal claim is settled: any pre-split resampling, not SMOTE specifically.

## Limitations to state in the paper

### Feature selection reads every sample

Genes are ranked by variance over the whole cohort before any split. Labels are never read, so this is
unsupervised, but the test samples do contribute to the ranking, which is a mild transductive step.
Standard practice in this literature, and it is applied identically to every regime, so it cannot
create a difference between them; it can only shift the absolute coverage level. Worth one sentence,
and worth a sensitivity run with selection inside the split if a referee presses.

### The SMOTE neighbourhood changes with imbalance

k_neighbors is set to min(5, minority count - 1) on the array actually being resampled. At high
imbalance the minority is small, so k falls and synthetic points become more local. k is therefore a
covariate that moves with IR and is not held fixed. It cannot be held fixed without failing outright
at high IR, but the per-cell value of k should be reported.

### Test sets under the site split are uneven

Whole tissue source sites are added in random order until the test split reaches 25% of the data,
skipping a site that would overshoot by more than 35%. Site sizes are very unequal (largest site: 90
of 509 in LUAD, 149 of 1067 in BRCA), so test composition varies across seeds more than under random
splitting, and the minority test count can be small, which makes per-class coverage noisier. The
30-seed average absorbs this; single-cell per-class numbers should not be quoted without their
interval.

### The validity test uses mean test size

The Beta-Binomial null is simulated with each configuration's mean n_test rather than each run's own.
Test sizes vary little within a configuration, so the effect is small, but the test should be rerun
per run before submission.

### The model-dependence claim did not replicate

On the eight borrowed benchmark datasets XGBoost appeared nearly immune and the first write-up called
the defect model-dependent. On LUAD and LUSC with the stage task all three learners lose six to seven
points (LR +7.27, RF +6.28, XGB +6.33), with the same curve by imbalance. The earlier claim was an
artefact of the benchmark datasets and has been withdrawn. The BRCA XGBoost arm hit its time limit
and was not repeated, because the question is answered consistently by two cohorts and three models,
and the TP53 discrimination gradient measures model quality more directly than a third learner does.

### The 72 configurations are not independent

"53 of 72 configurations below the exact 2.5% bound" counts cells that share cohorts, seeds and
feature matrices. It is a descriptive count, not 72 independent tests, and should be worded that way.

### Model quality was not measured until late

The base models' discrimination was measured only after the main grids had run, which was the wrong
order: the measurement costs minutes and the grids cost hours. Five-fold AUC on the stage task is
0.52 to 0.65, and on TP53 0.62 to 0.94. Two consequences follow. The validity result is unaffected,
because the conformal guarantee is model-agnostic and regime B delivers 0.9529 even at AUC 0.52 —
which is the guarantee working. But the clinical framing must go: no claim about clinicians losing
late-stage patients can rest on a model at AUC 0.52.

The TP53 arm was added to fill the gap. A decision rule was fixed before measuring — run it if AUC
falls between 0.70 and 0.90, drop it above 0.93 — and then departed from, because the measurement
returned a gradient (0.62, 0.83, 0.94) rather than a single point, which answers a better question
than the one the rule was written for: whether the leakage effect depends on model quality. The
departure is recorded here rather than quietly absorbed.

TP53 itself was dropped from the features. The literature is split on where the signal lives: one
head-and-neck study found that removing TP53 took the AUC to chance, while a breast study found TP53
expression alone useless and the signal carried by a downstream panel. Truncating mutations lower
TP53 mRNA through nonsense-mediated decay, so leaving the gene in risks measuring that decay rather
than a biological programme. It was in the top 5,000 variable genes only in LUSC.

### Three tasks, one assay, three models

Pathologic stage, TP53 status and tumour versus normal from bulk RNA-seq, with logistic regression, a random forest and
XGBoost. Generalisation beyond bulk expression in TCGA should not be claimed. The tumour-versus-
normal arm is reported only as the degenerate case: that task is near-perfectly separable, so
prediction sets collapse to singletons or empty sets and coverage plus empty rate equals one by
construction, which is why the stage task replaced it.

### The tumour/normal arm has duplicate cases

The stage task takes one sample per case. The tumour/normal feature matrices do not: they contain
same-case tumour and normal pairs and replicate aliquots (01A and 01B). That is acceptable for the
degenerate-case illustration but those matrices must not be used for a coverage claim.

### Regime A reproduces a pattern, not a specific paper's claim

Regime A is the ordering found in the released code audited in
`docs/FINDING_ding_code.md`. In the cohort study it stands for a
practice, not for any one group's stated method, and the paper should say so to avoid asserting what
a given paper's text claims.

## What this audit changes in the write-up

1. The causal claim is "any pre-split resampling", not "SMOTE" and not "synthetic points": regime C
   shows the leak carries the effect and regime D shows duplication does the same harm.
2. The n_cal regression is reported, not merely the correlation, because the confound is obvious
   enough that a referee will raise it.
3. The composition difference is stated in the methods table, not buried.
4. Per-cell k, and the site-split construction, are reported.
5. "53 of 72" is worded as a descriptive count over dependent cells.

## What the literature audit adds

Re-reading the field against these results (`docs/RELATED_WORK.md`)
changes three things in the methods write-up.

**The mechanism is not ours to claim.** Contaminated calibration is an established regime: Clarkson
2024 bounds the coverage gap by eps times the Kolmogorov-Smirnov distance between clean and
contaminating scores, Sesia 2024 characterises the coverage inflation or deflation from label
contamination, and a December 2026 study of language models reports coverage falling from 90.0% to
59.1% when calibration examples were seen during fine-tuning. The methods section should present our
setting as an instance of that regime, with the novelty in the dose-response rather than the
mechanism.

**eps is a design variable here, not a nuisance.** In every contaminated-calibration paper retrieved,
the contamination fraction is unknown and must be bounded or estimated. In ours the analyst sets it by
choosing a resampling ratio, which is why a dose-response curve can be mapped at all. That should be
stated as the methodological reason this experiment is possible, not left implicit.

**The non-monotone law needs an explicit disclaimer.** Tursunbadalov 2026 states that severity scales
monotonically with imbalance, and Singh 2026 reports the same for minority coverage. Our curve peaks
and falls. The quantities differ — theirs is the class-conditional shortfall of a correctly calibrated
predictor, ours is the extra loss from contaminating the calibration set — and the methods section must
say so, or the result reads as a contradiction of two cited papers.

## A third kind of leakage, caught in our own data

The tumour/normal matrices as first built contained one patient's tumour and adjacent normal as two
rows, plus replicate aliquots (01A, 01B). Across the three cohorts 58, 51 and 113 cases contributed
both classes — essentially every normal sample. Splitting those at random places the same patient on
both sides, so a model can learn the patient rather than the disease. The literature on this task uses
patient-grouped cross-validation for exactly that reason.

Three kinds of leakage have to be kept apart in this paper, and all three are now controlled:
calibration leakage, which is the subject; feature leakage, which Opoku and Banahene quantify and
which our fixed-window features avoid; and patient leakage across the split, which is handled by one
sample per case in every task used for a coverage claim.

The stage and TP53 tasks were built one-per-case from the start. The tumour/normal arm was rebuilt
before it was used, and the earlier degenerate illustration drawn from the uncorrected matrices should
not be quoted.

## A failed prediction, recorded

A window of 2.5 to 3.5 points was fixed in writing before the tumour/normal grid ran, from the linear
fit through the 12 configurations below AUC 0.95. The observed value was 2.20 points, 95% CI
[2.02, 2.37] — outside the window. The direction of the discrimination axis replicated out of sample;
its linear form did not. The claim in the paper is therefore an ordering, not a function, and no
extrapolation beyond the measured range is offered.

## Open design issues, and what to do about them

### Regime C trades size for composition

C fixes the composition objection by balancing real calibration data, but it balances by subsampling
the majority, so its calibration set shrinks: 196 in Am against 80 pooled, and as low as 47 in the
tumour/normal arm and 20 at IR 20 on the stage task. Small calibration sets are conservative, so C
over-covers (0.9730 pooled), and at the extremes it enters the infeasible region mapped by the
feasibility table. The contrasts remain valid because they are paired within cell, but C's absolute
level is not interpretable at high imbalance.

**The fix, if a referee presses:** keep the full real calibration set and apply class weights in the
quantile rather than subsampling — a weighted empirical quantile with weights proportional to the
balanced class prior. That holds size, composition and realness at once, which no current regime
does. It is a small change to `carve` and one more grid.

### No correction is offered, deliberately

The obvious move would be an alpha-prime adjustment estimated from the synthetic fraction, following
Clarkson. Our own results argue against it: the damage is not a function of eps alone, because the
shape of the eps curve depends on where the model sits on the discrimination axis. A correction
calibrated on eps would therefore be miscalibrated wherever discrimination differs from the fitting
set, which is everywhere.

What the evidence does support is a **diagnostic**, and it should be the paper's recommendation:
report the calibration set's size against the feasibility criterion, report per-class coverage, and
report the empty-set rate. The last is the one that survives the whole discrimination range — at
AUC 0.52 the leak shows as low coverage, at AUC 1.0 it shows as empty sets, and a reader who audits
only mean coverage and mean set size sees neither.

### The axes are not separable, so no joint model is fitted

A product form eps times d_KS would license a two-factor model. The tumour/normal arm refutes it: the
eps curve changes shape, not only scale, as discrimination rises. No joint functional form is fitted,
and none should be, on three points of the discrimination axis.

### What is still missing

A cohort outside TCGA. Everything here shares one consortium, one sequencing centre network, one
alignment and quantification pipeline, and overlapping tissue source sites. Three cohorts is internal
replication; one GEO or CPTAC cohort would make it external. This is the single largest remaining
weakness and the cheapest to remove, because the download and preparation scripts take a project
identifier as an argument.
