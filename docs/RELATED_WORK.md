# Related work, and how this work compares

Second pass, after the three-cohort TCGA audit and the composition control. Numbers from the eight
benchmark datasets released with Ding 2026 are superseded where marked.

## What the literature already settles

### Marginal coverage hides minority failure

Split conformal prediction meets its marginal target on imbalanced data while abandoning the minority
class, and class-conditional (Mondrian) calibration repairs it at a modest cost in set size. It was
characterised in the many-class regime by
[Ding and Angelopoulos 2023](https://doi.org/10.48550/arXiv.2306.09335) (not read in full) and has
been reproduced across domains since.

The strongest instance is clinical. [Opoku and Banahene 2026](https://doi.org/10.1016/j.ijmedinf.2026.106857)
(not read in full) audit acute kidney injury prediction in 20,401 ICU patients across two hospitals,
developing at one and validating at the other, then repeating in MIMIC-IV and eICU: a marginal rule
met its 90% target overall while covering 14.3% of the patients who developed AKI, and
class-conditional calibration restored 88.4%. They prove that coverage of a class can fall to zero
once the class is rarer than the miscoverage level.

In virtual screening, [Tursunbadalov 2026](https://doi.org/10.48550/arXiv.2607.06605) measures
minority coverage of 64.8% on blood-brain-barrier penetration and 4.2% on clinical-trial toxicity
against a 90% target, reproduced by a random forest, a graph network and a frozen chemical language
model; Mondrian calibration restores 90.3% and 94.6%. Across 15 benchmarks,
[Singh 2026](https://doi.org/10.48550/arXiv.2607.27143) reports marginal minority coverage collapsing
below 1% at an imbalance ratio of 58 to 1 and Mondrian restoring an average of 92.2%. The pattern
recurs for anomaly detection ([AlThani 2026](https://doi.org/10.3390/make8070190), not read in full),
cirrhosis mortality ([Xu and Xu 2026](https://doi.org/10.1016/j.cmpb.2026.109762), not read in full),
food-safety risk ([Radhakrishnan 2026](https://doi.org/10.3389/frfst.2026.1890831), not read in
full), and long-tailed classification, where
[Liu 2026](https://doi.org/10.48550/arXiv.2508.11345) (not read in full) proposes tail-aware
conformal prediction to narrow the head-tail gap. Methodological fixes are a small field of their own:
class-wise rank calibration ([Shi 2024](https://doi.org/10.48550/arXiv.2406.06818), not read in full)
and clustered conformal prediction (Ding and Angelopoulos, above).

**Our class-conditional observations belong to this literature, not to us.** They are reported as
confirmation with citations.

### Resampling distorts fitted probabilities

Correcting imbalance damages the probabilities a model emits. In clinical risk prediction this is
close to consensus: [van den Goorbergh 2022](https://doi.org/10.1093/jamia/ocac093) (not read in
full) examined random undersampling, random oversampling and SMOTE and found all three produced poor
calibration with the minority probability strongly overestimated, while discrimination did not
improve; [Piccininni 2024](https://doi.org/10.1016/j.jbi.2024.104666) and
[Carriero 2025](https://doi.org/10.1002/sim.10320) (neither read in full) agree. For tree ensembles,
[Liu 2026](https://doi.org/10.48550/arXiv.2606.29720) quantifies it on five datasets at imbalance
ratios 1.9 to 70: SMOTE's calibration penalty is small (ECE 0.052 to 0.061, Cliff's delta +0.27),
random oversampling almost identical (0.064, delta +0.26), random undersampling severe (0.395 at
ratio 70), and a single post-hoc Platt or isotonic step removes most of the damage. No prediction sets
and no coverage are evaluated there.

This governs how our result is framed. At the level of fitted probabilities SMOTE's cost is **small**;
at the level of the calibration quantile it is not. With composition held fixed, synthetic calibration
points cut the threshold from 0.904 to 0.632 and coverage falls 9.21 points. The two are compatible —
a mild distortion of the score distribution moves an extreme quantile far more than an average
calibration error — but the paper must say so, or a referee who knows Liu 2026 will read our effect as
contradicted.

### Pre-split resampling is known leakage

[Demircioglu 2024](https://doi.org/10.1038/s41598-024-62585-z) (not read in full) shows oversampling
before cross-validation inflates AUC in radiomics;
[Blagus and Lusa 2013](https://doi.org/10.1186/1471-2105-14-106) (not read in full) examined SMOTE on
high-dimensional class-imbalanced data of the kind used here. The closest prior art is
[Mustafa 2026](https://doi.org/10.3390/s26227125), which frames leakage as an exchangeability
violation that voids the guarantee: a leaky calibration set turns a 90% target into 67% coverage
against 89% clean, a gap of 22.1 points once calibration sets are matched in size and class
composition.

**This is the paper the novelty claim is written against.** Its leakage is near-duplicate images, not
synthetic points: 9% to 59% of test images had an exact copy in training. Its SMOTE demonstration is a
separate tabular study where pre-split oversampling inflates macro F1 from 0.36 to 0.93 — and its own
Limitations section states that the conformal analysis was **not** run there, because too few fatal
records survived a proper split. And it does not relate the coverage loss to the imbalance ratio.

### Finite-sample coverage is a distribution

[Marques 2025](https://doi.org/10.1016/j.spl.2024.110350) gives the exact Beta-Binomial law of
empirical coverage over a finite batch and its limiting Beta law, with a universal tolerance table of
minimum calibration sizes. [Kladny 2026](https://doi.org/10.1016/j.artmed.2026.103462) makes the same
point for medicine: with ten calibration points, 19% of calibration sets fall below 85% coverage at a
90% target. [Barber 2023](https://doi.org/10.1214/23-AOS2276) (not read in full) bounds coverage loss
under general non-exchangeability; [Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101)
(not read in full) is the practitioner reference.

## Contaminated calibration is an established regime

### Theory of corrupted calibration sets

This is the body of work our mechanism belongs to, and the first pass of this review underweighted it.
[Clarkson 2024](https://doi.org/10.48550/arXiv.2407.07700) models calibration scores as a Huber
mixture (1-eps)*pi_1 + eps*pi_2 with a clean test point and bounds clean-test coverage below by
(1-alpha) - eps*d_KS and above by (1-alpha) + 1/(n+1) + eps*d_KS, where d_KS is the
Kolmogorov-Smirnov distance between clean and contaminating score distributions; it proposes
Contamination Robust Conformal Prediction as a correction. For label contamination specifically,
[Sesia 2024](https://doi.org/10.1093/jrsssb/qkae114) (not read in full) characterises the effective
coverage inflation or deflation that random label contamination causes and adapts to it;
[Einbinder 2022](https://doi.org/10.48550/arXiv.2209.14295) (not read in full) studies the label-noise
robustness of conformal prediction, and
[Bashari 2025](https://doi.org/10.48550/arXiv.2502.04807) (not read in full) does the same for outlier
detection with a contaminated reference set.
[Wang 2026](https://doi.org/10.48550/arXiv.2605.06204) (not read in full) shows that the obvious
remedy — trimming suspicious calibration points — is conditioning rather than purification, and that
its effect is governed by the retained law, not by the contamination level alone.
[Huber-contamination work on interval length](https://doi.org/10.48550/arXiv.2610.15458) (not read in
full) reports that without correction intervals contract and clean-test coverage falls, which is the
direction we measure.

**Synthetic calibration points are exactly such a contamination, with eps the synthetic fraction.**
What distinguishes our setting is that eps is not a nuisance to be estimated but a quantity the
analyst sets by choosing a resampling ratio — so the dose-response can be mapped rather than bounded.

### Leakage measured in language models

[Calibration data leakage in language models](https://doi.org/10.48550/arXiv.2612.27189) (not read in
full) reports the same mechanism in an unrelated field, three weeks before this writing: calibration
examples already seen during fine-tuning drive coverage at a 90% target from 90.0% to 59.1%, mean set
size from 2.28 to 0.98, with 8.2% of sets empty; exposing only half the calibration pool gives 81.1%.

Two things follow. The mechanism — contaminated calibration points score too confidently, the quantile
collapses, sets shrink, coverage fails — is **not ours to claim**, and the paper should cite this work
as independent corroboration rather than presenting the mechanism as a discovery. And their
half-exposure result is a two-point dose-response in eps, which makes our six-point imbalance sweep the
denser version of the same curve in a different contaminant.

### Duplication against interpolation

Nobody in the retrieved literature separates synthetic interpolation from plain duplication at the
level of conformal coverage. At the level of probability calibration the two are nearly identical
(Liu 2026: Cliff's delta +0.27 for SMOTE against +0.26 for random oversampling), and
van den Goorbergh 2022 found all three resampling families harmful. Those results predict that
duplication should leak about as badly as interpolation. Our regime D tests that prediction where it
has not been tested; a smoke test is consistent with it.

## Where this work stands

### Methodology compared

| | Mustafa 2026 | Opoku 2026 | LLM leakage 2026 | Clarkson 2024 | This work |
|---|---|---|---|---|---|
| Question | does duplicate leakage void coverage | do feature leakage and marginal coverage inflate ICU results | does calibration exposure void coverage | theory of contaminated calibration | does pre-split resampling void coverage |
| Contaminant | near-duplicate images | whole-stay feature aggregation | calibration examples seen in fine-tuning | abstract eps-mixture | synthetic or duplicated minority points |
| Data | 27,562 traffic images | 20,401 ICU patients, 2 hospitals | 48 fine-tuned checkpoints, 8 settings | synthetic, CIFAR-10N | 2,073 tumours, 3 TCGA cohorts |
| External validation | grouped/repaired splits | second hospital, MIMIC-IV, eICU | held-out test questions | none | held-out tissue source sites |
| Dose-response in eps | no | no | two points (half, full exposure) | bounded, not instantiated | six imbalance levels |
| Composition control | size and class composition matched | n/a | n/a | n/a | regime C, real balanced calibration |
| Mechanism isolated | no | no | no | theoretically | q-hat 0.904 to 0.632 at fixed composition |
| Replication | resampling intervals | 3 further datasets | seeds, scores, strategies | - | 3 cohorts x 6 IRs x 2 splits x 2 models x 30 seeds |

### Results compared

The study now spans three tasks on the same expression matrices, chosen to vary base-model
discrimination while holding platform, pipeline and patients fixed: pathologic stage (AUC 0.52 to
0.65), TP53 mutation status (0.62 to 0.94) and tumour versus adjacent normal (0.999 to 1.000).
32,186 runs in the principal grid, across the three tasks with logistic regression and a random
forest, plus a 2,160-run XGBoost arm on two cohorts, and 7,200 on the benchmark datasets.

| task | AUC | leak, B - Am | invalid configurations, leaked |
|---|---|---|---|
| stage | 0.52-0.65 | 6.63 points | 53 of 72 |
| TP53 | 0.62-0.94 | 5.37 | 46 of 72 |
| tumour/normal | 0.999-1.000 | 2.20 | 18 of 72 |
| **pooled** | | | **117 of 216 (54.2%)**, against 3 of 216 corrected |

The headline is the count, not the average: more than half of all configurations fail the exact
finite-sample validity bound under leaked calibration, against one in seventy when calibration is
carved before resampling.

Our effect sits between its measured neighbours as the mechanism predicts: below the 22.1 points of
duplicated images (Mustafa) and the 30.9 of memorised calibration examples (the language-model
study), above anything in the probability-calibration line, because an extreme quantile is more
fragile than an average. Minority coverage (0.222 on LUSC at its natural imbalance against 0.696
corrected) sits inside the range Tursunbadalov, Singh and Opoku report.

The earlier version of this study, on eight borrowed benchmark datasets, measured 1.47 points and
could not reject validity (p = 0.052). That estimate was bounded by the ease of those tasks.

### Both terms of the contamination bound, and where the bound stops

Clarkson's bound carries the product eps times d_KS. No retrieved paper instantiates either term
empirically; this work maps both, and finds the product form wanting.

The eps axis is swept by the imbalance ratio, which sets the synthetic fraction of the calibration
set. The d_KS axis is swept by base-model discrimination: a sharper model gives real calibration
points low nonconformity too, so synthetic and real score distributions move closer together. Over
18 configurations the leakage cost falls as AUC rises, Spearman rho = -0.850 (p = 8.1e-06), recomputed from `figures/tables/base_auc.csv`; an earlier draft reported -0.863 from a three-seed AUC estimate.

**A prediction fixed before the third arm ran failed.** The linear fit through the 12 configurations
below AUC 0.95 extrapolated to 4.12 points at AUC 1.0; a window of 2.5 to 3.5 was stated in advance;
the observed value was 2.20, 95% CI [2.02, 2.37]. The direction replicated out of sample, the linear
form did not.

**And the two axes are not separable.** The eps curve is an inverted U at weak to moderate
discrimination, peaking between IR 5 and 10, but flattens into a slow monotone rise at AUC near 1.
A product bound does not predict a change of shape. This is reported as a limit on the bound's
descriptive reach rather than as a result about our pipeline, and it is the reason no joint
functional form is fitted.

### Monotone or not: no contradiction

Tursunbadalov reports explicitly that severity scales with imbalance and that "the ordering is
monotone"; Singh reports minority coverage degrading monotonically with imbalance. Our law is
**non-monotone**, peaking between IR 5 and 10. There is no conflict, because the quantities differ:
theirs is the class-conditional shortfall of a *correctly calibrated* marginal predictor, which grows
without limit as the class rarefies; ours is the *extra* loss caused by contaminating the calibration
set, which needs both a large synthetic fraction and enough minority mass for that fraction to matter.
The paper must state this distinction, because a reader who knows those papers will otherwise take our
figure for a contradiction of them.

### What to claim, and what to drop

**Drop as a contribution:** class-conditional minority under-coverage, the coverage/empty-set
identity, and the mechanism of contaminated calibration itself. Report them as confirmation of Ding
and Angelopoulos, Tursunbadalov, Singh, Opoku, Clarkson and the language-model leakage study.

**Claim, narrowly worded:** the measured effect of pre-split resampling on conformal coverage in
genomics, isolated from calibration size by the size-matched regime, from class composition by the
balanced-real regime, and from synthesis itself by the duplication regime; replicated across three
cohorts, three tasks and three learners, and surviving site-preserved external validation.

**Claim as new, with its limit stated:** the dose-response in the contamination fraction, and its
dependence on base-model discrimination. The novelty is that both terms of a published bound are
mapped empirically for the first time, and that the mapping shows the product form does not describe
the data. The non-monotone shape is not claimed as universal — the third arm refutes that.

**Claim with the criterion attributed:** the feasibility audit of the 93 GDC projects. The criterion
is Marques's; what is new is the catalogue-wide application, with 42 of 93 cohorts unable to support
a 95% claim at any tolerance and no TCGA project supporting +/-3%.

**Keep as a case study:** the released-code audit of
[Ding 2026](https://doi.org/10.7717/peerj-cs.3841). It is the illustration, not the result.

**Offer a diagnostic, not a correction.** An alpha-prime adjustment estimated from eps would be
miscalibrated wherever discrimination differs from the fitting set, which our own second axis
implies is everywhere. The defensible recommendation is to report calibration size against the
feasibility criterion, per-class coverage, and the empty-set rate — the last being the only signal
that survives the whole discrimination range.

### Three kinds of leakage, kept apart

The paper controls three distinct leaks, which the adjacent literature treats separately and never
together: calibration leakage, the subject here; feature leakage, which Opoku and Banahene quantify
at +0.151 AUC; and patient leakage across the split, which in these cohorts is acute, since 58 of 59
normal samples in LUAD, 51 of 51 in LUSC and 113 of 113 in BRCA come from patients who also
contribute a tumour. Every task used for a coverage claim takes one sample per case.

### Why the prevalence audit was dropped

Recorded in `PREVALENCE_SCOPING.md`. PubMed returns 14 biomedical papers combining conformal
prediction with SMOTE, oversampling or imbalance, of which one visibly uses SMOTE with conformal
prediction ([Abrar 2026](https://doi.org/10.3389/fmed.2026.1986834), not read in full); the rest use
Mondrian conformal prediction, the correct construction. The wider frame — 170 biomedical conformal
papers since 2023 discussing coverage — is blocked by access: 3 of the 20 most recent have PubMed
Central full text, and 1 abstract in 20 reports a calibration-set size.

## Context on conformal prediction in cancer genomics

[Papangelou 2025](https://doi.org/10.3389/fbinf.2025.1507448) (not read in full) is a perspective
review of conformal prediction in genomic medicine;
[Lysenkova Wiklander 2025](https://doi.org/10.1200/CCI-24-00324) (not read in full) applies conformal
risk control to RNA-seq subtyping of acute lymphoblastic leukaemia across 1,227 samples;
[Lopez-De-Castro 2025](https://doi.org/10.1093/bioinformatics/btaf521) (not read in full) applies
conformal inference to single-cell RNA-seq annotation. None asks whether the cohorts they use are large
enough to support the coverage claim being made.

## Coverage

Except the four PDFs supplied in this project (Ding 2026, Marques 2025, Kladny 2026 and Singh 2026),
the papers read in full here came through a fetch tool's account of their full text rather than the
text itself, so an exact number should be checked against the paper before reuse; the fetches of
Mustafa 2026 and Clarkson 2024 covered part of each page only. Papers marked "not read in full" were
read at abstract or snippet level — Opoku and Banahene 2026 and the language-model leakage study among
them, which matters because the comparison table leans on both. The Zenodo and SSRN preprints named in
the first pass have not had their DOIs checked and are cited by title only.
