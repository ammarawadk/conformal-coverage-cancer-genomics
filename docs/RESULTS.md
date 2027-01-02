# Audit results: the eight benchmark datasets

7,200 runs: 8 datasets x 3 models (RF, XGBoost, SVM) x 3 regimes x 100 seeds, alpha = 0.05.
Per-run metrics in `figures/tables/audit_runs.csv`; cell means in `results/benchmark/audit_summary.csv`;
figure in `figures/figure2.png`, rebuilt for the manuscript. Code: `code/audit_experiment.py`.

## Regimes

| | calibration set |
|---|---|
| **A** | as released: SMOTE on the whole training split, then half of the *resampled* pool held out for calibration (contains synthetic points) |
| **Am** | the same leakage, with the calibration set truncated to B's size — isolates leakage from calibration-set size |
| **B** | corrected: calibration carved from the real training data, SMOTE applied only to the proper-training half |

## Headline

| regime | coverage | minority class | empty sets | mean set size | q-hat | n_cal |
|---|---|---|---|---|---|---|
| A  | 0.9435 | 0.8744 | 2.92% | 1.158 | 0.330 | 234 |
| Am | 0.9450 | 0.8774 | 2.84% | 1.161 | 0.333 | 165 |
| B  | **0.9597** | 0.9074 | 1.88% | 1.195 | 0.391 | 165 |

Runs falling below the 95% target: A 53.4%, Am 51.7%, B 35.3%.

## Three findings

**1. Leaked calibration costs 1.47 coverage points.** Paired over 2,400 (dataset, model, seed)
triples, Am - B = -0.0147, 95% CI [-0.0161, -0.0133], Wilcoxon p = 1.0e-84. The mechanism is
visible in the threshold: q-hat 0.333 under leakage vs 0.391 when corrected (p = 1.0e-102).
Synthetic minority points are interpolations between real neighbours, so the model scores them
more confidently than real points; the calibration quantile is pulled down and the prediction
sets come out too small.

**2. Calibration-set size is not the cause.** A (n_cal = 234) and Am (n_cal = 165) differ by
only 0.0015 coverage despite a 40% difference in calibration size, while Am and B, matched in
size, differ by 0.0147; ten times as much.

**3. The damage scales with imbalance.** Coverage lost, per dataset, against the imbalance
ratio: Spearman rho = 0.93, p = 0.0009. At IR ~ 1 the gap vanishes (IM106 -0.01, IM108 +0.01
points); at IR >= 3 it is 2.5-3.6 points (IM102 3.6, IM101 2.7, IM107 2.5). This follows from
the mechanism: SMOTE generates more synthetic points the more imbalanced the data, so more of
the calibration set is synthetic.

## Validity against the exact null (Marques 2025, Thm 1)

Simulating each configuration's own Beta-Binomial(ceil(0.95(n+1)), floor(0.05(n+1))) / m and
averaging over the 24 configurations:

| regime | observed | null mean (sd) | p |
|---|---|---|---|
| A  | 0.9435 | 0.9533 (0.0059) | 0.052 |
| Am | 0.9450 | 0.9541 (0.0062) | 0.077 |
| B  | 0.9597 | 0.9541 (0.0061) | 0.819 |

B is comfortably inside the null; the corrected pipeline is valid, as the theory says it must
be. A and Am sit at the edge: p = 0.052 and 0.077. Stated honestly, this aggregate test does
not on its own reject validity for the released pipeline at the 5% level; the paired A-vs-B
comparison, which removes between-dataset variance, is where the evidence is overwhelming.

## Class-conditional coverage fails in both

Minority-class coverage on the three most imbalanced datasets:

| dataset | IR | A | B |
|---|---|---|---|
| IM101 | 10.2 | 0.649 | 0.752 |
| IM107 | 8.9 | 0.724 | 0.808 |
| IM102 | 3.0 | 0.929 | 0.987 |

Correcting the leakage restores *marginal* validity but leaves the minority class at 75-81%
against a 95% claim. Marginal conformal prediction never promised otherwise, but a clinical
reader will read "95% coverage" as a per-patient guarantee. This is the opening for the
class-conditional (Mondrian) argument.

## By model

| model | A | Am | B |
|---|---|---|---|
| RF | 0.9396 | 0.9416 | 0.9544 |
| SVM | 0.9301 | 0.9313 | 0.9552 |
| XGB | 0.9608 | 0.9622 | 0.9697 |

SVM is hit hardest on these benchmark datasets (q-hat 0.294 -> 0.400, coverage +2.5 points
when corrected); XGBoost moves least.

**Claim withdrawn.** An earlier version of this file read the XGBoost row as evidence that the
defect is model-dependent and that XGBoost is nearly immune. The replication on real TCGA
cohorts refutes that: on the stage task all three learners lose almost the same amount
(LR 7.27, RF 6.28, XGB 6.33 points). The spread seen here is a property of how easy these
eight benchmark datasets are, not of the learners. No model-dependence claim is made.

## Caveat on the datasets

In IM101, IM103 and IM104 the label column `y` is the LAST column, while the released loader
takes `df.iloc[:, 0]` as the label. These runs use the correct `y` wherever it sits; the
published numbers for those three datasets are not reproducible with the released loader.
Documented in `docs/FINDING_ding_code.md`.


---

# Contribution 2; what the GDC cohorts can actually promise

Feasibility across all 93 GDC projects at a 95% target, tau = 95% (figure:
`figures/figure1.png`, table: `results/feasibility/gdc_conformal_feasibility.csv`, code:
`code/feasibility_table.py`). Calibration set taken as 20% of the cohort's cases; achievable
tolerance eps is the half-width of the central 95% interval of the Beta coverage law
(Marques 2025, Thm 2) at that n_cal.

| | all GDC (93) | TCGA (33) |
|---|---|---|
| a 95% claim is reachable at all | 51 | 27 |
| supports ±5% | 36 | 19 |
| supports ±3% | **8** | **0** |
| supports ±1% | **1** (FM-AD) | **0** |

- 42 of 93 projects are **infeasible**: n_cal is too small for ceil(0.95(n_cal+1)) <= n_cal, so
  no split-conformal procedure can make a 95% claim at any tolerance. Among them six TCGA
  cohorts: ACC, MESO, UVM, DLBC, UCS, CHOL.
- Across TCGA the median achievable tolerance is **±4.8%**; the best is TCGA-BRCA at ±3.2%,
  the worst TCGA-KICH at ±9.9%.
- ±1% needs n_cal ~ 1,815, i.e. a cohort of ~9,075 cases. Only FM-AD (18,004) clears it.

The practical statement: a paper reporting "95.3% coverage" on TCGA-KICH is reporting a number
whose sampling interval is roughly [85%, 105%] under a *correct* procedure. The number carries
almost no information about validity. This is why the audit above has to rest on a paired
comparison across many seeds rather than on any single reported coverage figure.


---

# What the cohort replication changed

The benchmark arm above is bounded by the difficulty of its eight datasets. Replicating the
same three regimes on real TCGA cohorts (companion study, `results/cohorts/`)
gives a larger and better-isolated effect, and corrects two readings of this file:

| | benchmark arm (here) | cohort replication |
|---|---|---|
| leak cost | 1.47 points | 6.64 (stage), 5.37 (TP53), 2.20 (tumour/normal) |
| exact-null test | p = 0.052, does not reject | rejected, p < 0.0001 |
| model dependence | apparent (SVM 2.5, XGB 0.9) | none (LR 7.27, RF 6.28, XGB 6.33) |
| configurations below the exact 2.5% Beta bound | not computed per cell | 117 of 216 leaked, 3 of 216 corrected |

The benchmark arm keeps its place in this paper as the forensic case study; it is the arm
tied to released code and a published paper, but the quantitative claim rests on the cohorts.
