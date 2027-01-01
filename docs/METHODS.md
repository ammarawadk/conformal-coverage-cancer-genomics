# Methods — paper 1

Two independent computations share one assumption set: split conformal prediction with
nonconformity score s = 1 - p_hat(y), quantile index k = ceil((1-alpha)(n_cal+1)), prediction
set C(x) = {y : s(x,y) <= q_hat}, and alpha = 0.05 throughout.

## 1. Feasibility across the GDC catalogue

**Criterion.** Marques (2025), Stat. Probab. Lett., Thm 2: for split conformal with calibration
size n and nominal miscoverage alpha, the limiting distribution of the empirical coverage over a
test batch is Beta(ceil((1-alpha)(n+1)), floor(alpha(n+1))). The criterion is not ours; the
catalogue-wide application is.

**Feasibility.** A pair (n, alpha) is feasible only when ceil((1-alpha)(n+1)) <= n. Below that
size the required order statistic does not exist in the calibration set, so no split-conformal
procedure can make the claim at any tolerance. The code also rejects floor(alpha(n+1)) < 1,
which would leave the Beta law's second parameter undefined.

**Attainable tolerance.** For a feasible pair, eps is the half-width of the central tau = 95%
interval of that Beta law: the larger of |q_0.025 - (1-alpha)| and |q_0.975 - (1-alpha)|. It is
the precision with which a correct procedure's realised coverage can be pinned down, not an
error of estimation.

**Inputs.** Case counts for all 93 GDC projects, GDC API, Data Release 46.0 (2026-08-10),
50,571 cases in total; verified against the live API on 2026-12-29 with zero missing, zero
extra and zero count mismatches. Calibration size is taken as 20% of a project's cases. Both
alpha = 0.05 and alpha = 0.10 are tabulated (186 rows); every number reported in the paper is
the alpha = 0.05 half.

**Three assumptions a reader should see.** The 20% calibration fraction is a convention, not a
derivation — the table is not monotone in n_cal. eps falls with calibration size over most
of its range but jumps upward wherever floor(alpha*(n+1)) increments, by 3.54 points at the
largest such step (from +/-4.93% at n = 38 to +/-8.48% at n = 39), so a different fraction
does not shift every project the same way and does not preserve their order: Kendall's tau
between the 10% and 40% orderings of the feasible TCGA projects is 0.58. Cases are not samples: a project's case count is an upper bound on what any one task
can use, since tasks drop cases for missing labels, and one-sample-per-case rules drop more.
And the Beta law is the limiting form; for the smallest feasible cohorts the exact
Beta-Binomial is slightly wider, so the table is, if anything, optimistic.

## 2. Audit of a released pipeline

**Object.** Ding et al. (2026), PeerJ Comput. Sci., <https://doi.org/10.7717/peerj-cs.3841>,
and its released code (github.com/15125402725/main, cloned 2026-12-29, used unmodified and
not redistributed here). The defect and the paper's three contradicting descriptions of it are
documented line by line in `docs/FINDING_ding_code.md`.

**Design.** 8 datasets x 3 models (RF, XGBoost, SVM) x 3 regimes x 100 seeds = 7,200 runs.
Scaler, model hyper-parameters, score and quantile are held identical to upstream; only the
position of the calibration split moves.

| regime | calibration set |
|---|---|
| A | as released: SMOTE on the whole training split, half the resampled pool calibrates |
| Am | as A, truncated to B's calibration size — isolates leakage from calibration size |
| B | corrected: calibration carved from real training data before SMOTE |

Am is what makes the comparison a measurement rather than an observation: without it, A and B
differ in two things at once, and the size difference alone (234 against 165) would be a
sufficient alternative explanation.

**Tests.** The primary comparison is paired within (dataset, model, seed), by Wilcoxon signed
rank over 2,400 triples. The secondary test is against the exact null: each configuration's own
Beta-Binomial(ceil(0.95(n+1)), floor(0.05(n+1)))/m, simulated and averaged over the 24
configurations.

**One deliberate deviation from upstream.** The released loader takes column 0 as the label. In
IM101, IM103 and IM104 the label column `y` is the last column, so that loader would train on a
gene as the label. These runs read `y` wherever it sits. The consequence is that the published
numbers for those three datasets are not reproducible with the released loader, which is
reported as a finding rather than silently corrected.

## 3. Limitations, stated before a reviewer states them

**The aggregate validity test does not reject.** Against the exact null, regime A gives
p = 0.052 and Am p = 0.077. Treating the eight datasets as the unit of replication is the most
conservative choice available and it leaves the released pipeline at the edge of significance,
not past it. The paired comparison (p = 1.0e-84) removes between-dataset variance and is where
the evidence lies; the paper says both, in that order, and does not report the paired p-value
as though it were a test of validity.

**The benchmark datasets bound the effect.** They are post-SIS feature-selected matrices of
mostly easy tasks, and the measured cost (1.47 points) is small for that reason. The companion
study replicates the same three regimes on real TCGA cohorts and measures 6.64, 5.37 and 2.20
points on three tasks of decreasing difficulty.

**A claim was withdrawn.** An earlier reading of the per-model table here concluded that the
defect is model-dependent and that XGBoost is nearly immune. The cohort replication refutes it:
LR 7.27, RF 6.28, XGB 6.33. The spread on the benchmarks is a property of those datasets. No
model-dependence claim is made, and the withdrawal is recorded in `results/RESULTS.md`.

**A planned analysis was dropped, not quietly abandoned.** A prevalence audit — how often this
defect occurs in the published literature — was scoped and abandoned when the pool proved too
small (14 PubMed hits on the narrow frame, one of which combines SMOTE with conformal
prediction) and the wider frame unreachable (3 of 20 papers with PMC full text, 1 of 20
reporting a calibration size in the abstract). The scoping is kept in
`docs/PREVALENCE_SCOPING.md` so that the decision is auditable.

**No correction factor is offered.** The companion study finds that the damage is not a
function of the contaminated fraction alone — its shape depends on base-model discrimination —
so an adjustment calibrated on that fraction would be miscalibrated wherever discrimination
differs. The recommendation is diagnostic: report the calibration size against the feasibility
criterion, per-class coverage, and the empty-set rate.

## Reproducing

    python code/feasibility_table.py          # -> results/gdc_conformal_feasibility.csv
    python code/audit_experiment.py           # -> results/audit_runs.csv, audit_summary.csv

`feasibility_table.py` uses scipy's exact Beta quantiles where scipy is present and falls back
to a 2e6-draw simulation otherwise; it prints which path it took.
