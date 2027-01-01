# Conformal coverage claims in cancer genomics

Code, result tables and figures for a study of when a 95% conformal prediction claim is
meaningful on tumour transcriptomes, and what voids it. The expression matrices are not
redistributed; `data/README.md` says how to fetch them.

**Ammar A. Kazm**, Computer Department, College of Education for Pure Sciences, Wasit
University, 52001 Alkut, Iraq.

## What the study found

A split-conformal coverage guarantee rests on two preconditions, and both fail quietly on
tumour cohorts. The calibration set must be large enough for the required order statistic to
exist, and the calibration scores must be exchangeable with the test scores.

Applying the exact coverage law to all 93 GDC projects (50,571 cases), **42 cannot support a
95% claim at any tolerance**, and no TCGA project supports one to within three points. The
median attainable tolerance across TCGA is ±4.8 points.

The second precondition is violated by an ordering that passes code review: resample, then
split off the calibration set. Across **32,186 split-conformal runs** on three TCGA cohorts
and three prediction tasks, with data, learners, hyper-parameters and nonconformity score
held fixed, each configuration was tested against the exact 2.5% Beta bound for its own
calibration size:

| calibration set | invalid configurations | mean coverage |
|---|---|---|
| resampled pool, as released | 131 of 216 (60.6%) | 0.9042 |
| leaked, SMOTE-resampled before the split | **117 of 216 (54.2%)** | 0.9058 |
| leaked, duplication-resampled before the split | 113 of 216 (52.3%) | 0.9027 |
| **carved before resampling (correct)** | **3 of 216 (1.4%)** | 0.9532 |
| real data, class-balanced calibration | 0 of 192 (0.0%) | 0.9732 |

More than half of all configurations fail finite-sample validity under a leaked calibration
set, against one in seventy when the set is carved first. The cost falls as base-model
discrimination rises, 6.63 coverage points on stage, 5.37 on TP53 status and 2.20 on tumour
versus normal, and at near-perfect discrimination the damage moves out of low coverage and
into empty prediction sets.

Replacing interpolation with duplication keeps the structural leak and reproduces the cost:
regime D leaves 113 of 216 configurations invalid and sits 5.05 coverage points below the
corrected regime. The damage therefore needs no synthetic point, and follows from the order
of the two operations rather than from what fills the calibration set.

## Layout

    code/        the analysis scripts, in run order below
    data/        catalogue files, and how to fetch the matrices
    results/     the raw run tables, grouped by arm, and the numerical ledger
    figures/     the five manuscript figures and the derived tables behind them
    docs/        methods, results, the literature positioning and the method audit

## Reproducing

    pip install -r requirements.txt

The feasibility result reproduces from this repository alone, because the project catalogue
it needs is tracked:

    python code/feasibility_table.py

The cohort arm needs the matrices. Scripts take their paths as arguments, so nothing is
hardcoded:

    python code/download_cohort.py      # one directory per cohort from the GDC API
    python code/prepare_features.py     # count matrix, log2(CPM+1), top 5,000 by variance
    python code/build_stage_task.py     # pathologic stage, late against early
    python code/build_tp53_task.py      # TP53 non-silent mutation against none
    python code/build_tnorm_task.py     # primary tumour against adjacent normal
    python code/cohort_audit.py         # the five calibration regimes over the grid
    python code/concat_results.py       # per-cohort shards into one table per task

A robustness arm tests whether the result depends on the readout rather than the pipeline. It
repeats the leaked and corrected regimes across all three tasks and cohorts and reads every
model fit four ways: with the nonconformity score used throughout and with randomised
adaptive prediction sets, at alpha = 0.05 and 0.10. Carving the calibration set first leaves
no configuration below the exact bound in any of the four, while the damage under leakage
roughly halves with the adaptive score and worsens at the looser error rate.

    python code/robustness_audit.py data results/cohorts/robustness_score_alpha.csv \
        tcga_luad,tcga_lusc,tcga_brca 1,2,3,5,10,20 LR,RF 15 stage,tp53,tnorm

The benchmark arm re-runs the audited pipeline on its own eight datasets:

    python code/audit_experiment.py

Six further scripts reproduce the analyses the manuscript reports beside the grid:

    python code/derived_tables.py --check      # the nine tables each figure reads
    python code/confound_regression.py         # is the cost calibration size or imbalance?
    python code/calibration_fraction_sweep.py  # is the attainable tolerance monotone in n?
    python code/cluster_bootstrap.py           # contrasts with configurations as clusters
    python code/base_model_auc.py <matrices>   # Table 1's AUC column
    python code/table_s3_k_neighbors.py <matrices>   # Table S3

Every table in `results/` is written by these scripts. Nothing in `results/` is hand-edited.

All five figures are rebuilt from the derived tables in `figures/tables/`:

    python figures/make_figures.py

`figures/palette.py` holds the shared visual system, one colour per calibration regime and
one per task, with marker shape carrying the learner. `code/check_prose.py` scans the
manuscript text for sixteen writing patterns.

## Where to read what

`docs/METHODS.md` is the full method. `docs/RESULTS.md` and `docs/COHORT_RESULTS.md` hold the
per-arm results with the figures each number came from. `docs/RELATED_WORK.md` positions the
work against the leakage, calibration and class-conditional literatures.

`docs/METHODS_AUDIT.md` is the one to read for the negative results: the prediction fixed in
advance that failed, a window of 2.5 to 3.5 points stated in advance against 2.20 observed, the model-dependence claim
withdrawn during the work, and the regimes whose absolute coverage level is not interpretable.

`docs/PREVALENCE_SCREEN.md` is a census of how often the defect appears in the indexed
literature. Of 22 PubMed records matching conformal prediction against SMOTE, oversampling,
imbalance or resampling, none takes its calibration set after synthetic oversampling: ten use
Mondrian or aggregated conformal prediction as the imbalance remedy instead. The file states
the frame's blind spot as well as its result.

`docs/FINDING_ding_code.md` records what the audit of the released pipeline found, by file
and line. `results/results_ledger.json` is the single numerical source of truth; every figure
quoted in the manuscript is traced back to a key in it.

## Licence

Code and generated tables: MIT, see `LICENSE`. The TCGA expression data are governed by the
[NIH Genomic Data Sharing Policy](https://sharing.nih.gov/genomic-data-sharing-policy). The
audited pipeline's own code is not redistributed here; it belongs to its authors and is cited
in `docs/FINDING_ding_code.md`.
