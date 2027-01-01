# Data

The expression matrices are not redistributed. Everything here is either a small catalogue
file or a note on how to fetch the data yourself.

## Tracked here

`gdc_projects.tsv` — the case counts of all 93 GDC projects at Data Release 46.0, as returned
by the projects endpoint. `code/feasibility_table.py` reads this file and needs nothing else,
so the feasibility result reproduces from the repository alone.

`gdc_status.json` — the API status and data-release stamp recorded at download time, so the
catalogue above can be dated.

## The TCGA cohorts

Three cohorts were downloaded as open-access STAR-Counts files from the GDC at Data Release
46.0: TCGA-LUAD, TCGA-LUSC and TCGA-BRCA. `code/download_cohort.py` fetches them through the
GDC API and writes one directory per cohort; `code/prepare_features.py` assembles the count
matrix, verifies that gene order is identical across every file in a cohort, converts to
log2(CPM + 1) and keeps the 5,000 genes of highest variance.

Masked somatic mutation files for the TP53 task come from the same release through the
`ssm_occurrences` endpoint.

Assembled, the three cohorts take about 7.5 GB. The raw per-sample directories are
intermediates and can be deleted once `prepare_features.py` has run.

These data are governed by the
[NIH Genomic Data Sharing Policy](https://sharing.nih.gov/genomic-data-sharing-policy).

## The eight benchmark datasets

The benchmark arm re-runs the pipeline released with Ding et al. (2026),
[doi:10.7717/peerj-cs.3841](https://doi.org/10.7717/peerj-cs.3841), on the eight public gene
expression datasets that paper used. Those datasets are hosted on Kaggle, the GDC portal and
one third-party repository; the URLs are listed in the paper's own data section. They are not
redistributed here, and neither is the upstream code: `docs/FINDING_ding_code.md` records what
the audit found, by file and line, so it can be checked against the authors' own release.

IM101, the most imbalanced of the eight (551 samples, imbalance ratio 10.2), is the dataset
quoted in the manuscript for the synthetic share of the calibration set.
