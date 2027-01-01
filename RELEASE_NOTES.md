# Release notes

## v1.0.0 — first public release

Everything behind the manuscript: the analysis scripts in run order, the raw run tables, the
derived tables each figure reads, the script that regenerates all five figures, and the
numerical ledger that every quoted figure traces back to.

### What is in the box

`code/` holds seventeen scripts. Seven build the data and run the grids; six reproduce the
analyses the manuscript reports beside them, each checked against the value it is named for:

| script | reproduces |
|---|---|
| `derived_tables.py` | the nine derived tables under `figures/tables/`, to machine precision |
| `confound_regression.py` | R² 0.903 → 0.909 (stage) and 0.901 → 0.928 (TP53) with cohort effects |
| `calibration_fraction_sweep.py` | 87 of 581 increasing steps; Kendall's tau across calibration fractions |
| `cluster_bootstrap.py` | the D − Am contrast with configurations resampled as clusters |
| `base_model_auc.py` | Table 1's AUC column (needs the task matrices) |
| `table_s3_k_neighbors.py` | Table S3: 7 of 54 configurations below k = 5 (needs the task matrices) |

`figures/make_figures.py` draws all five figures from `figures/tables/`, and
`code/derived_tables.py --check` compares those tables against the raw results without
writing anything.

### Provenance

Every table in `results/` was produced by the code as it now stands. Two defects found after
the first grids had run were fixed and the whole study was run again;
`docs/RERUN_COMPARISON.md` gives both runs side by side and states what the correction moved.
Nothing in `results/` is hand-edited.

The expression matrices are not redistributed. `data/README.md` gives the download and
assembly steps, and the project catalogue the feasibility result needs is tracked, so
Section 3.1 of the manuscript reproduces from this repository alone.

### Archiving

This tag is the version to mint a DOI for. On Zenodo: link the GitHub account, enable this
repository, then publish the release; Zenodo mints a DOI for the tag and a concept DOI for
the repository as a whole. Put the concept DOI in `CITATION.cff` and in the manuscript's data
and code availability statement, so that later releases stay reachable from the paper.
