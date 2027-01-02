# Release notes

## v1.1.0: round-five revision

### The figures were renumbered, and two were wrong

A new `figures/figure1.png` carries the study framework. What were `figure1.png` to
`figure5.png` in v1.0.0 are now `figure2.png` to `figure6.png`, their content unchanged. A link
to `figures/figure3.png` written against v1.0.0 resolves in this release to a different figure.
Links that name the v1.0.0 tag still reach the old set.

Two of the files published in v1.0.0 were superseded copies that predated the corrections they
were meant to carry. What is now `figure4.png` has the clustered intervals and the 0.53 to 0.65
AUC label in place of the paired intervals and the truncated label; what is now `figure6.png`
has the 1.05 coverage axis.

### New analyses

| script | what it settles |
|---|---|
| `code/number_check.py` | every number the manuscript prints, in two passes: a recipe over the released files for each quoted quantity, and a sweep for numeric tokens in the text that no recipe explains |
| `code/discrimination_cost.py` | what carving the calibration set first costs the classifier, paired within draw and held at the same proper-training size, so the contrast is of composition alone |
| `code/site_composition.py` | how tissue source sites fall across cohort and class, which is the structure Section 3.3 reads the three stubbornly invalid configurations off |

`reports/number_check.txt` is that check's report as it stands: every quoted quantity matched
its recipe and the section for tokens with nothing behind them is empty.

Three derived tables are new under `figures/tables/`: `clustered_contrasts.csv`,
`dup_by_ir_model.csv` and `spearman_exact.csv`. Two result tables are new under
`results/cohorts/`: `discrimination_check.csv`, 480 paired fits, and `site_composition.csv`,
one row per cohort and task. `code/` now holds twenty-one scripts and `figures/tables/`
seventeen files. `results/results_ledger.json` was regenerated.

### Corrections carried into the documentation

The contrasts in `docs/` are now the clustered ones, the Spearman p values are exact rather
than asymptotic, and the prevalence screen reports the corrected query of 28 records in place
of the 22 the first query returned. Line endings throughout the repository are LF, fixed by a
new `.gitattributes`.

The principal run tables under `results/` are untouched. No result changed in this release;
what changed is which contrast is quoted from it.

### Archiving

The DOI for this release has not been minted yet. `CITATION.cff` carries no DOI until it is.

## v1.0.0: first public release

Everything behind the manuscript: the analysis scripts in run order, the raw run tables, the
derived tables each figure reads, the script that regenerates all five figures, and the
numerical ledger that every quoted figure traces back to.

### What is in the box

`code/` holds eighteen scripts. Seven build the data and run the grids; six reproduce the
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
