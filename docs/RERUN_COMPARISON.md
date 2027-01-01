# Two defects, their fix, and the rerun that settled them

Both defects below were found after the grids had already run. Both were fixed in `code/`,
and the whole study was then run again: the principal grid on 1 January 2027 (113.7 minutes,
nine jobs) and the adaptive-score arm the same evening (19.7 minutes). The rerun is what
`results/` now holds. This file records what each defect was and what changing it moved, so
that a reader can see the size of the correction rather than take it on trust.

## 1. The prediction-set rule dropped exact ties

`cohort_audit.py` formed the prediction set as `P >= (1 - q)`, and `robustness_audit.py` did
the same for the published score. The calibration score is built as `1 - p`, so the
comparison belongs on that scale. Computing `1 - q` first reintroduces a rounding error of
order 1e-17, which drops a test point sitting exactly on the threshold. The rule is now
`(1 - P) <= q`.

A random forest of 200 trees returns probabilities on the exact grid k/200, so ties at the
threshold are common rather than rare: over the 201 possible threshold values on that grid,
34 disagree between the two rules. Logistic regression's probabilities are not grid-valued,
and 200,000 simulated self-ties produced no disagreement at all.

## 2. One random stream served both the calibration and the test draws

`robustness_audit.py` seeded `np.random.RandomState(seed + 104729)` twice, once before the
adaptive score's uniforms on the calibration set and again on the test set, so the second
draw replayed the first wherever the arrays matched in length. There are now two streams,
still fixed across regimes so that the regimes stay comparable, but independent of each
other. Only the adaptive-score arm is affected; the published score draws no uniforms.

## What the rerun moved

Over the 27,908 runs the two versions of the principal grid share:

| column | runs changed |
|---|---|
| `q_hat` | 0 |
| `n_cal` | 0 |
| `empty` | 0 |
| `coverage` | 616 |
| `set_size` | 1,626 |

The quantile, the calibration size and the empty-set rate are identical in every run, which
is what the fix predicts: it changes which test points enter the set and nothing upstream of
that. All 616 moved upward, all on the random forest, none on logistic regression. By task:
406 on stage, 209 on TP53 status, 1 on tumour versus normal. A near-perfect classifier leaves
almost nothing sitting on the threshold.

The effect is 4.41% of random-forest runs (616 of 13,954), +1.09 coverage points on the runs
it touches, and +0.048 points averaged over all random-forest runs.

No count in Tables 3, 4 or 5 changed:

| regime | before | after |
|---|---|---|
| Am | 117/216 | 117/216 |
| D | 113/216 | 113/216 |
| B | 3/216 | 3/216 |
| C | 0/192 | 0/192 |

Mean coverage per regime moved in the fourth decimal. The leak cost is 6.634 against 6.639 on
stage, 5.370 against 5.371 on TP53 status, and 2.200 unchanged on tumour versus normal. Two
quoted values moved at the precision the paper uses: the D − Am contrast is −0.127 rather
than −0.118 on stage and −0.281 rather than −0.274 on TP53 status.

In the adaptive-score arm the softmax rows are unchanged, to the hundredth of a point. Under
the adaptive score one configuration crosses the bound at α = 0.10, taking that cell from
28/108 to 29/108, and empty-set rates rise a little: 2.00% to 2.25% leaked and 1.54% to 1.74%
corrected at α = 0.05.

## What the rerun added

The first grid ran regime A, the as-released pattern, on the stage task alone, because
regimes C and D were added afterwards and the grid was not repeated. The rerun covers every
regime on every task, so regime A is now reported over the whole design: **131 of 216
configurations invalid (60.6%)**, against 53 of 72 on stage alone. That is new coverage of an
existing regime, not a change to a published number.

## Reproducing

`code/rerun_grid.py` runs the principal grid, three jobs at a time. The superseded tables are
not carried in this repository; they are kept beside the author's working copy.
