"""Is the attainable tolerance monotone in calibration size?

The manuscript's feasibility table fixes the calibration split at 20% of cases.
If eps were monotone in n_cal, a different fraction would move every project the
same way and the ordering would be preserved. It is not monotone: eps falls with
calibration size over most of the range but jumps upward wherever
floor(alpha*(n+1)) increments, because the Beta law's shape parameters are
integers.

Reports, at alpha = 0.05, how many steps in n_cal increase eps, the largest such
jump, and Kendall's tau between the orderings of the feasible TCGA projects at
10%, 20% and 40% calibration fractions.

Published values: 87 of 581 steps increase; the largest jump is at n = 38 -> 39,
from +/-4.93% to +/-8.48% (3.54 points); tau is 0.584 between the 10% and 40%
orderings, 0.532 between 10% and 20%, and 0.718 between 20% and 40%. Each tau is
computed on the projects feasible at both fractions being compared, not on the
three-way intersection.

    python code/calibration_fraction_sweep.py
"""

import pathlib
import numpy as np, pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
CATALOGUE = REPO / "data" / "gdc_projects.tsv"
ALPHA = 0.05
N_RANGE = (19, 600)
FRACTIONS = (0.10, 0.20, 0.40)


def eps(n_cal, alpha=ALPHA):
    """Largest deviation of the coverage distribution from its target.

    Coverage follows Beta(ceil((1-alpha)(n+1)), floor(alpha*(n+1))); eps is the
    larger of the two distances from 1-alpha to the central 95% interval's ends,
    not a half-width, because that interval is not symmetric about 1-alpha.
    """
    b = int(np.ceil((1 - alpha) * (n_cal + 1)))
    g = int(np.floor(alpha * (n_cal + 1)))
    if g < 1 or b < 1:
        return None
    lo, hi = stats.beta.ppf([0.025, 0.975], b, g)
    return max(abs(lo - (1 - alpha)), abs(hi - (1 - alpha)))


def monotonicity(n_from=N_RANGE[0], n_to=N_RANGE[1]):
    ns = np.arange(n_from, n_to + 1)
    es = np.array([eps(n) for n in ns], dtype=float)
    rises = np.flatnonzero(np.diff(es) > 0)
    j = rises[np.argmax(np.diff(es)[rises])]
    return dict(steps=len(ns) - 1, increasing=len(rises),
                jump=(int(ns[j]), int(ns[j + 1]), es[j], es[j + 1]))


def orderings(fractions=FRACTIONS):
    cat = pd.read_csv(CATALOGUE, sep="\t")
    tcga = cat[cat.project_id.str.startswith("TCGA-")]
    out = {}
    for f in fractions:
        out[f] = {r.project_id: eps(int(round(f * r["summary.case_count"])))
                  for _, r in tcga.iterrows()}
    return out


def shared(out, f1, f2):
    """Projects feasible at both fractions. Taken pairwise, not across all three:
    a project that 10% cannot support still orders between 20% and 40%."""
    return sorted(p for p in out[f1] if out[f1][p] is not None and out[f2][p] is not None)


def main():
    m = monotonicity()
    a, b, ea, eb = m["jump"]
    print(f"alpha {ALPHA}, n_cal {N_RANGE[0]}..{N_RANGE[1]}")
    print(f"  steps that increase eps: {m['increasing']} of {m['steps']}  (monotone: "
          f"{m['increasing'] == 0})")
    print(f"  largest jump: n {a} -> {b},  +/-{100*ea:.2f}% -> +/-{100*eb:.2f}%"
          f"  ({100*(eb-ea):.2f} points)")
    out = orderings()
    for f in FRACTIONS:
        print(f"  feasible TCGA projects at {int(f*100)}%: "
              f"{sum(v is not None for v in out[f].values())} of {len(out[f])}")
    for i, f1 in enumerate(FRACTIONS):
        for f2 in FRACTIONS[i + 1:]:
            ps = shared(out, f1, f2)
            tau = stats.kendalltau([out[f1][p] for p in ps], [out[f2][p] for p in ps]).statistic
            print(f"  Kendall tau, {int(f1*100)}% vs {int(f2*100)}%: {tau:.3f}  (n={len(ps)})")


if __name__ == "__main__":
    main()
