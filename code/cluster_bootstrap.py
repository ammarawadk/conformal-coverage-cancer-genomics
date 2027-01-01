"""Does the leak's cost survive when the runs are not treated as independent?

The grid draws 30 seeds inside every configuration, so the paired differences
are clustered: a test that counts 2,160 independent observations overstates its
precision. This resamples whole configurations with replacement, which keeps each
cluster's runs together, and also runs a sign-flip permutation test, which makes
no distributional assumption at all.

A configuration is one cohort, imbalance ratio, split scheme and learner. Two
contrasts matter:

  B - Am   carving before resampling against the size-matched leak
  D - Am   duplication against interpolation, the synthesis control

Published result for D - Am pooled over the three tasks: -0.303 points,
cluster-bootstrap 95% CI [-0.514, -0.098], sign-flip permutation p = 4.3e-03.
Duplication is the slightly worse of the two leaked regimes, and the gap widens
as discrimination rises. Per task the interval covers zero on stage
([-0.534, +0.275], p = 0.54) and on TP53 status ([-0.655, +0.092], p = 0.15),
and excludes it on tumour versus normal ([-0.808, -0.215], p = 1.8e-03): the
pooled difference rests on the third task. Clustering widens these intervals by
about a factor of three against a test that counts runs as independent, which
is the point of running it.

    python code/cluster_bootstrap.py              # 10,000 resamples
    python code/cluster_bootstrap.py 2000
"""

import pathlib, sys
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
COHORTS = REPO / "results" / "cohorts"
TABLES = REPO / "figures" / "tables"
TASKS = {"stage": "stage_audit_full.csv", "tp53": "tp53_audit_all.csv",
         "tnorm": "tnorm_audit_all.csv"}
CLUSTER = ["task", "cohort", "ir", "split", "model"]
RUN_KEY = CLUSTER + ["seed"]
DRAWS, SEED = 10_000, 0


def paired():
    runs = pd.concat([pd.read_csv(COHORTS / f).assign(task=t) for t, f in TASKS.items()],
                     ignore_index=True)
    w = runs.pivot_table(index=RUN_KEY, columns="regime", values="coverage").reset_index()
    for r in ("B", "C", "D"):
        if r in w:
            w[f"d{r}"] = (w[r] - w["Am"]) * 100
    if {"D", "B"} <= set(w.columns):
        w["dDB"] = (w["D"] - w["B"]) * 100          # duplication against the corrected regime
    return w


def cluster_bootstrap(w, column, draws=DRAWS, seed=SEED):
    """Resample configurations with replacement; each carries all of its seeds."""
    d = w.dropna(subset=[column])
    groups = [g[column].values for _, g in d.groupby(CLUSTER, sort=True)]
    rng = np.random.default_rng(seed)
    n = len(groups)
    means = np.empty(draws)
    for i in range(draws):
        pick = rng.integers(0, n, n)
        means[i] = np.concatenate([groups[j] for j in pick]).mean()
    lo, hi = np.quantile(means, [0.025, 0.975])
    return dict(clusters=n, runs=len(d), mean=d[column].mean(), lo=lo, hi=hi,
                se=means.std(ddof=1))


def cluster_permutation(w, column, draws=DRAWS, seed=SEED):
    """Flip the sign of whole clusters: the null is that the contrast is zero."""
    d = w.dropna(subset=[column])
    groups = [g[column].values for _, g in d.groupby(CLUSTER, sort=True)]
    obs = d[column].mean()
    rng = np.random.default_rng(seed + 1)
    sizes = np.array([len(g) for g in groups], dtype=float)
    sums = np.array([g.sum() for g in groups])
    total = sizes.sum()
    hits = 0
    for _ in range(draws):
        signs = rng.choice((-1.0, 1.0), len(groups))
        if abs((signs * sums).sum() / total) >= abs(obs):
            hits += 1
    return (hits + 1) / (draws + 1)


def main(draws=DRAWS):
    w = paired()
    rows = []
    print(f"resamples: {draws}")
    for column, label in (("dB", "B - Am"), ("dC", "C - Am"),
                          ("dD", "D - Am"), ("dDB", "D - B")):
        for task in list(TASKS) + ["pooled"]:
            s = w if task == "pooled" else w[w.task == task]
            b = cluster_bootstrap(s, column, draws)
            p = cluster_permutation(s, column, draws)
            star = "  <- pooled" if task == "pooled" else ""
            rows.append(dict(contrast=label, task=task, mean=b["mean"], lo=b["lo"],
                             hi=b["hi"], clusters=b["clusters"], runs=b["runs"], p=p))
            print(f"  {label}  {task:7s} {b['mean']:+7.3f}  95% CI [{b['lo']:+6.3f}, {b['hi']:+6.3f}]"
                  f"  clusters {b['clusters']:3d}  runs {b['runs']:4d}  permutation p"
                  f"{' < 1.00e-04' if p <= 1 / (draws + 1) else f' = {p:.2e}'}{star}")
    TABLES.mkdir(parents=True, exist_ok=True)
    out = TABLES / "clustered_contrasts.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"written: {out}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else DRAWS)
