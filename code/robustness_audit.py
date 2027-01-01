#!/usr/bin/env python3
"""Robustness of the leakage result to the nonconformity score and to alpha.

The published grid uses one score, s = 1 - p_hat(y|x), at alpha = 0.05. This script
repeats the key contrast (leaked, size-matched against corrected) with a second score
and a second alpha, reusing cohort_audit.py's own splitting, subsampling and carving so
that nothing but the readout changes.

  scores : softmax  s(x,y) = 1 - p_hat(y|x)                       (as published)
           aps      randomised adaptive prediction sets, Romano et al. (2020):
                    s(x,y) = sum_{j: p_j > p_y} p_j + U * p_y
  alpha  : 0.05 (as published) and 0.10

One model fit serves all four (score, alpha) readouts, so the extra cost is the
evaluation only.

usage: robustness_audit.py <data_dir> <out.csv> <cohorts> <irs> <models> <seeds> <tasks>
"""
import itertools, os, sys, csv, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_audit import subsample, split_test, carve, model   # same pipeline, no copy

SCORES = ("softmax", "aps")
ALPHAS = (0.05, 0.10)
REGIMES = ("Am", "B")


def cal_scores(P, y, kind, rng):
    if kind == "softmax":
        return 1.0 - P[np.arange(len(y)), y]
    order = np.argsort(-P, axis=1)
    ranks = np.argsort(order, axis=1)
    csum = np.cumsum(np.take_along_axis(P, order, axis=1), axis=1)
    cum_before = np.take_along_axis(csum, ranks, axis=1) - P
    p_true = P[np.arange(len(y)), y]
    return cum_before[np.arange(len(y)), y] + rng.uniform(size=len(y)) * p_true


def test_sets(P, kind, q, rng):
    if kind == "softmax":
        # see cohort_audit.py: compare on the score's own scale so exact ties survive
        return (1.0 - P) <= q
    order = np.argsort(-P, axis=1)
    ranks = np.argsort(order, axis=1)
    csum = np.cumsum(np.take_along_axis(P, order, axis=1), axis=1)
    cum_before = np.take_along_axis(csum, ranks, axis=1) - P
    return (cum_before + rng.uniform(size=P.shape) * P) <= q


def one_fit(X, y, site, ir, mname, regime, seed):
    rng = np.random.RandomState(seed)
    keep = subsample(y, ir, rng)
    if keep is None:
        return None
    Xs, ys, ss = X[keep], y[keep], site[keep]
    tr, te = split_test(Xs, ys, ss, "random", rng, seed)
    if tr is None:
        return None
    carved = carve(Xs[tr], ys[tr], regime, seed)
    if carved is None:
        return None
    Xp, yp, Xc, yc = carved
    if len(np.unique(yp)) < 2 or len(np.unique(yc)) < 2:
        return None
    m = model(mname, seed).fit(Xp, yp)
    return m.predict_proba(Xc), yc, m.predict_proba(Xs[te]), ys[te]


def main(data_dir, out_csv, cohorts, irs, models, seeds, tasks):
    t0 = time.time(); rows = []
    for task, coh in itertools.product(tasks, cohorts):
        d = np.load(os.path.join(data_dir, f"{coh}_{task}.npz"), allow_pickle=True)
        X, y, site = d["X"], d["y"], d["site"]
        for ir, mn, regime, seed in itertools.product(irs, models, REGIMES, range(seeds)):
            got = one_fit(X, y, site, ir, mn, regime, seed)
            if got is None:
                continue
            Pc, yc, Pt, yt = got
            for sc, alpha in itertools.product(SCORES, ALPHAS):
                # One stream per purpose, both fixed across regimes so the regimes remain
                # comparable, but independent of each other: reusing a single stream made
                # the test draws a replay of the calibration draws.
                rng_cal = np.random.RandomState(seed + 104729)
                rng_test = np.random.RandomState(seed + 611953)
                s = cal_scores(Pc, yc, sc, rng_cal)
                n = len(s)
                k = min(int(np.ceil((1 - alpha) * (n + 1))), n)
                q = float(np.sort(s)[k - 1])
                S = test_sets(Pt, sc, q, rng_test)
                hit = S[np.arange(len(yt)), yt]; size = S.sum(axis=1)
                rows.append(dict(task=task, cohort=coh, ir=ir, model=mn, regime=regime,
                                 seed=seed, score=sc, alpha=alpha, n_cal=n,
                                 coverage=float(hit.mean()), empty=float((size == 0).mean()),
                                 set_size=float(size.mean()), q_hat=q))
        print(f"{task} {coh} done  {len(rows)} rows  {time.time()-t0:.0f}s", flush=True)
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"wrote {out_csv} ({len(rows)} rows) in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3].split(","),
         [float(x) for x in sys.argv[4].split(",")], sys.argv[5].split(","),
         int(sys.argv[6]), sys.argv[7].split(","))
