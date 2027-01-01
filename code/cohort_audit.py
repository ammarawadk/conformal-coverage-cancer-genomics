#!/usr/bin/env python3
"""Leakage audit on real TCGA cohorts, with controlled imbalance and site-preserved splits.

Regimes (identical but for where the calibration set comes from):
  A   released  : SMOTE on the whole training split, then half the resampled pool calibrates
  Am  matched   : the same leakage, calibration truncated to B's size
  B   corrected : calibration carved from real training data, SMOTE on the proper-training half

Splits:
  random : stratified random test split (the usual, optimistic)
  site   : whole tissue source sites held out (external validation)
"""
import itertools, os, sys, time
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from imblearn.over_sampling import SMOTE, RandomOverSampler

ALPHA = 0.05
REGIMES = ("A", "Am", "B", "C")
TEST_FRAC = 0.25

def subsample(y, ir, rng, n_feat_min=None):
    """Indices giving the requested imbalance ratio, keeping as much data as possible."""
    counts = np.bincount(y, minlength=2)
    maj_lab = int(np.argmax(counts)); mnr_lab = 1 - maj_lab
    maj = np.where(y == maj_lab)[0]; mnr = np.where(y == mnr_lab)[0]
    n_min = min(len(mnr), int(np.floor(len(maj) / ir)))
    n_maj = min(len(maj), int(round(ir * n_min)))
    if n_min < 8 or n_maj < 8:
        return None
    return np.concatenate([rng.choice(maj, n_maj, replace=False),
                           rng.choice(mnr, n_min, replace=False)])

def split_test(X, y, site, mode, rng, seed):
    if mode == "random":
        tr, te = train_test_split(np.arange(len(y)), test_size=TEST_FRAC,
                                  stratify=y, random_state=seed)
        return tr, te
    sites = np.unique(site)
    rng.shuffle(sites)
    te = np.array([], dtype=int)
    for s in sites:                       # add whole sites until the test split is big enough
        cand = np.where(site == s)[0]
        if len(te) + len(cand) > TEST_FRAC * len(y) * 1.35 and len(te) > 0:
            continue
        te = np.concatenate([te, cand])
        if len(te) >= TEST_FRAC * len(y):
            break
    tr = np.setdiff1d(np.arange(len(y)), te)
    if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
        return None, None
    return tr, te

def ros_fit(X, y, seed):
    """Random oversampling: duplicates real minority rows, invents nothing."""
    if np.bincount(y, minlength=2).min() < 1:
        return None, None
    return RandomOverSampler(random_state=seed).fit_resample(X, y)

def smote_fit(X, y, seed):
    """SMOTE with k taken from the array actually being resampled; pass through if too small."""
    counts = np.bincount(y, minlength=2)
    if counts.min() < 2:
        return None, None
    k = max(1, min(5, int(counts.min()) - 1))
    return SMOTE(random_state=seed, k_neighbors=k).fit_resample(X, y)

def stratified_half(y, seed):
    """Split indices into two halves that keep the class proportions."""
    rng = np.random.RandomState(seed)
    a, b = [], []
    for lab in np.unique(y):
        idx = np.where(y == lab)[0]
        rng.shuffle(idx)
        h = len(idx) // 2
        a += idx[:h].tolist(); b += idx[h:].tolist()
    return np.array(a, dtype=int), np.array(b, dtype=int)

def carve(Xtr, ytr, regime, seed):
    if regime in ("A", "Am", "D"):
        # D: the same pre-split leak, but the minority is duplicated rather than interpolated,
        # so D differs from Am only in whether the extra calibration points are synthetic.
        Xr, yr = (ros_fit if regime == "D" else smote_fit)(Xtr, ytr, seed)
        if Xr is None:
            return None
        pa, pb = stratified_half(yr, seed)
        Xp, yp, Xc, yc = Xr[pa], yr[pa], Xr[pb], yr[pb]
        if regime in ("Am", "D"):
            nb = len(Xtr) - len(Xtr) // 2
            keep = np.sort(np.random.RandomState(seed).permutation(len(yc))[:nb])
            Xc, yc = Xc[keep], yc[keep]
        return Xp, yp, Xc, yc
    pa, pb = stratified_half(ytr, seed)
    Xp, yp = smote_fit(Xtr[pa], ytr[pa], seed)
    if Xp is None:
        return None
    if regime == "C":
        # composition control: calibration is REAL data, balanced like the leaked pool.
        # The minority is kept whole and the majority is subsampled to match it, so C differs
        # from Am only in whether its calibration points are synthetic.
        rng = np.random.RandomState(seed + 7919)
        yc0 = ytr[pb]
        counts = np.bincount(yc0, minlength=2)
        mn = int(np.argmin(counts)); mj = 1 - mn
        i_mn = pb[yc0 == mn]; i_mj = pb[yc0 == mj]
        if len(i_mn) < 2:
            return None
        take = min(len(i_mj), len(i_mn))
        sel = np.concatenate([i_mn, rng.choice(i_mj, take, replace=False)])
        return Xp, yp, Xtr[sel], ytr[sel]
    return Xp, yp, Xtr[pb], ytr[pb]

def model(name, seed):
    if name == "RF":
        return RandomForestClassifier(n_estimators=200, n_jobs=-1, random_state=seed)
    if name == "LR":
        return make_pipeline(StandardScaler(),
                             LogisticRegression(max_iter=2000, random_state=seed))
    from xgboost import XGBClassifier
    return XGBClassifier(n_estimators=100, max_depth=4, tree_method="hist", n_jobs=-1,
                         random_state=seed, eval_metric="logloss")

def one_run(X, y, site, ir, split_mode, mname, regime, seed):
    rng = np.random.RandomState(seed)
    keep = subsample(y, ir, rng)
    if keep is None:
        return None
    Xs, ys, ss = X[keep], y[keep], site[keep]
    tr, te = split_test(Xs, ys, ss, split_mode, rng, seed)
    if tr is None:
        return None
    carved = carve(Xs[tr], ys[tr], regime, seed)
    if carved is None:
        return None
    Xp, yp, Xc, yc = carved
    if len(np.unique(yp)) < 2 or len(np.unique(yc)) < 2:
        return None
    m = model(mname, seed).fit(Xp, yp)
    s_cal = 1 - m.predict_proba(Xc)[np.arange(len(yc)), yc]
    n = len(s_cal)
    k = min(int(np.ceil((1 - ALPHA) * (n + 1))), n)
    q = np.sort(s_cal)[k - 1]
    P = m.predict_proba(Xs[te])
    # Mirror the way the calibration score was built (1 - p), so a test point that sits
    # exactly on the threshold is kept. Computing 1 - q first reintroduces a rounding
    # error of order 1e-17, which drops exact ties on the forests' k/200 probability grid.
    S = (1 - P) <= q
    yte = ys[te]
    hit = S[np.arange(len(yte)), yte]
    size = S.sum(axis=1)
    return dict(ir=ir, split=split_mode, model=mname, regime=regime, seed=seed,
                n_cal=n, n_train=len(tr), n_test=len(te),
                n_test_c0=int((yte == 0).sum()), n_test_c1=int((yte == 1).sum()),
                coverage=float(hit.mean()),
                cov_c0=float(hit[yte == 0].mean()) if (yte == 0).any() else np.nan,
                cov_c1=float(hit[yte == 1].mean()) if (yte == 1).any() else np.nan,
                empty=float((size == 0).mean()), set_size=float(size.mean()), q_hat=float(q))

def main(data_dir, out_csv, cohorts, irs, splits, models, seeds, suffix="features",
         regimes=REGIMES):
    import csv
    t0 = time.time()
    for coh in cohorts:
        d = np.load(os.path.join(data_dir, f"{coh}_{suffix}.npz"), allow_pickle=True)
        X, y, site = d["X"], d["y"], d["site"]
        rows = []
        for ir, sp, mn in itertools.product(irs, splits, models):
            for regime in regimes:
                for seed in range(seeds):
                    r = one_run(X, y, site, ir, sp, mn, regime, seed)
                    if r:
                        r["cohort"] = coh; r["task"] = suffix; rows.append(r)
            print(f"{coh} ir={ir} {sp} {mn} done {time.time()-t0:.0f}s", flush=True)
        part = out_csv.replace(".csv", f".{coh}.csv")
        with open(part, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
        print(f"wrote {part} ({len(rows)} rows) {time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2],
         cohorts=sys.argv[3].split(","),
         irs=[float(x) for x in sys.argv[4].split(",")],
         splits=sys.argv[5].split(","),
         models=sys.argv[6].split(","),
         seeds=int(sys.argv[7]),
         suffix=(sys.argv[8] if len(sys.argv) > 8 else "features"),
         regimes=(tuple(sys.argv[9].split(",")) if len(sys.argv) > 9 else REGIMES))
