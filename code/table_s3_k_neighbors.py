"""Where SMOTE's neighbourhood falls below five (Table S3).

imbalanced-learn sets k to the smaller of five and one less than the minority
count of the array being resampled. The leaked regimes resample the whole
training split; the corrected regime resamples the proper-training half, which
holds about half as many minority cases. So the two regimes can run SMOTE with
different neighbourhoods, and a difference in k is a difference in method, not
only in leakage.

This reports, per task, cohort and imbalance ratio, the smallest and mean k on
each of the two arrays over the split draws, and the share of draws where the
proper-training half falls below five.

Needs the task matrices, which the repository does not carry:

    python code/table_s3_k_neighbors.py /path/to/task-matrices

Published result: k is five in every configuration before the split; after it,
7 of 54 configurations fall below five, all at imbalance ratio 20, the lowest
being 2.
"""

import pathlib, sys
import numpy as np, pandas as pd
from sklearn.model_selection import train_test_split

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
OUT = REPO / "results" / "cohorts" / "k_neighbors_audit.csv"
COHORTS = ("tcga_brca", "tcga_luad", "tcga_lusc")
TASKS = ("stage", "tp53", "tnorm")
IRS = (1.0, 2.0, 3.0, 5.0, 10.0, 20.0)
TEST_FRAC = 0.25
SEEDS = 30


def subsample(y, ir, rng):
    """The audit's imbalance sweep: keep as much data as the ratio allows."""
    counts = np.bincount(y, minlength=2)
    maj_lab = int(np.argmax(counts)); mnr_lab = 1 - maj_lab
    maj, mnr = np.where(y == maj_lab)[0], np.where(y == mnr_lab)[0]
    n_min = min(len(mnr), int(np.floor(len(maj) / ir)))
    n_maj = min(len(maj), int(round(ir * n_min)))
    if n_min < 8 or n_maj < 8:
        return None
    return np.concatenate([rng.choice(maj, n_maj, replace=False),
                           rng.choice(mnr, n_min, replace=False)])


def stratified_half(y, seed):
    """The audit's proper-train / calibration split, class proportions kept."""
    rng = np.random.RandomState(seed)
    a, b = [], []
    for lab in np.unique(y):
        idx = np.where(y == lab)[0]
        rng.shuffle(idx)
        h = len(idx) // 2
        a += idx[:h].tolist(); b += idx[h:].tolist()
    return np.array(a, dtype=int), np.array(b, dtype=int)


def split_test(y, site, mode, seed):
    """The audit's two test splits: stratified random, or whole sites held out."""
    if mode == "random":
        tr, _ = train_test_split(np.arange(len(y)), test_size=TEST_FRAC,
                                 stratify=y, random_state=seed)
        return tr
    rng = np.random.RandomState(seed)
    sites = np.unique(site)
    rng.shuffle(sites)
    te = np.array([], dtype=int)
    for s in sites:
        cand = np.where(site == s)[0]
        if len(te) + len(cand) > TEST_FRAC * len(y) * 1.35 and len(te) > 0:
            continue
        te = np.concatenate([te, cand])
        if len(te) >= TEST_FRAC * len(y):
            break
    tr = np.setdiff1d(np.arange(len(y)), te)
    if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
        return None
    return tr


def k_of(y):
    """The rule in smote_fit: max(1, min(5, minority count - 1))."""
    return int(max(1, min(5, int(np.bincount(y, minlength=2).min()) - 1)))


def main(data_dir, out=OUT, seeds=SEEDS):
    data_dir = pathlib.Path(data_dir)
    rows = []
    for task in TASKS:
        for coh in COHORTS:
            f = data_dir / f"{coh}_{task}.npz"
            if not f.exists():
                print(f"  missing {f.name}, skipped")
                continue
            d = np.load(f, allow_pickle=True)
            y_all, site_all = d["y"], d["site"]
            for ir in IRS:
                pre, post = [], []
                for mode in ("random", "site"):
                  for seed in range(seeds):
                    rng = np.random.RandomState(seed)
                    sel = subsample(y_all, ir, rng)
                    if sel is None:
                        continue
                    y, site = y_all[sel], site_all[sel]
                    tr = split_test(y, site, mode, seed)
                    if tr is None:
                        continue
                    ytr = y[tr]
                    pre.append(k_of(ytr))                    # leaked regimes resample this
                    pa, _ = stratified_half(ytr, seed)
                    post.append(k_of(ytr[pa]))               # the corrected regime resamples this
                if not pre:
                    continue
                rows.append(dict(task=task, cohort=coh, ir=ir,
                                 k_pre_min=min(pre), k_pre_mean=float(np.mean(pre)),
                                 k_post_min=min(post), k_post_mean=float(np.mean(post)),
                                 frac_k_below5=float(np.mean(np.array(post) < 5))))
    df = pd.DataFrame(rows)
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    below = df[df.k_post_min < 5]
    print(f"  configurations: {len(df)};  below five after the split: {len(below)}"
          f"  (lowest k {int(df.k_post_min.min())})")
    if len(below):
        print("  imbalance ratios where that happens:", sorted(below.ir.unique()))
    print(f"  k before the split is five everywhere: {bool((df.k_pre_min == 5).all())}")
    print(f"written: {out}")
    return df


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: table_s3_k_neighbors.py <task-matrices-dir> [out.csv]")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else OUT)
