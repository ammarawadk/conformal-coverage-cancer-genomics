"""What carving the calibration set first costs the model.

Carving before resampling is the fix, and it is nearly free, but not quite: SMOTE
then sees only half the training minority class, so the classifier is fitted on a
thinner synthetic neighbourhood. This measures that, holding the proper-training
half at the same size in both regimes so the comparison is of composition and not
of sample size.

Paired within draw: one cohort, task, imbalance ratio, learner and seed gives one
fit under the leaked size-matched regime and one under the corrected regime, on
the same split. Reuses cohort_audit.py's subsampling, splitting and carving, so
only what the classifier is fitted on differs.

Grid: two tasks (stage, TP53 status) x three cohorts x two imbalance ratios
(10, 20) x two learners x 10 seeds = 240 paired draws, random splits.

Needs the task matrices, which the repository does not carry:

    python code/discrimination_cost.py /path/to/task-matrices

Writes results/cohorts/discrimination_check.csv.
"""

import pathlib, sys
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import train_test_split

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))
from cohort_audit import subsample, carve, model, TEST_FRAC

OUT = REPO / "results" / "cohorts" / "discrimination_check.csv"
TASKS = ("stage", "tp53")
COHORTS = ("tcga_brca", "tcga_luad", "tcga_lusc")
IRS = (10.0, 20.0)
MODELS = ("LR", "RF")
SEEDS = 10


def one_draw(X, y, ir, name, seed):
    """Fit the same split under both regimes; return one row each, or None."""
    rng = np.random.RandomState(seed)
    sel = subsample(y, ir, rng)
    if sel is None:
        return None
    Xs, ys = X[sel], y[sel]
    tr, te = train_test_split(np.arange(len(ys)), test_size=TEST_FRAC,
                              stratify=ys, random_state=seed)
    out = []
    for regime in ("Am", "B"):
        got = carve(Xs[tr], ys[tr], regime, seed)
        if got is None:
            return None
        Xp, yp = got[0], got[1]
        if len(np.unique(yp)) < 2:
            return None
        m = model(name, seed).fit(Xp, yp)
        p = m.predict_proba(Xs[te])[:, 1]
        out.append(dict(regime=regime, auc=roc_auc_score(ys[te], p),
                        auprc=average_precision_score(ys[te], p), n_proper=len(yp)))
    return out


def main(data_dir, out=OUT):
    data_dir = pathlib.Path(data_dir)
    rows = []
    for task in TASKS:
        for coh in COHORTS:
            f = data_dir / f"{coh}_{task}.npz"
            if not f.exists():
                print(f"  missing {f.name}, skipped")
                continue
            d = np.load(f, allow_pickle=True)
            X, y = d["X"], d["y"]
            for ir in IRS:
                for name in MODELS:
                    for seed in range(SEEDS):
                        got = one_draw(X, y, ir, name, seed)
                        if not got:
                            continue
                        for r in got:
                            rows.append(dict(task=task, cohort=coh, ir=ir, model=name,
                                             seed=seed, **r))
    df = pd.DataFrame(rows)
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    w = df.pivot_table(index=["task", "cohort", "ir", "model", "seed"],
                       columns="regime", values=["auc", "auprc", "n_proper"])
    from scipy import stats
    print(f"  {len(w)} paired draws")
    for metric in ("auc", "auprc"):
        v = (w[(metric, "B")] - w[(metric, "Am")]).dropna()
        h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
        print(f"    B - Am {metric:6s} {v.mean():+.4f} [{v.mean()-h:+.4f}, {v.mean()+h:+.4f}]")
    print(f"    proper-training size: Am {w[('n_proper','Am')].mean():.1f}, "
          f"B {w[('n_proper','B')].mean():.1f}")
    print(f"written: {out}")
    return df


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: discrimination_cost.py <task-matrices-dir> [out.csv]")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else OUT)
