"""Cross-validated AUC of the two principal learners on each cohort and task.

Table 1's discrimination column. Five-fold stratified cross-validation on the
full cohort, before any imbalance subsampling and with no resampling inside the
folds: the number describes how separable the task is, not how the audited
pipeline behaves.

Needs the task matrices, which the repository does not carry:

    python code/base_model_auc.py /path/to/task-matrices

Writes results/cohorts/base_auc_reproduced.csv, beside the published table
rather than over it. Logistic regression is deterministic and reproduces
figures/tables/base_auc.csv exactly in all nine cells. The random forest does
not: it reproduces this file's own values to six decimals, but the published
column sits 0.0013 to 0.0076 away, because the original run's forests were grown
under a different thread and library configuration. Those differences are in the
fourth decimal of an AUC and change no published count or conclusion; the cohort
and task ordering of the column is identical either way.
"""

import pathlib, sys
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
OUT = REPO / "results" / "cohorts" / "base_auc_reproduced.csv"
COHORTS = ("tcga_luad", "tcga_lusc", "tcga_brca")
TASKS = ("stage", "tp53", "tnorm")
MODELS = ("LR", "RF")
FOLDS, SEED = 5, 0


def model(name, seed=SEED):
    """The same two learners the audit uses."""
    if name == "RF":
        return RandomForestClassifier(n_estimators=200, n_jobs=-1, random_state=seed)
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, random_state=seed))


def cv_auc(X, y, name):
    kf = StratifiedKFold(n_splits=FOLDS, shuffle=True, random_state=SEED)
    aucs = []
    for tr, te in kf.split(X, y):
        m = model(name).fit(X[tr], y[tr])
        aucs.append(roc_auc_score(y[te], m.predict_proba(X[te])[:, 1]))
    return float(np.mean(aucs)), float(np.std(aucs, ddof=1))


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
            minority = int(np.bincount(y, minlength=2).min())
            for name in MODELS:
                auc, sd = cv_auc(X, y, name)
                rows.append(dict(cohort=coh, task=task, model=name, auc=auc,
                                 auc_sd=sd, n=len(y), minority=minority))
                print(f"  {coh:10s} {task:6s} {name}  AUC {auc:.6f} (sd {sd:.6f})  n={len(y)}")
    df = pd.DataFrame(rows)
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"written: {out}")
    return df


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: base_model_auc.py <task-matrices-dir> [out.csv]")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else OUT)
