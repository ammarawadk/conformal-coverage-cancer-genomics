"""Does the leak's cost follow calibration size rather than imbalance?

Regresses the coverage recovered by carving before resampling (regime B minus the
size-matched leaked regime Am, in percentage points) on log imbalance ratio, its
square, and calibration size, with and without cohort fixed effects. One cell is
one cohort at one imbalance ratio, averaged over both split schemes, both
principal learners and all seeds: 3 cohorts x 6 ratios = 18 cells per task.

Reproduces, for the stage task, R2 0.903 without fixed effects and 0.909 with
them, and for TP53 status 0.901 and 0.928. Calibration size carries a
significant coefficient on TP53 before cohort effects are added (-0.0098,
t = -2.70) and none after (t = -0.20), so what looks like a size effect there is
a cohort effect.

    python code/confound_regression.py
"""

import pathlib, sys
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
COHORTS = REPO / "results" / "cohorts"
TASKS = {"stage": "stage_audit_full.csv", "tp53": "tp53_audit_all.csv"}


def ols(y, columns, names):
    """Least squares with t statistics; returns (R2, {name: (coef, t)})."""
    X = np.column_stack([np.ones(len(y))] + list(columns))
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, k = X.shape
    se = np.sqrt(np.diag((resid @ resid / (n - k)) * np.linalg.pinv(X.T @ X)))
    r2 = 1 - (resid @ resid) / ((y - y.mean()) ** 2).sum()
    return r2, {nm: (beta[i + 1], beta[i + 1] / se[i + 1]) for i, nm in enumerate(names)}


def cells(df):
    """One row per cohort and imbalance ratio, averaged over split, learner and seed."""
    g = df.groupby(["cohort", "ir", "regime"], as_index=False).agg(
        mcov=("coverage", "mean"), ncal=("n_cal", "mean"))
    w = g.pivot_table(index=["cohort", "ir"], columns="regime", values="mcov").reset_index()
    ncal = g[g.regime == "Am"].set_index(["cohort", "ir"])["ncal"]
    w["n_cal"] = w.set_index(["cohort", "ir"]).index.map(ncal)
    w["cost"] = (w["B"] - w["Am"]) * 100          # percentage points recovered
    return w.dropna(subset=["cost", "n_cal"])


def main(task):
    w = cells(pd.read_csv(COHORTS / TASKS[task]))
    li, y = np.log(w.ir.values), w.cost.values
    terms = [li, li ** 2, w.n_cal.values]
    names = ["log ir", "log ir^2", "n_cal"]
    r2_plain, plain = ols(y, terms, names)
    fe = pd.get_dummies(w.cohort, drop_first=True).values.astype(float)
    r2_fe, withfe = ols(y, terms + [fe[:, j] for j in range(fe.shape[1])],
                        names + [f"cohort{j}" for j in range(fe.shape[1])])
    print(f"{task}: {len(w)} cells   R2 {r2_plain:.4f} plain -> {r2_fe:.4f} with cohort effects")
    for nm in names:
        print(f"    {nm:9s} plain {plain[nm][0]:9.4f} (t={plain[nm][1]:6.2f})"
              f"   with FE {withfe[nm][0]:9.4f} (t={withfe[nm][1]:6.2f})")
    return r2_plain, r2_fe


if __name__ == "__main__":
    for task in (sys.argv[1:] or TASKS):
        main(task)
