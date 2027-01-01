"""Rebuild the derived tables that the figures read, from the stored results.

Every table in figures/tables/ except base_auc.csv comes from results/ by the
aggregations below. base_auc.csv needs the expression matrices and is written by
base_model_auc.py; leak_vs_auc.csv joins it, so it is rebuilt only when that
file is present.

Three conventions matter and are easy to get wrong:

  * A cell's exact bound is taken at floor(mean n_cal), not at the rounded mean.
  * A cell enters the validity count only when that bound exists. It does not
    when floor(alpha*(n+1)) < 1, i.e. below n_cal = 19 at alpha = 0.05. Regime C
    carves a small class-balanced calibration set, so 24 of its 216 cells fall
    below that line and cannot be tested: hence 0 of 192, not 0 of 216.
  * The p values are Wilcoxon signed-rank on the paired differences, not t
    tests. The confidence intervals are t intervals on the same differences.

    python code/derived_tables.py            # rebuild in place
    python code/derived_tables.py --check    # compare with what is there, write nothing
"""

import pathlib, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
RESULTS = REPO / "results"
OUT = REPO / "figures" / "tables"
ALPHA = 0.05
TASKS = {"stage": "stage_audit_full.csv", "tp53": "tp53_audit_all.csv",
         "tnorm": "tnorm_audit_all.csv"}
LABEL = {"stage": "Pathologic stage", "tp53": "TP53 status", "tnorm": "Tumour vs normal"}
RUN_KEY = ["task", "cohort", "ir", "split", "model", "seed"]


def exact_bound(n_cal, alpha=ALPHA):
    """Lower 2.5% point of the coverage distribution at this calibration size.

    Coverage follows Beta(ceil((1-alpha)(n+1)), floor(alpha*(n+1))). Returns NaN
    when the second shape parameter is below one: there is no exact bound, so the
    cell cannot be tested for validity.
    """
    n = int(n_cal)                      # floor, not round
    b, g = int(np.ceil((1 - alpha) * (n + 1))), int(np.floor(alpha * (n + 1)))
    return stats.beta.ppf(0.025, b, g) if (b >= 1 and g >= 1) else np.nan


def load_runs():
    return pd.concat([pd.read_csv(RESULTS / "cohorts" / f).assign(task=t)
                      for t, f in TASKS.items()], ignore_index=True)


def cells_by_regime(runs):
    c = runs.groupby(["cohort", "ir", "split", "model", "regime", "task"], as_index=False).agg(
        n_cal=("n_cal", "mean"), coverage=("coverage", "mean"),
        empty=("empty", "mean"), set_size=("set_size", "mean"))
    c["bound"] = [exact_bound(n) for n in c.n_cal]
    c["invalid"] = c.coverage < c.bound
    return c


def validity_pooled(cells):
    t = cells[cells.bound.notna()]           # testable cells only
    v = t.groupby("regime", as_index=False).agg(
        invalid=("invalid", "sum"), n=("invalid", "size"), coverage=("coverage", "mean"),
        empty=("empty", "mean"), set_size=("set_size", "mean"))
    v["pct"] = (100 * v.invalid / v.n).round(1)
    return v


def paired(runs):
    w = runs.pivot_table(index=RUN_KEY, columns="regime", values="coverage").reset_index()
    for r in ("B", "C", "D"):
        w[f"d{r}"] = (w[r] - w["Am"]) * 100
    return w


def _interval(v):
    se = v.std(ddof=1) / np.sqrt(len(v))
    h = stats.t.ppf(0.975, len(v) - 1) * se
    return v.mean(), v.mean() - h, v.mean() + h, stats.wilcoxon(v).pvalue


def controls(w):
    rows = []
    for task in TASKS:
        s = w[w.task == task]
        for r in ("B", "C", "D"):
            v = s[f"d{r}"].dropna()
            if len(v) == 0:
                continue
            mean, lo, hi, p = _interval(v)
            rows.append(dict(task=task, contrast=f"{r} - Am", n=len(v),
                             mean=mean, lo=lo, hi=hi, p=p))
    return pd.DataFrame(rows)


def leak_by_task(w):
    rows = []
    for task in TASKS:
        v = w.loc[w.task == task, "dB"].dropna()
        mean, lo, hi, p = _interval(v)
        rows.append(dict(task=task, label=LABEL[task], n=len(v),
                         mean=mean, lo=lo, hi=hi, p=p))
    return pd.DataFrame(rows)


def leak_by_ir(w):
    g = w.dropna(subset=["dB"]).groupby(["task", "ir"], as_index=False).agg(
        mean=("dB", "mean"), count=("dB", "size"), std=("dB", "std"))
    g["se"] = g["std"] / np.sqrt(g["count"])
    return g[["ir", "mean", "count", "std", "task", "se"]]


def leak_by_ir_model(w):
    """Figure 4 splits the imbalance sweep by learner as well as by task."""
    g = w.dropna(subset=["dB"]).groupby(["task", "ir", "model"], as_index=False).agg(
        mean=("dB", "mean"), count=("dB", "size"), std=("dB", "std"))
    g["se"] = g["std"] / np.sqrt(g["count"])
    return g[["task", "model", "ir", "mean", "count", "std", "se"]]


def diagnostic(runs):
    """Averaged over runs, not over cells: every run carries equal weight."""
    return runs.groupby(["regime", "task"], as_index=False).agg(
        empty=("empty", "mean"), set_size=("set_size", "mean"),
        coverage=("coverage", "mean"))[["regime", "empty", "set_size", "coverage", "task"]]


def minority_coverage(runs):
    """Coverage on class 0, which the imbalance sweep makes the smaller class in
    every task. Taken structurally rather than by comparing test-set counts: a
    site split can invert those counts in a given draw without changing which
    class the sweep subsampled."""
    return runs.groupby(["regime", "task"], as_index=False).agg(
        minority=("cov_c0", "mean"))[["regime", "minority", "task"]]


def feasibility_a05():
    f = pd.read_csv(RESULTS / "feasibility" / "gdc_conformal_feasibility.csv")
    f = f[f.alpha == ALPHA].copy()
    f["tcga"] = f.project.str.startswith("TCGA-")
    return f


TABLES = {
    "cells_by_regime.csv": lambda d: d["cells"],
    "validity_pooled.csv": lambda d: validity_pooled(d["cells"]),
    "controls.csv": lambda d: controls(d["paired"]),
    "leak_by_task.csv": lambda d: leak_by_task(d["paired"]),
    "leak_by_ir.csv": lambda d: leak_by_ir(d["paired"]),
    "leak_by_ir_model.csv": lambda d: leak_by_ir_model(d["paired"]),
    "diagnostic.csv": lambda d: diagnostic(d["runs"]),
    "minority_coverage.csv": lambda d: minority_coverage(d["runs"]),
    "feasibility_a05.csv": lambda d: feasibility_a05(),
}


def build():
    runs = load_runs()
    cells = cells_by_regime(runs)
    return {"runs": runs, "cells": cells, "paired": paired(runs)}


def main(check=False):
    d = build()
    for name, fn in TABLES.items():
        new = fn(d)
        path = OUT / name
        if not check:
            new.to_csv(path, index=False)
            print(f"  wrote {name}  {new.shape}")
            continue
        old = pd.read_csv(path)
        keys = [c for c in ("task", "cohort", "ir", "split", "model", "regime",
                            "contrast", "project") if c in old.columns and c in new.columns]
        m = old.merge(new, on=keys, suffixes=("_o", "_n"))
        worst, where = 0.0, ""
        for c in old.columns:
            if c in keys or f"{c}_o" not in m:
                continue
            a, b = m[f"{c}_o"], m[f"{c}_n"]
            if a.dtype == bool or b.dtype == bool:
                diff = float((a.astype(bool) != b.astype(bool)).sum())
            else:
                a, b = pd.to_numeric(a, errors="coerce"), pd.to_numeric(b, errors="coerce")
                if a.isna().all():
                    continue
                diff = (a - b).abs().max()
            if pd.notna(diff) and diff > worst:
                worst, where = diff, c
        rows = "rows match" if len(m) == len(old) == len(new) else \
               f"ROWS {len(old)} stored / {len(new)} rebuilt / {len(m)} joined"
        print(f"  {name:24s} {rows:48s} max|diff| {worst:.3e} ({where})")


if __name__ == "__main__":
    main(check="--check" in sys.argv)
