"""
How precise can a conformal coverage claim be on a GDC cohort?

Marques F. (2025), Stat. Probab. Lett., Thm 2: for split conformal with
calibration size n and nominal miscoverage alpha, the limiting empirical
coverage is  Beta(ceil((1-a)(n+1)), floor(a(n+1))).
A pair (n, alpha) is feasible only when ceil((1-a)(n+1)) <= n.

Outputs, per GDC project, the half-width eps such that the realised coverage
lies within eps of the target with probability tau.

Case counts: GDC API, Data Release 46.0 (2026-08-10), 93 projects.
"""
import csv, pathlib, sys, numpy as np
from scipy import stats                    # required: the former Monte-Carlo fallback
def beta_q(q, b, g): return stats.beta.ppf(q, b, g)   # moved the fourth decimal place
METHOD = "scipy exact"

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
CATALOGUE = REPO / "data" / "gdc_projects.tsv"
OUT_DIR = REPO / "results" / "feasibility"

def load_projects(path=CATALOGUE):
    """Case counts of all 93 GDC projects, read from the tracked catalogue file."""
    with open(path, newline="", encoding="utf-8") as f:
        return {r["project_id"]: int(r["summary.case_count"])
                for r in csv.DictReader(f, delimiter="\t")}

CAL_FRACTION = 0.20
TAU = 0.95

def eps_achievable(n_cal, alpha, tau=TAU):
    b = int(np.ceil((1 - alpha) * (n_cal + 1)))
    g = int(np.floor(alpha * (n_cal + 1)))
    if b > n_cal or g < 1:
        return None                      # target unreachable at this calibration size
    lo, hi = beta_q([(1 - tau) / 2, (1 + tau) / 2], b, g)
    return max(abs(lo - (1 - alpha)), abs(hi - (1 - alpha))), float(lo), float(hi)

def main(out=None):
    out = pathlib.Path(out) if out else OUT_DIR / "gdc_conformal_feasibility.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    projects = load_projects()
    rows = []
    for alpha in (0.05, 0.10):
        for p, n in sorted(projects.items(), key=lambda kv: -kv[1]):
            n_cal = round(CAL_FRACTION * n)
            r = eps_achievable(n_cal, alpha)
            e, qlo, qhi = r if r else (None, None, None)
            rows.append(dict(project=p, cases=n, n_cal=n_cal, alpha=alpha,
                             target=f"{100*(1-alpha):.0f}%",
                             eps=None if e is None else round(e, 4),
                             cov_low=None if e is None else round(qlo, 4),
                             cov_high=None if e is None else round(qhi, 4),
                             feasible=int(e is not None),
                             pm5=int(e is not None and e <= 0.05),
                             pm3=int(e is not None and e <= 0.03),
                             pm1=int(e is not None and e <= 0.01)))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for alpha in (0.05, 0.10):
        sub = [r for r in rows if r["alpha"] == alpha]
        ok = [r for r in sub if r["feasible"]]
        print(f"target {100*(1-alpha):.0f}%  [{METHOD}]  feasible {len(ok)}/{len(sub)}  "
              f"+/-5%: {sum(r['pm5'] for r in ok)}  +/-3%: {sum(r['pm3'] for r in ok)}  "
              f"+/-1%: {sum(r['pm1'] for r in ok)}")
    print("written:", out)

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
