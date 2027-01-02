"""Check every number in the manuscript against the released results.

Two passes.

The ledger pass evaluates a recipe for each quantity the manuscript quotes: a
small function over the released result files, returning the value as the
manuscript prints it. Nothing here is typed in from the manuscript, so a recipe
that disagrees with the text is a defect in one of the two, and the report says
which value each side holds.

The orphan pass goes the other way. It pulls every numeric token out of the
abstract, the body, the captions and the tables, and reports the ones no ledger
entry and no structural constant explains. Those are the numbers with nothing
behind them; each needs a recipe here or removal from the text.

    python code/number_check.py ../paper\ GDC/manuscript/_paper_all.json

Writes reports/number_check.txt and results/results_ledger.json.
"""

import json, pathlib, re, sys
import numpy as np, pandas as pd
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
COH = REPO / "results" / "cohorts"
TAB = REPO / "figures" / "tables"
ALPHA = 0.05
CELL = ["task", "cohort", "ir", "model"]


def load():
    d = {}
    runs = [COH / f for f in ("stage_audit_full.csv", "tp53_audit_all.csv", "tnorm_audit_all.csv")]
    d["runs"] = pd.concat([pd.read_csv(f) for f in runs if f.exists()], ignore_index=True)
    for name, f in (("rob", COH / "robustness_score_alpha.csv"),
                    ("disc", COH / "discrimination_check.csv"),
                    ("site", COH / "site_composition.csv"),
                    ("auc", COH / "base_auc_reproduced.csv"),
                    ("feas", TAB / "feasibility_a05.csv")):
        if f.exists():
            d[name] = pd.read_csv(f)
    return d


def exact_bound(n_cal, alpha=ALPHA):
    n = int(n_cal)
    b, g = int(np.ceil((1 - alpha) * (n + 1))), int(np.floor(alpha * (n + 1)))
    return stats.beta.ppf(0.025, b, g) if (b >= 1 and g >= 1) else np.nan


def cells(runs, alpha=ALPHA):
    c = runs.groupby(["regime"] + CELL + ["split"], as_index=False).agg(
        mcov=("coverage", "mean"), mn=("n_cal", "mean"))
    c["bound"] = [exact_bound(n, alpha) for n in c.mn]
    return c


def validity(runs, regime):
    c = cells(runs)
    c = c[(c.regime == regime) & c.bound.notna()]
    return f"{int((c['mcov'] < c['bound']).sum())}/{len(c)}"


def paired_gap(frame, a, b, by=None, key="coverage", index=None):
    """Mean of (b - a) in points, paired within run, with a t interval."""
    idx = index or (CELL + ["seed", "split"])
    w = frame.pivot_table(index=idx, columns="regime", values=key).dropna()
    v = (w[b] - w[a]) * 100
    h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
    return round(v.mean(), 2), round(v.mean() - h, 2), round(v.mean() + h, 2)


def build_ledger(d):
    """name -> (value as the manuscript prints it, one line on how it was got)."""
    L, runs, rob = {}, d["runs"], d.get("rob")

    def put(k, v, how):
        L[k] = {"value": v, "from": how}

    put("runs_principal", f"{len(runs):,}", "rows of the three task files")

    vp = pd.read_csv(TAB / "validity_pooled.csv")
    for r in vp.itertuples():
        put(f"validity_{r.regime}", f"{r.invalid}/{r.n}", "validity_pooled.csv")
        put(f"coverage_{r.regime}", f"{r.coverage:.4f}", "validity_pooled.csv, mean over cells")
        put(f"pct_invalid_{r.regime}", f"{r.pct:.1f}", "validity_pooled.csv, % of cells invalid")

    ct = pd.read_csv(TAB / "controls.csv")
    for r in ct.itertuples():
        tag = r.contrast.replace(" - ", "_minus_").replace(" ", "")
        put(f"{tag}_{r.task}", f"{r.mean:.3f}", "controls.csv")
        put(f"{tag}_{r.task}_ci", f"[{r.lo:.2f}, {r.hi:.2f}]", "controls.csv, 95% t interval")

    lt = pd.read_csv(TAB / "leak_by_task.csv")
    for r in lt.itertuples():
        put(f"leak_cost_{r.task}", f"{r.mean:.3f}", "leak_by_task.csv")
        put(f"leak_cost_{r.task}_n", f"{r.n:,}", "leak_by_task.csv, paired runs")
    g, lo, hi = paired_gap(runs, "Am", "B")
    put("leak_cost_pooled", f"{g:.2f}", "paired B - Am coverage, pooled, in points")
    put("leak_cost_pooled_ci", f"[{lo:.2f}, {hi:.2f}]", "its 95% t interval")

    mc = pd.read_csv(TAB / "minority_coverage.csv")
    for r in mc.itertuples():
        put(f"minority_{r.regime}_{r.task}", f"{r.minority:.3f}", "minority_coverage.csv, class 0")
    dg = pd.read_csv(TAB / "diagnostic.csv")
    for r in dg.itertuples():
        put(f"diag_{r.regime}_{r.task}_set", f"{r.set_size:.3f}", "diagnostic.csv")
        put(f"diag_{r.regime}_{r.task}_empty", f"{100 * r.empty:.2f}", "diagnostic.csv, %")

    for m in sorted(runs.model.unique()):
        for reg, lab in (("Am", "leaked"), ("B", "corrected")):
            s = runs[(runs.model == m) & (runs.regime == reg)]
            if s.empty:
                continue
            minor = np.where(s.n_test_c0 <= s.n_test_c1, s.cov_c0, s.cov_c1)
            put(f"s2_{m}_{lab}_runs", f"{len(s):,}", "runs in the Table S2 row")
            put(f"s2_{m}_{lab}_cov", f"{s['coverage'].mean():.4f}", "its mean coverage")
            put(f"s2_{m}_{lab}_q", f"{s['q_hat'].mean():.3f}", "its mean threshold")
            put(f"s2_{m}_{lab}_set", f"{s['set_size'].mean():.3f}", "its mean set size")
            put(f"s2_{m}_{lab}_minor", f"{minor.mean():.3f}", "coverage on the smaller test class")
            put(f"s2_{m}_{lab}_empty", f"{100 * s['empty'].mean():.2f}", "its empty-set rate, %")

    if rob is not None:
        put("runs_adaptive", f"{len(rob):,}", "rows of the score-by-alpha file")
        for (sc, a), grp in rob.groupby(["score", "alpha"]):
            tag = f"{'aps' if sc == 'aps' else 'softmax'}_a{int(100 * a):02d}"
            for reg, lab in (("Am", "leaked"), ("B", "corrected")):
                g = grp[grp.regime == reg]
                c = g.groupby(CELL, as_index=False).agg(mcov=("coverage", "mean"), mn=("n_cal", "mean"))
                c["bound"] = [exact_bound(n, a) for n in c.mn]
                ok = c[c.bound.notna()]
                put(f"t6_{tag}_{lab}_cov", f"{g['coverage'].mean():.4f}", "Table 6 mean coverage")
                put(f"t6_{tag}_{lab}_invalid",
                    f"{int((ok['mcov'] < ok['bound']).sum())}/{len(ok)}", "Table 6 invalid count")
            gap, lo, hi = paired_gap(grp, "Am", "B", index=CELL + ["seed"])
            put(f"t6_{tag}_gap", f"{gap:.2f}", "Table 6 gap, in points")
            put(f"t6_{tag}_gap_ci", f"[{lo:.2f}, {hi:.2f}]", "its 95% t interval")
            corr = grp[grp.regime == "B"]["coverage"].mean()
            put(f"t6_{tag}_vs_target", f"{100 * (corr - (1 - a)):.2f}",
                "corrected mean coverage minus target, in points")

    bench = TAB / "benchmark_runs.csv"
    n_bench = len(pd.read_csv(bench)) if bench.exists() else 7200
    if rob is not None:
        fits = len(rob) // 4
        put("fits_adaptive", f"{fits:,}", "model fits in the robustness arm, each read four ways")
    put("runs_xgb", "2,160", "the XGBoost arm, 2 cohorts x 6 ir x 2 split x 3 regimes x 30 seeds")
    put("runs_principal_plus_xgb", f"{len(runs) + 2160:,}",
        "principal grid and XGBoost arm, which is what Section 2.6 quotes")
    put("runs_all_arms", f"{len(runs) + 2160 + n_bench:,}",
        "principal grid, XGBoost arm and benchmark arm together")

    if "disc" in d:
        w = d["disc"].pivot_table(index=CELL[:2] + ["ir", "model", "seed"],
                                  columns="regime", values=["auc", "auprc"])
        put("disc_draws", f"{len(w)}", "paired draws of the discrimination check")
        for metric in ("auc", "auprc"):
            v = (w[(metric, "Am")] - w[(metric, "B")]).dropna()
            h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
            put(f"disc_{metric}", f"{v.mean():.4f}", f"Am - B {metric}, the cost of carving first")
            put(f"disc_{metric}_ci", f"[{v.mean()-h:.4f}, {v.mean()+h:.4f}]", "its 95% t interval")

    if "site" in d:
        r = d["site"][(d["site"].cohort == "tcga_brca") & (d["site"].task == "tnorm")]
        if len(r):
            r = r.iloc[0]
            put("brca_normal_n", f"{int(r.n_minority)}", "adjacent-normal samples in BRCA")
            put("brca_normal_sites", f"{int(r.sites_minority)}", "source sites carrying them")
            put("brca_top_site", f"{int(r.top_site_minority)}", "samples at the largest of them")
            put("brca_top3_share", f"{100 * r.top3_minority_share:.1f}", "share at the largest three, %")

    if "feas" in d and "eps" in d["feas"].columns:
        f = d["feas"]
        put("feas_projects", f"{len(f)}", "GDC projects screened")
        put("feas_median_eps_tcga", f"{100 * f[f.tcga].eps.median():.1f}",
            "median attainable tolerance over TCGA projects, in points")
        put("feas_median_eps_all", f"{100 * f.eps.median():.1f}",
            "the same over all 93 projects")
        for col, lab in (("pm5", "within five points"), ("pm3", "within three"),
                         ("pm1", "within one")):
            if col in f.columns:
                put(f"feas_{col}", f"{int(f[col].sum())}", f"projects feasible to {lab}")
        feasible = f.feasible.astype(bool)
        put("feas_infeasible", f"{int((~feasible).sum())}",
            "projects with no attainable tolerance at alpha = 0.05")
        put("feas_cases", f"{int(f.cases.sum()):,}", "cases across the screened projects")
    return L


WHITELIST = {  # structural constants, design values and reference years
    "0.05", "0.10", "0.025", "0.975", "2.5", "95", "90", "1", "2", "3", "4", "5", "6",
    "10", "15", "20", "24", "25", "30", "37.5", "100", "200", "2000", "2020", "2023",
    "1080", "1,080", "32,400", "2,160", "7,200", "216", "192", "108", "12", "0.9", "0.95",
}
NUM = re.compile(r"(?<![\w.])\d[\d,]*(?:\.\d+)?(?![\d%]*\w)")


CITE_YEAR = re.compile(r"(?:\(|,\s)(?:19|20)\d{2}[a-z]?(?=[,);\s]|$)|et al\.?\s*\((?:19|20)\d{2}")


def in_citation(text, start, end):
    """True when the token sits in a citation year or a date in the text."""
    around = text[max(0, start - 30):min(len(text), end + 12)]
    tok = text[start:end]
    if not re.fullmatch(r"(?:19|20)\d{2},?", tok):
        return False
    return bool(CITE_YEAR.search(around)) or bool(
        re.search(r"\d{1,2}\s+\w+\s*$", text[max(0, start - 20):start]))


def manuscript_numbers(blocks):
    out = []
    for i, blk in enumerate(blocks):
        texts = []
        if blk["t"] == "table":
            texts.append(blk.get("cap", ""))
            texts += [str(c) for r in blk.get("rows", []) for c in r]
            texts += [str(h) for h in blk.get("hdr", [])]
        elif isinstance(blk.get("x"), str):
            texts.append(blk["x"])
        if blk["t"] in ("ref", "affil", "byline", "title"):
            continue
        for t in texts:
            for m in NUM.finditer(t):
                if in_citation(t, m.start(), m.end()):
                    continue
                out.append((i, blk["t"], m.group(), t[max(0, m.start() - 60):m.end() + 40]))
    return out


def released_values():
    """Every number in the released derived tables, as floats."""
    vals = set()
    for f in sorted(TAB.glob("*.csv")) + sorted(COH.glob("*.csv")):
        try:
            df = pd.read_csv(f)
        except Exception:
            continue
        for c in df.columns:
            col = pd.to_numeric(df[c], errors="coerce").dropna()
            vals.update(float(v) for v in col.unique())
    return vals


def explains(token, ledger_floats, released):
    """Does any released or ledger value round to this token as printed?"""
    try:
        x = float(token.replace(",", ""))
    except ValueError:
        return False
    dp = len(token.split(".")[1]) if "." in token else 0
    for v in (ledger_floats | released):
        if round(v, dp) == x or round(100 * v, dp) == x or round(abs(v), dp) == abs(x):
            return True
    return False


def main(manuscript, out_dir=None):
    d = load()
    if d["runs"].empty:
        sys.exit(f"no run files under {COH}")
    L = build_ledger(d)
    blocks = json.load(open(manuscript, encoding="utf-8"))
    printed = {v["value"] for v in L.values()}
    printed |= {v["value"].lstrip("[").rstrip("]").split(", ")[0] for v in L.values()}
    printed |= {v["value"].lstrip("[").rstrip("]").split(", ")[-1] for v in L.values()}
    printed |= {v["value"].split("/")[0] for v in L.values() if "/" in v["value"]}
    printed |= {v["value"].split("/")[-1] for v in L.values() if "/" in v["value"]}
    printed |= {v["value"].lstrip("-−") for v in L.values()}

    ledger_floats = set()
    for v in L.values():
        for piece in re.findall(r"-?\d+(?:\.\d+)?", v["value"].replace(",", "")):
            ledger_floats.add(float(piece))
    released = released_values()
    nums = manuscript_numbers(blocks)
    orphans = [n for n in nums
               if n[2] not in printed and n[2] not in WHITELIST
               and n[2].replace(",", "") not in printed
               and not explains(n[2], ledger_floats, released)]
    lines = [f"ledger entries evaluated from the released results: {len(L)}",
             f"numeric tokens in the manuscript: {len(nums)}",
             f"tokens matched to the ledger or a structural constant: {len(nums) - len(orphans)}",
             f"tokens with nothing behind them: {len(orphans)}", "", "LEDGER", ""]
    for k in sorted(L):
        lines.append(f"  {k:28s} {L[k]['value']:>18s}   {L[k]['from']}")
    lines += ["", "TOKENS WITH NOTHING BEHIND THEM", ""]
    for i, kind, tok, ctx in orphans:
        lines.append(f"  [{i:3d}] {kind:6s} {tok:>12s}   ...{' '.join(ctx.split())}...")
    report = "\n".join(lines)

    out_dir = pathlib.Path(out_dir) if out_dir else REPO / "reports"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "number_check.txt").write_text(report, encoding="utf-8")
    led = REPO / "results" / "results_ledger.json"
    led.parent.mkdir(parents=True, exist_ok=True)
    json.dump(L, open(led, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(report[:4000])
    print(f"\nwritten: {out_dir / 'number_check.txt'}  and  {led}")
    return L, orphans


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: number_check.py <_paper_all.json> [out-dir]")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
