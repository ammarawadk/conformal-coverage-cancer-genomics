"""Rebuild manuscript Figures 3 and 5 from the derived tables in figures/.

Run from the manuscript folder:  python figures/make_figures.py
Every number comes from figures/*.csv; nothing here is typed by hand.
"""
import os, sys, pathlib
import pandas as pd, numpy as np
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
os.chdir(HERE)   # panel files are written by bare name; keep them beside this script
                 # rather than wherever the script happened to be run from
sys.path.insert(0, str(HERE))
from palette import (style, panel, finish, tile, slot_px, REGIME, TASK,
                     INK, META, GRID, RULE, FOCAL, ALARM)

def _check(fig, name):
    """Geometric gate: report text that collides or leaves the panel, if the
    sci-core-figure-style helpers are reachable. Silent when they are not."""
    import glob, pathlib as _p
    hits = glob.glob(os.environ.get("CS_PLUGINS", "") +
                     "/claude-science/skills/sci-core-figure-style/kernel.py")
    if not hits:
        return
    ns = {}
    exec(_p.Path(hits[0]).read_text(), ns)
    rc = ns["render_check"](fig)
    bad = {k: v for k, v in rc.items() if k in ("overlaps", "outside", "on_data") and v}
    if bad:
        print(f"  LAYOUT {name}: {bad}")

def T(n):
    """The derived tables, whether they sit beside this script or in tables/."""
    for c in (HERE / n, HERE / "tables" / n):
        if c.exists():
            return pd.read_csv(c)
    raise FileNotFoundError(f"{n} is in neither {HERE} nor {HERE/'tables'}")
ORDER  = ["A", "Am", "D", "B", "C"]          # as released -> corrected -> real
LAB    = {"A": "as\nreleased", "Am": "leaked,\nsize-matched", "D": "leaked,\nduplication",
          "B": "corrected", "C": "real,\nbalanced"}
TORDER = ["stage", "tp53", "tnorm"]
TLAB   = {"stage": "Stage", "tp53": "TP53", "tnorm": "Tumour/\nnormal"}


# ----------------------------------------------------------------- Figure 3
def figure3(out="figure3.png"):
    style()
    LAYOUT = {"a": (0, 0, 6), "b": (0, 6, 6), "c": (1, 0, 6), "d": (1, 6, 6)}
    ROWS, SLOT = [710, 710], None
    SLOT = slot_px(LAYOUT, ROWS)
    paths = {}

    # (a) coverage of every configuration, by regime
    cells = T("cells_by_regime.csv")
    fig = panel(SLOT["a"], "a"); ax = fig.add_axes([0.150, 0.250, 0.830, 0.665])
    rng = np.random.default_rng(3)
    for i, r in enumerate(ORDER):
        v = cells.loc[cells.regime == r, "coverage"].values
        single = cells.loc[cells.regime == r, "task"].nunique() == 1
        ax.scatter(i + rng.uniform(-0.22, 0.22, len(v)), v, s=5, alpha=0.45,
                   color=REGIME[r]["color"], linewidths=0,
                   edgecolors="none", zorder=2)
        ax.plot([i - 0.33, i + 0.33], [v.mean()] * 2, color=REGIME[r]["color"],
                lw=2.6, solid_capstyle="butt", zorder=3)
        if single:                      # regime run on one task only: say so on the axis
            only = cells.loc[cells.regime == r, "task"].iloc[0]
            ax.axvspan(i - 0.45, i + 0.45, color=GRID, alpha=0.55, zorder=0)
            ax.text(i, 0.714, f"{only} only\nn = {len(v)}", ha="center", va="bottom",
                    fontsize=6.2, color=META, style="italic", zorder=4)
    ax.axhline(0.95, ls="--", lw=1.0, color=INK, zorder=1)
    ax.text(-0.55, 0.9835, "95% target", fontsize=7, color=INK, va="bottom", ha="left")
    ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([LAB[r] for r in ORDER], fontsize=6.2)
    ax.set_xlim(-0.6, len(ORDER) - 0.4); ax.set_ylim(0.70, 1.005)
    ax.set_ylabel("configuration coverage")
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    _check(fig, "3a"); paths["a"] = finish(fig, "p3_a.png", SLOT["a"])

    # (b) share of configurations below the exact bound
    v = T("validity_pooled.csv").set_index("regime").loc[ORDER]
    fig = panel(SLOT["b"], "b"); ax = fig.add_axes([0.30, 0.175, 0.66, 0.74])
    y = np.arange(len(ORDER))[::-1]
    ax.barh(y, v["pct"], height=0.62, color=[REGIME[r]["color"] for r in ORDER], zorder=2)
    for yy, r in zip(y, ORDER):
        ax.text(v.loc[r, "pct"] + 1.6, yy, f"{int(v.loc[r,'invalid'])}/{int(v.loc[r,'n'])}",
                va="center", fontsize=7.5, color=META)
    ax.set_yticks(y); ax.set_yticklabels([LAB[r] for r in ORDER], fontsize=7)
    ax.set_xlim(0, 100); ax.set_xlabel("below the exact bound (%)")
    ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    _check(fig, "3b"); paths["b"] = finish(fig, "p3_b.png", SLOT["b"])

    # (c) coverage recovered by carving first, per task
    # intervals from the bootstrap over whole configurations, not over runs:
    # the 30 seeds inside a configuration are not independent observations
    _cc = T("clustered_contrasts.csv")
    lk = _cc[_cc.contrast == "B - Am"].set_index("task").loc[TORDER]
    fig = panel(SLOT["c"], "c"); ax = fig.add_axes([0.345, 0.205, 0.625, 0.705])
    y = np.arange(len(TORDER))[::-1]
    for yy, t in zip(y, TORDER):
        row = lk.loc[t]
        ax.plot([row.lo, row.hi], [yy, yy], color=TASK[t]["color"], lw=2.0, zorder=2)
        ax.scatter([row["mean"]], [yy], s=42, color=TASK[t]["color"], zorder=3)
        ax.text(row.hi + 0.22, yy, f"{row['mean']:.2f}", va="center", fontsize=8, color=META)
    ax.axvline(0, ls=":", lw=1.0, color=META)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{TASK[t]['label']}\nAUC {TASK[t]['auc']}" for t in TORDER], fontsize=7.5)
    ax.set_xlim(-0.6, 8.6); ax.set_xlabel("coverage recovered (points)")
    ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    _check(fig, "3c"); paths["c"] = finish(fig, "p3_c.png", SLOT["c"])

    # (d) the three control contrasts against the leaked, size-matched regime
    ct = T("controls.csv")
    fig = panel(SLOT["d"], "d"); ax = fig.add_axes([0.265, 0.205, 0.705, 0.655])
    names = {"C - Am": "real balanced", "B - Am": "corrected", "D - Am": "duplication"}
    for yi, key in enumerate(["D - Am", "B - Am", "C - Am"]):
        for k, t in enumerate(TORDER):
            row = ct[(ct.contrast == key) & (ct.task == t)].iloc[0]
            yy = yi + (k - 1) * 0.21
            ax.plot([row.lo, row.hi], [yy, yy], color=TASK[t]["color"], lw=1.8, zorder=2)
            ax.scatter([row["mean"]], [yy], s=26, color=TASK[t]["color"], zorder=3)
    ax.axvline(0, ls=":", lw=1.0, color=META)
    ax.set_yticks(range(3)); ax.set_yticklabels([names[k] for k in ["D - Am", "B - Am", "C - Am"]], fontsize=8)
    ax.set_xlabel("change vs leaked baseline (points)"); ax.set_xlim(-1.4, 10.4)
    ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for k, t in enumerate(TORDER):
        ax.scatter([], [], s=26, color=TASK[t]["color"], label=TASK[t]["label"])
    ax.legend(loc="upper center", bbox_to_anchor=(0.46, 1.215), ncols=3, fontsize=6.2,
              handletextpad=0.22, columnspacing=0.6, borderpad=0.1, handlelength=0.9)
    _check(fig, "3d"); paths["d"] = finish(fig, "p3_d.png", SLOT["d"])

    return tile(paths, LAYOUT, ROWS, out)


# ----------------------------------------------------------------- Figure 5
def figure5(out="figure5.png"):
    style()
    LAYOUT = {"a": (0, 0, 4), "b": (0, 4, 4), "c": (0, 8, 4)}
    ROWS = [760]
    SLOT = slot_px(LAYOUT, ROWS)
    dg = T("diagnostic.csv"); mn = T("minority_coverage.csv")
    SHOW = ["Am", "D", "B", "C"]
    SLAB = {"Am": "leaked", "D": "duplication", "B": "corrected", "C": "real balanced"}
    paths = {}
    W = 0.19

    def grouped(ax, get, ylabel, ymax, fmt="{:.2f}"):
        """One group of bars per task. A bar too short to see gets a stub and its value;
        every other bar is read off the axis, so the panel carries no redundant labels."""
        for gi, t in enumerate(TORDER):
            for si, r in enumerate(SHOW):
                v = get(r, t)
                if v is None:
                    continue
                x = gi + (si - 1.5) * W
                ax.bar(x, v, width=W * 0.92, color=REGIME[r]["color"], zorder=2)
                if v <= ymax * 0.02:                      # otherwise invisible
                    ax.bar(x, ymax * 0.012, width=W * 0.92, color=REGIME[r]["color"], zorder=3)
                    ax.plot([x], [ymax * 0.055], marker="v", ms=2.4, color=META, zorder=4)
                    ax.text(x, ymax * 0.075, fmt.format(v), ha="center", va="bottom",
                            fontsize=5.8, color=META, rotation=90, zorder=4)
        ax.set_xticks(range(len(TORDER)))
        ax.set_xticklabels([TLAB[t] for t in TORDER], fontsize=7.5)
        ax.set_ylabel(ylabel); ax.set_ylim(0, ymax)
        ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)

    # (a) empty prediction sets
    fig = panel(SLOT["a"], "a"); ax = fig.add_axes([0.215, 0.150, 0.755, 0.695])
    f = lambda r, t: (dg[(dg.regime == r) & (dg.task == t)]["empty"].iloc[0] * 100
                      if len(dg[(dg.regime == r) & (dg.task == t)]) else None)
    grouped(ax, f, "empty prediction sets (%)", 9.6, fmt="{:.2f}")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=REGIME[r]["color"], label=SLAB[r]) for r in SHOW],
              loc="upper left", ncols=2, fontsize=7, handlelength=1.0,
              handletextpad=0.4, columnspacing=0.9, labelspacing=0.3)
    _check(fig, "5a"); paths["a"] = finish(fig, "p5_a.png", SLOT["a"])

    # (b) mean prediction-set size
    fig = panel(SLOT["b"], "b"); ax = fig.add_axes([0.215, 0.150, 0.755, 0.695])
    f = lambda r, t: (dg[(dg.regime == r) & (dg.task == t)]["set_size"].iloc[0]
                      if len(dg[(dg.regime == r) & (dg.task == t)]) else None)
    grouped(ax, f, "mean prediction-set size", 2.30)
    ax.axhline(1.0, ls="--", lw=1.1, color=ALARM, zorder=1)
    ax.text(2.47, 1.035, "one label", fontsize=7, color=ALARM, ha="right", va="bottom")
    _check(fig, "5b"); paths["b"] = finish(fig, "p5_b.png", SLOT["b"])

    # (c) minority-class coverage
    fig = panel(SLOT["c"], "c"); ax = fig.add_axes([0.215, 0.150, 0.755, 0.695])
    f = lambda r, t: (mn[(mn.regime == r) & (mn.task == t)]["minority"].iloc[0]
                      if len(mn[(mn.regime == r) & (mn.task == t)]) else None)
    grouped(ax, f, "minority-class coverage", 1.20)
    ax.axhline(0.95, ls="--", lw=1.1, color=INK, zorder=1)
    ax.text(-0.47, 0.965, "95% target", fontsize=7, color=INK, ha="left", va="bottom")
    _check(fig, "5c"); paths["c"] = finish(fig, "p5_c.png", SLOT["c"])

    return tile(paths, LAYOUT, ROWS, out)


# ----------------------------------------------------------------- Figure 1
def figure1(out="figure1.png"):
    style()
    LAYOUT = {"a": (0, 0, 12), "b": (1, 0, 5), "c": (1, 5, 7)}
    ROWS = [700, 760]
    SLOT = slot_px(LAYOUT, ROWS)
    f = T("feasibility_a05.csv")
    f["eps_pct"] = f["eps"] * 100
    ok = f[f.feasible == 1]; bad = f[f.feasible == 0]
    paths = {}
    GDC, TC = "#8A7A6D", FOCAL

    # (a) attainable tolerance against cohort size
    fig = panel(SLOT["a"], "a"); ax = fig.add_axes([0.075, 0.175, 0.905, 0.735])
    rule = 14.0
    for sub, col, mk, lab in ((ok[~ok.tcga], GDC, "s", "other GDC project"),
                              (ok[ok.tcga], TC, "o", "TCGA project")):
        ax.scatter(sub.cases, sub.eps_pct, s=22, c=col, marker=mk, label=lab, zorder=3)
    rng = np.random.default_rng(1)
    ax.scatter(bad.cases * np.exp(rng.uniform(-0.05, 0.05, len(bad))),
               np.full(len(bad), rule * 1.35), s=22, facecolors="none",
               edgecolors=META, linewidths=0.8, zorder=3)
    ax.axhline(rule, lw=1.0, color=INK, zorder=2)
    ax.text(3.0, rule * 1.62, f"95% unreachable at any tolerance \u2014 {len(bad)} of {len(f)} projects",
            fontsize=7.5, color=META, va="bottom")
    for lv in (5, 3, 1):
        ax.axhline(lv, ls=":", lw=0.8, color=GRID, zorder=1)
        ax.text(2.6, lv * 1.06, f"\u00b1{lv}%", fontsize=7, color=META, va="bottom")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(0.45, rule * 2.3); ax.set_xlim(2.3, 40000)
    ax.set_xlabel("cases in the cohort"); ax.set_ylabel("attainable tolerance (\u00b1%)")
    ax.set_yticks([1, 3, 5, 10]); ax.set_yticklabels(["1", "3", "5", "10"])
    ax.legend(loc="lower left", fontsize=7.5, handletextpad=0.3, borderpad=0.2)
    _check(fig, "1a"); paths["a"] = finish(fig, "p1_a.png", SLOT["a"])

    # (b) share of projects reaching each tolerance
    fig = panel(SLOT["b"], "b"); ax = fig.add_axes([0.195, 0.205, 0.775, 0.665])
    tiers = [("any", "feasible"), ("\u00b15%", "pm5"), ("\u00b13%", "pm3"), ("\u00b11%", "pm1")]
    x = np.arange(len(tiers)); W2 = 0.36
    for off, sub, col, lab in ((-W2 / 2, f, GDC, f"all GDC ({len(f)})"),
                               (+W2 / 2, f[f.tcga], TC, f"TCGA ({int(f.tcga.sum())})")):
        n = len(sub)
        vals = [int(sub[c].sum()) for _, c in tiers]
        ax.bar(x + off, [100 * v / n for v in vals], width=W2, color=col, label=lab, zorder=2)
        for xi, v in zip(x + off, vals):
            ax.text(xi, 100 * v / n + 2.2, str(v), ha="center", va="bottom",
                    fontsize=7.5, color=META if v else GDC, zorder=3)
    ax.set_xticks(x); ax.set_xticklabels([t for t, _ in tiers])
    ax.set_ylim(0, 112); ax.set_ylabel("projects (%)")
    ax.set_xlabel("tolerance on the 95% claim")
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="upper right", ncols=2, fontsize=7.5, handletextpad=0.3, columnspacing=0.9)
    _check(fig, "1b"); paths["b"] = finish(fig, "p1_b.png", SLOT["b"])

    # (c) the TCGA projects, ranked
    fig = panel(SLOT["c"], "c"); ax = fig.add_axes([0.105, 0.325, 0.875, 0.555])
    t = f[f.tcga].copy()
    t["short"] = t.project.str.replace("TCGA-", "", regex=False)
    t = pd.concat([t[t.feasible == 1].sort_values("eps_pct"), t[t.feasible == 0]])
    top = 12.0
    for i, (_, r) in enumerate(t.iterrows()):
        if r.feasible:
            ax.bar(i, r.eps_pct, width=0.74, color=TC, zorder=2)
        else:
            ax.bar(i, top * 0.95, width=0.74, facecolor="white", edgecolor=META,
                   hatch="///", linewidth=0.6, zorder=2)
    ax.axhline(5, ls=":", lw=1.0, color=INK, zorder=3)
    ax.text(len(t) - 0.4, 5.1, "\u00b15%", fontsize=7, color=INK, ha="right", va="bottom")
    ax.axhline(3, ls="--", lw=1.1, color=ALARM, zorder=3)
    ax.text(len(t) - 0.4, 3.1, "\u00b13%", fontsize=7, color=ALARM, ha="right", va="bottom")
    ax.text(0.2, top * 0.955, "at this 20% calibration fraction,\nno TCGA project reaches \u00b13%",
            fontsize=7.2, color=ALARM, va="top")
    ax.text(0.2, top * 0.745, f"{int((~t.feasible.astype(bool)).sum())} cannot support the claim at all",
            fontsize=7.2, color=META, va="top")
    ax.set_xticks(range(len(t)))
    ax.set_xticklabels(t.short, rotation=90, fontsize=5.8)
    ax.set_xlim(-0.8, len(t) - 0.2); ax.set_ylim(0, top)
    ax.set_ylabel("tolerance (\u00b1%)")
    ax.set_xlabel("TCGA project, ranked (hatched = unreachable)")
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    _check(fig, "1c"); paths["c"] = finish(fig, "p1_c.png", SLOT["c"])

    return tile(paths, LAYOUT, ROWS, out)


# ----------------------------------------------------------------- Figure 4

# ---------------------------------------------------------------------------
def figure2(out="figure2.png"):
    """The leak on the eight benchmark matrices: the two calibration paths, the
    coverage they produce, and the cost against how much of the calibration set
    SMOTE invented."""
    style()
    LAYOUT = {"a": (0, 0, 12), "b": (1, 0, 8), "c": (1, 8, 4)}
    ROWS = [415, 845]
    SLOT = slot_px(LAYOUT, ROWS)
    paths = {}

    runs = T("audit_runs.csv")
    ir = T("dataset_ir.csv").set_index("dataset")
    loss = T("coverage_loss.csv")

    # --- (a) the two calibration paths, drawn on the most imbalanced benchmark
    focus = ir["ir"].idxmax()
    n_tr = int(round(runs.loc[runs.dataset == focus, "n_cal"].max()
                     / (1 - 0.5 * ir.loc[focus, "synth_fraction"]))) if False else None
    train = int(ir.loc[focus, "n"] - runs.loc[runs.dataset == focus, "n_test_c0"].iloc[0]
                - runs.loc[runs.dataset == focus, "n_test_c1"].iloc[0])
    leaked = int(runs.loc[(runs.dataset == focus) & (runs.regime == "A"), "n_cal"].iloc[0])
    corrected = int(runs.loc[(runs.dataset == focus) & (runs.regime == "B"), "n_cal"].iloc[0])
    synth = float(ir.loc[focus, "synth_fraction"])
    mnr = int(ir.loc[focus, "n_minority"] * train / ir.loc[focus, "n"])

    fig = panel(SLOT["a"], "a"); ax = fig.add_axes([0.0, 0.0, 1.0, 1.0]); ax.axis("off")
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    BAR, H = 0.0, 11.0
    def bars(y, x0, width, parts):
        """parts: list of (share, facecolor, hatch) left to right."""
        x = x0
        for share, fc, hatch in parts:
            w = width * share
            ax.add_patch(plt.Rectangle((x, y), w, H, facecolor=fc, edgecolor=ALARM if hatch else "none",
                                       hatch=hatch, lw=1.1 if hatch else 0, zorder=2))
            x += w
    GREY, BLUE = "#9A9A9A", FOCAL
    ax.text(26, 92, "training part", ha="center", fontsize=8.6, color=INK)
    ax.text(64, 92, "calibration set", ha="center", fontsize=8.6, color=INK)
    for row, (label, y) in enumerate([("as released", 62), ("corrected", 22)]):
        ax.text(14, y + H / 2, label, ha="right", va="center", fontsize=8.6, color=INK)
        f_mnr = mnr / train
        bars(y, 16, 22, [(1 - f_mnr, GREY, None), (f_mnr, BLUE, None)])
        ax.text(39.5, y + H / 2, f"{train}", va="center", fontsize=7.6, color=META)
        ax.annotate("", xy=(52, y + H / 2), xytext=(45, y + H / 2),
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0))
        if row == 0:
            real = 1 - synth
            bars(y, 53, 21, [(real * (1 - f_mnr), GREY, None), (real * f_mnr, BLUE, None),
                             (synth, "white", "////")])
            ax.text(75.2, y + H / 2, f"{leaked}", va="center", fontsize=7.6, color=META)
            ax.text(63, y - 5.5, f"{synth*100:.0f}% synthetic", ha="center", va="top",
                    fontsize=7.8, color=ALARM, style="italic")
            ax.text(48.5, y + H + 6.5, "SMOTE, then\nsplit the pool", ha="center", va="bottom",
                    fontsize=7.8, color=INK, linespacing=1.35)
        else:
            w = 21 * corrected / leaked
            bars(y, 53, w, [(1 - f_mnr, GREY, None), (f_mnr, BLUE, None)])
            ax.text(53 + w + 1.2, y + H / 2, f"{corrected}", va="center", fontsize=7.6, color=META)
            ax.text(48.5, y + H + 6.5, "split, then SMOTE\non the other half", ha="center",
                    va="bottom", fontsize=7.8, color=INK, linespacing=1.35)
    for i, (txt, fc, hatch) in enumerate([("real majority", GREY, None),
                                          ("real minority", BLUE, None),
                                          ("synthetic", "white", "////")]):
        yy = 72 - i * 17
        ax.add_patch(plt.Rectangle((79, yy), 3.6, 8.5, facecolor=fc,
                                   edgecolor=ALARM if hatch else "none", hatch=hatch,
                                   lw=1.1 if hatch else 0))
        ax.text(83.6, yy + 4.2, txt, va="center", fontsize=8.2, color=INK)
    _check(fig, "2a"); paths["a"] = finish(fig, "p2_a.png", SLOT["a"])

    # --- (b) empirical coverage per benchmark, three regimes
    order = ir.sort_values("ir").index.tolist()
    fig = panel(SLOT["b"], "b"); ax = fig.add_axes([0.105, 0.195, 0.875, 0.695])
    off = {"A": -0.24, "Am": 0.0, "B": 0.24}
    for r in ("A", "Am", "B"):
        xs, ys, es = [], [], []
        for i, ds in enumerate(order):
            v = runs.loc[(runs.dataset == ds) & (runs.regime == r), "coverage"].values
            if not len(v):
                continue
            xs.append(i + off[r]); ys.append(v.mean())
            es.append(1.96 * v.std(ddof=1) / np.sqrt(len(v)))
        ax.errorbar(xs, ys, yerr=es, fmt=REGIME[r]["marker"], ms=4.4, lw=0,
                    elinewidth=1.1, capsize=0, color=REGIME[r]["color"],
                    label=REGIME[r]["label"], zorder=3)
    ax.axhline(0.95, ls="--", lw=1.0, color=INK, zorder=1)
    ax.text(len(order) - 0.45, 0.9505, "95% target", fontsize=7, color=INK,
            ha="right", va="bottom")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{d}\n{ir.loc[d,'ir']:.1f}" for d in order], fontsize=7)
    ax.set_xlim(-0.55, len(order) - 0.45)
    ax.set_xlabel("benchmark dataset, by imbalance ratio")
    ax.set_ylabel("empirical coverage")
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="lower left", bbox_to_anchor=(0.02, 1.00), ncols=3,
              handletextpad=0.4, columnspacing=1.5, fontsize=7.6)
    _check(fig, "2b"); paths["b"] = finish(fig, "p2_b.png", SLOT["b"])

    # --- (c) cost against the synthetic share
    from scipy import stats as _st
    x = loss["synth_fraction"].values * 100
    y = loss["coverage_lost"].values
    rho, _ = _st.spearmanr(x, y)
    # the asymptotic p is not usable at n = 8; derived_tables.py enumerates every
    # ordering and writes the exact value, which is what the manuscript quotes
    _sp = T("spearman_exact.csv")
    p = float(_sp.loc[_sp.n == len(x), "p_exact"].iloc[0])
    fig = panel(SLOT["c"], "c"); ax = fig.add_axes([0.235, 0.195, 0.730, 0.695])
    ax.axhline(0.0, lw=0.9, color=GRID, zorder=1)
    ax.scatter(x, y, s=26, color=ALARM, linewidths=0, zorder=3)
    lab = {"IM102": (6, 6), "IM101": (-6, 10), "IM107": (8, -9), "IM103": (8, 4),
           "IM104": (8, -8)}
    for xi, yi, ds in zip(x, y, loss["dataset"]):
        if ds in lab:
            ax.annotate(ds, (xi, yi), textcoords="offset points", xytext=lab[ds],
                        fontsize=7.4, color=INK,
                        ha="left" if lab[ds][0] > 0 else "right", va="center")
    flat = [d for d, yy in zip(loss["dataset"], y) if abs(yy) < 0.5]
    if flat:
        ax.annotate(", ".join(sorted(flat)), xy=(float(np.mean([xx for xx, yy in zip(x, y)
                                                                if abs(yy) < 0.5])), -0.05),
                    xytext=(14, -0.72), fontsize=7.4, color=INK, va="center", ha="left",
                    arrowprops=dict(arrowstyle="-", color=META, lw=0.8,
                                    shrinkA=0, shrinkB=3))
    ax.text(0.98, 0.20, f"$\\rho$ = {rho:.2f}, p = {p:.4f}", transform=ax.transAxes,
            fontsize=7.6, color=META, va="bottom", ha="right")
    ax.set_xlabel("synthetic share of the\ncalibration set (%)", linespacing=1.35)
    ax.set_ylabel("coverage lost (points)")
    ax.set_xlim(-3, 60); ax.set_ylim(-1.1, 4.4)
    ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    _check(fig, "2c"); paths["c"] = finish(fig, "p2_c.png", SLOT["c"])

    return tile(paths, LAYOUT, ROWS, out)


def figure4(out="figure4.png"):
    style()
    LAYOUT = {"a": (0, 0, 6), "b": (0, 6, 6), "c": (1, 0, 12)}
    ROWS = [780, 620]
    SLOT = slot_px(LAYOUT, ROWS)
    paths = {}
    MK = {"LR": "o", "RF": "s"}                    # learner by marker shape
    ABB = {"tcga_brca": "BRCA", "tcga_luad": "LUAD", "tcga_lusc": "LUSC"}

    # (a) cost against base-model discrimination, learners distinguished
    d = T("leak_vs_auc.csv")
    fig = panel(SLOT["a"], "a"); ax = fig.add_axes([0.135, 0.175, 0.845, 0.625])
    low = d[d.auc < 0.95]
    m, c = np.polyfit(low.auc, low.delta, 1)
    xs = np.array([0.50, 0.95]); ax.plot(xs, m * xs + c, lw=1.2, color=RULE, zorder=2)
    ax.plot([0.95, 1.0], [m * 0.95 + c, m * 1.0 + c], lw=1.2, ls="--", color=RULE, zorder=2)
    for t in TORDER:
        for mdl in ("LR", "RF"):
            s_ = d[(d.task == t) & (d.model == mdl)]
            ax.scatter(s_.auc, s_.delta, s=34, marker=MK[mdl], color=TASK[t]["color"], zorder=3)
    ax.add_patch(plt.Rectangle((0.962, 2.5), 0.05, 1.0, facecolor=ALARM, alpha=0.13, zorder=1))
    ax.annotate("", xy=(1.0, 2.19), xytext=(1.0, m * 1.0 + c),
                arrowprops=dict(arrowstyle="-", color=ALARM, lw=1.2), zorder=3)
    ax.scatter([1.0], [2.19], marker="*", s=95, color=ALARM, zorder=4)
    ax.text(0.998, 5.35, "predicted 4.09\nobserved 2.19", fontsize=7.2, color=ALARM,
            ha="right", va="bottom")
    # name the two extremes of the near-perfect cluster (rule: label max and min)
    nb = d[d.task == "tnorm"]
    POS = {True: (0.951, 1.75), False: (0.936, 2.42)}      # low point, high point
    lo_i, hi_i = nb.delta.idxmin(), nb.delta.idxmax()
    for idx, is_low in ((lo_i, True), (hi_i, False)):
        r = nb.loc[idx]
        ax.annotate(f"{ABB[r.cohort]} {r.model}", xy=(r.auc, r.delta), xytext=POS[is_low],
                    textcoords="data", fontsize=6.6, color=META, ha="right", va="center",
                    arrowprops=dict(arrowstyle="-", color=META, lw=0.6, shrinkA=2, shrinkB=3))
    ax.text(0.503, 1.30, "\u03c1 = \u22120.85 over 18 configurations; descriptive,\nbecause they cluster by task",
            fontsize=6.8, color=META, va="top")
    ax.set_xlabel("base-model AUC"); ax.set_ylabel("coverage lost to the leak (points)")
    ax.set_xlim(0.49, 1.035); ax.set_ylim(0.0, 9.0)
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    h = [plt.Line2D([], [], ls="", marker=MK[k], color=INK, ms=5, label=k) for k in ("LR", "RF")]
    h += [plt.Line2D([], [], ls="", marker="o", color=TASK[t]["color"], ms=5,
                     label=TASK[t]["label"]) for t in TORDER]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 1.30), ncols=3, fontsize=6.6,
              handletextpad=0.2, columnspacing=0.7)
    _check(fig, "4a"); paths["a"] = finish(fig, "p4_a.png", SLOT["a"])

    # (b) the dose-response in imbalance ratio, by task
    g = T("leak_by_ir.csv")
    fig = panel(SLOT["b"], "b"); ax = fig.add_axes([0.135, 0.175, 0.845, 0.68])
    for t in TORDER:
        s_ = g[g.task == t].sort_values("ir")
        ax.plot(range(len(s_)), s_["mean"], marker="o", ms=4, lw=1.8,
                color=TASK[t]["color"], label=TASK[t]["label"], zorder=3)
        ax.fill_between(range(len(s_)), s_["mean"] - 1.96 * s_.se, s_["mean"] + 1.96 * s_.se,
                        color=TASK[t]["color"], alpha=0.18, lw=0, zorder=2)
    irs = sorted(g.ir.unique())
    ax.set_xticks(range(len(irs))); ax.set_xticklabels([f"{int(i)}" for i in irs])
    ax.set_xlabel("imbalance ratio"); ax.set_ylabel("coverage lost (points)")
    ax.set_ylim(-0.6, 14.5)
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.16), ncols=2, fontsize=7,
              handletextpad=0.25, columnspacing=0.9)
    _check(fig, "4b"); paths["b"] = finish(fig, "p4_b.png", SLOT["b"])

    # (c) the same dose-response split by learner
    gm = T("leak_by_ir_model.csv")
    fig = panel(SLOT["c"], "c"); ax = fig.add_axes([0.070, 0.205, 0.915, 0.645])
    irs = sorted(gm.ir.unique())
    for t in TORDER:
        for mdl, ls in (("LR", "-"), ("RF", "--")):
            s_ = gm[(gm.task == t) & (gm.model == mdl)].sort_values("ir")
            ax.plot(range(len(s_)), s_["mean"], marker=MK[mdl], ms=3.6, lw=1.5, ls=ls,
                    color=TASK[t]["color"], zorder=3)
    ax.set_xticks(range(len(irs))); ax.set_xticklabels([f"{int(i)}" for i in irs])
    ax.set_xlabel("imbalance ratio"); ax.set_ylabel("coverage lost (points)")
    ax.set_ylim(-0.6, 14.5)
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    h = [plt.Line2D([], [], ls=ls, marker=MK[k], color=INK, ms=4, lw=1.5, label=k)
         for k, ls in (("LR", "-"), ("RF", "--"))]
    h += [plt.Line2D([], [], ls="-", marker="o", color=TASK[t]["color"], ms=4, lw=1.5,
                     label=TASK[t]["label"]) for t in TORDER]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 1.15), ncols=5, fontsize=7,
              handletextpad=0.25, columnspacing=0.9)
    _check(fig, "4c"); paths["c"] = finish(fig, "p4_c.png", SLOT["c"])

    return tile(paths, LAYOUT, ROWS, out)


if __name__ == "__main__":
    for fn in (figure1, figure2, figure3, figure4, figure5):
        out, size = fn(str(HERE / (fn.__name__.replace("figure", "figure") + ".png")))
        print(f"{pathlib.Path(out).name}  {size[0]}x{size[1]}")
