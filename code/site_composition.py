"""How the tissue source sites are distributed in each cohort and class.

Section 3.3 explains the three configurations that stay invalid under carving by
the source-site structure of the breast cohort's adjacent-normal class. This
counts that structure: per cohort and task, how many sites carry each class, how
concentrated the minority class is across them, and how many sites carry both.

Needs the task matrices, which the repository does not carry:

    python code/site_composition.py /path/to/task-matrices

Writes results/cohorts/site_composition.csv, one row per cohort and task.
"""

import pathlib, sys
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
OUT = REPO / "results" / "cohorts" / "site_composition.csv"
TASKS = ("stage", "tp53", "tnorm")
COHORTS = ("tcga_brca", "tcga_luad", "tcga_lusc")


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
            y, site = d["y"], np.asarray(d["site"])
            counts = np.bincount(y, minlength=2)
            minor = int(np.argmin(counts))
            s_min = pd.Series(site[y == minor]).value_counts()
            s_maj = pd.Series(site[y != minor]).value_counts()
            both = len(set(s_min.index) & set(s_maj.index))
            rows.append(dict(
                cohort=coh, task=task,
                n=len(y), n_minority=int(counts[minor]), n_majority=int(counts[1 - minor]),
                sites_minority=len(s_min), sites_majority=len(s_maj), sites_both=both,
                top_site_minority=int(s_min.iloc[0]),
                top_site_minority_share=round(float(s_min.iloc[0] / s_min.sum()), 4),
                top3_minority_share=round(float(s_min.iloc[:3].sum() / s_min.sum()), 4),
                top_site_majority_share=round(float(s_maj.iloc[0] / s_maj.sum()), 4)))
    df = pd.DataFrame(rows)
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    for r in df[df.cohort == "tcga_brca"].itertuples():
        print(f"  {r.cohort} {r.task}: minority {r.n_minority} over {r.sites_minority} sites, "
              f"largest {r.top_site_minority} ({100*r.top_site_minority_share:.1f}%), "
              f"top three {100*r.top3_minority_share:.1f}%; majority over {r.sites_majority} sites, "
              f"largest {100*r.top_site_majority_share:.1f}%; {r.sites_both} sites carry both")
    print(f"written: {out}")
    return df


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: site_composition.py <task-matrices-dir> [out.csv]")
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else OUT)
