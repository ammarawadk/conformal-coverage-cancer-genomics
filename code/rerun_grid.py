"""Rerun the principal grid under the corrected prediction-set rule.

Writes to results_rerun/ and touches nothing under results/, so the published
tables stay beside the new ones for comparison. One process per (task, cohort);
three at a time, because the random forest already uses every core.

    python code/rerun_grid.py <task-matrices-dir> [workers]
"""

import pathlib, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
OUT = REPO / "results_rerun"
TASKS = ("stage", "tp53", "tnorm")
COHORTS = ("tcga_brca", "tcga_luad", "tcga_lusc")
IRS = "1,2,3,5,10,20"
SPLITS = "random,site"
MODELS = "LR,RF"
REGIMES = "A,Am,B,C,D"
SEEDS = 30


def job(args):
    task, coh, data_dir = args
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / f"{task}_audit.csv"
    log = OUT / f"{task}.{coh}.log"
    t0 = time.time()
    with open(log, "w") as f:
        r = subprocess.run([sys.executable, str(HERE / "cohort_audit.py"), data_dir,
                            str(stem), coh, IRS, SPLITS, MODELS, str(SEEDS), task, REGIMES],
                           stdout=f, stderr=subprocess.STDOUT)
    return task, coh, r.returncode, time.time() - t0


def main(data_dir, workers=3):
    jobs = [(t, c, data_dir) for t in TASKS for c in COHORTS]
    print(f"{len(jobs)} jobs, {workers} at a time", flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for task, coh, rc, el in ex.map(job, jobs):
            done += 1
            print(f"  [{done}/{len(jobs)}] {task:6s} {coh:10s} rc={rc}  {el/60:.1f} min", flush=True)
    print("done; per-cohort CSVs are in", OUT, flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: rerun_grid.py <task-matrices-dir> [workers]")
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3)
