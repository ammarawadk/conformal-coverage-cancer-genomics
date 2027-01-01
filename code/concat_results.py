"""Concatenate the per-cohort CSVs that cohort_audit.py writes into one table.

    python concat_results.py ../results/tp53_audit tcga_luad tcga_lusc tcga_brca

writes ../results/tp53_audit_all.csv from ../results/tp53_audit.<cohort>.csv
"""
import sys, os, csv

def main(stem, cohorts):
    rows, header = [], None
    for c in cohorts:
        path = f"{stem}.{c}.csv"
        if not os.path.exists(path):
            print(f"missing: {path}", flush=True)
            return 1
        with open(path, newline="") as f:
            r = csv.DictReader(f)
            if header is None:
                header = r.fieldnames
            rows.extend(r)
    out = f"{stem}_all.csv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header)
        w.writeheader(); w.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows)", flush=True)
    return 0

if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit("usage: concat_results.py <stem> <cohort> [cohort ...]\n"
                 "  e.g. concat_results.py ../results/cohorts/tp53_audit "
                 "tcga_luad tcga_lusc tcga_brca")
    sys.exit(main(sys.argv[1], sys.argv[2:]))
