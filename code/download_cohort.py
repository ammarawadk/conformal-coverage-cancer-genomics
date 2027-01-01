#!/usr/bin/env python3
"""Download STAR-Counts for one TCGA project from the GDC API and assemble a counts matrix.

Usage:  python download_cohort.py TCGA-BRCA /path/to/data
Resumable: a file already present and larger than the size guard is not fetched again.
"""
import gzip, io, json, os, sys, time, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor

API = "https://api.gdc.cancer.gov"
SIZE_GUARD = 100_000          # a valid STAR-Counts gzip is far larger than this
BATCH_WORKERS = 8

def post(endpoint, payload):
    req = urllib.request.Request(f"{API}/{endpoint}",
                                 data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())

def list_files(project):
    filters = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": [project]}},
        {"op": "in", "content": {"field": "data_category", "value": ["Transcriptome Profiling"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
        {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
        {"op": "in", "content": {"field": "access", "value": ["open"]}},
    ]}
    fields = ",".join(["file_id", "file_name", "file_size",
                       "cases.submitter_id", "cases.samples.submitter_id",
                       "cases.samples.sample_type"])
    out, frm = [], 0
    while True:
        r = post("files", {"filters": filters, "fields": fields,
                           "format": "JSON", "size": 500, "from": frm})
        hits = r["data"]["hits"]
        out += hits
        frm += len(hits)
        if frm >= r["data"]["pagination"]["total"]:
            return out

def fetch(uuid, path, tries=4):
    if os.path.exists(path) and os.path.getsize(path) > SIZE_GUARD:
        return True
    for t in range(tries):
        try:
            with urllib.request.urlopen(f"{API}/data/{uuid}", timeout=300) as r:
                blob = r.read()
            if len(blob) > SIZE_GUARD:
                with open(path, "wb") as f:
                    f.write(blob)
                return True
        except Exception:
            pass
        time.sleep(2 * (t + 1))
    return False

def read_counts(path, column="unstranded"):
    """Return (gene_ids, values) from one STAR-Counts file, skipping the N_* summary rows."""
    with open(path, "rb") as probe:          # the API serves plain TSV despite the .gz name
        gzipped = probe.read(2) == b"\x1f\x8b"
    op = gzip.open if gzipped else open
    with op(path, "rt") as f:
        head = None
        genes, vals = [], []
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if head is None:
                head = parts
                col = head.index(column)
                continue
            if parts[0].startswith("N_"):
                continue
            genes.append(parts[0])
            vals.append(parts[col])
    return genes, vals

def main(project, outdir):
    os.makedirs(outdir, exist_ok=True)
    raw = os.path.join(outdir, project.lower().replace("-", "_") + "_raw")
    os.makedirs(raw, exist_ok=True)
    slug = project.lower().replace("-", "_")

    hits = list_files(project)
    print(f"{project}: {len(hits)} STAR-Counts files", flush=True)

    rows = []
    for h in hits:
        case = h["cases"][0]
        smp = case["samples"][0]
        rows.append({"file_id": h["file_id"], "file_name": h["file_name"],
                     "case": case["submitter_id"], "sample": smp["submitter_id"],
                     "sample_type": smp["sample_type"],
                     "site": case["submitter_id"].split("-")[1]})
    with open(os.path.join(outdir, f"{slug}_samples.tsv"), "w") as f:
        f.write("file_id\tfile_name\tcase\tsample\tsample_type\tsite\ttumour\n")
        for r in rows:
            tum = 0 if "Normal" in r["sample_type"] else 1
            f.write("\t".join([r["file_id"], r["file_name"], r["case"], r["sample"],
                               r["sample_type"], r["site"], str(tum)]) + "\n")

    todo = [(r["file_id"], os.path.join(raw, r["file_id"] + ".tsv.gz")) for r in rows]
    done = 0
    with ThreadPoolExecutor(BATCH_WORKERS) as ex:
        for ok in ex.map(lambda a: fetch(*a), todo):
            done += ok
    print(f"{project}: {done}/{len(todo)} downloaded", flush=True)
    missing = [u for u, p in todo if not (os.path.exists(p) and os.path.getsize(p) > SIZE_GUARD)]
    if missing:
        print(f"{project}: {len(missing)} still missing; rerun to resume", flush=True)
        return 1

    ref_genes, cols, names = None, [], []
    bad = 0
    for r in rows:
        g, v = read_counts(os.path.join(raw, r["file_id"] + ".tsv.gz"))
        if ref_genes is None:
            ref_genes = g
        elif g != ref_genes:
            bad += 1
            continue
        cols.append(v)
        names.append(r["sample"])
    print(f"{project}: matrix {len(ref_genes)} genes x {len(cols)} samples "
          f"({bad} gene-order mismatches)", flush=True)

    out = os.path.join(outdir, f"{slug}_counts.tsv.gz")
    with gzip.open(out, "wt") as f:
        f.write("gene_id\t" + "\t".join(names) + "\n")
        for i, gid in enumerate(ref_genes):
            f.write(gid + "\t" + "\t".join(c[i] for c in cols) + "\n")
    print(f"{project}: wrote {out}", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
