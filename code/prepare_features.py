#!/usr/bin/env python3
"""Turn the three raw count matrices into compact feature arrays for the audit.

counts -> log2(CPM+1) -> unsupervised top-K variable genes (labels never used) -> .npz
Each .npz holds X (float32, samples x K), y (tumour=1), site (tissue source site), sample ids.
"""
import gzip, os, sys
import numpy as np

K = 5000

def load_counts(path):
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        samples = header[1:]
        genes, rows = [], []
        for line in f:
            p = line.rstrip("\n").split("\t")
            genes.append(p[0])
            rows.append(p[1:])
    X = np.asarray(rows, dtype=np.float64).T          # samples x genes
    return samples, np.asarray(genes), X

ALIASES = {"sample": ("sample", "sample_barcode"),
           "site": ("site", "tissue_source_site"),
           "tumour": ("tumour", "label_tumor"),
           "sample_type": ("sample_type",)}

def load_meta(path):
    """Read a cohort's sample table under either of the two column namings used here."""
    meta = {}
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        i = {}
        for key, names in ALIASES.items():
            hit = next((n for n in names if n in head), None)
            if hit is None:
                raise ValueError(f"{path}: no column for {key} among {head}")
            i[key] = head.index(hit)
        for line in f:
            p = line.rstrip("\n").split("\t")
            meta[p[i["sample"]]] = (p[i["site"]], int(p[i["tumour"]]), p[i["sample_type"]])
    return meta

def main(slug, data_dir):
    samples, genes, counts = load_counts(os.path.join(data_dir, f"{slug}_counts.tsv.gz"))
    meta = load_meta(os.path.join(data_dir, f"{slug}_samples.tsv"))
    keep = [i for i, s in enumerate(samples) if s in meta]
    samples = [samples[i] for i in keep]
    counts = counts[keep]

    lib = counts.sum(axis=1, keepdims=True)
    X = np.log2(counts / np.maximum(lib, 1) * 1e6 + 1.0)

    v = X.var(axis=0)
    idx = np.argsort(v)[::-1][:K]                      # unsupervised: labels are not read here
    idx.sort()
    X = X[:, idx].astype(np.float32)

    y = np.array([meta[s][1] for s in samples], dtype=np.int64)
    site = np.array([meta[s][0] for s in samples])
    out = os.path.join(data_dir, f"{slug}_features.npz")
    np.savez_compressed(out, X=X, y=y, site=site,
                        samples=np.array(samples), genes=genes[idx])
    u, c = np.unique(y, return_counts=True)
    su, sc = np.unique(site, return_counts=True)
    print(f"{slug}: X {X.shape} | labels {dict(zip(u.tolist(), c.tolist()))} "
          f"| IR {c.max()/c.min():.1f} | sites {len(su)} "
          f"(>=20 samples: {(sc>=20).sum()}, largest {sc.max()}) -> {os.path.basename(out)}",
          flush=True)

if __name__ == "__main__":
    data_dir = sys.argv[1]
    for slug in sys.argv[2:]:
        main(slug, data_dir)
