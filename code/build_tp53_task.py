#!/usr/bin/env python3
"""Build the TP53 task: primary tumours with open mutation data, non-silent TP53 mutation vs wild type.

TP53 itself is dropped from the features, because truncating mutations lower TP53 mRNA through
nonsense-mediated decay, which would make part of the label readable directly off one gene.
"""
import json, os, sys, urllib.request
import numpy as np

API = "https://api.gdc.cancer.gov"
NONSILENT = {"missense_variant", "stop_gained", "stop_lost", "start_lost",
             "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
             "inframe_insertion", "inframe_deletion", "protein_altering_variant"}
TP53_ENSEMBL = "ENSG00000141510"

def post(ep, payload):
    req = urllib.request.Request(f"{API}/{ep}", data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.loads(r.read())

def paged(ep, payload, size=500):
    out, frm = [], 0
    while True:
        p = dict(payload, size=size, **{"from": frm})
        r = post(ep, p)
        h = r["data"]["hits"]; out += h; frm += len(h)
        if frm >= r["data"]["pagination"]["total"] or not h:
            return out

def sequenced_cases(project):
    f = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": [project]}},
        {"op": "in", "content": {"field": "data_category", "value": ["Simple Nucleotide Variation"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Masked Somatic Mutation"]}},
        {"op": "in", "content": {"field": "access", "value": ["open"]}}]}
    hits = paged("files", {"filters": f, "fields": "cases.submitter_id", "format": "JSON"})
    return {c["submitter_id"] for h in hits for c in h.get("cases", [])}

def tp53_mutants(project):
    f = {"op": "and", "content": [
        {"op": "in", "content": {"field": "case.project.project_id", "value": [project]}},
        {"op": "in", "content": {"field": "ssm.consequence.transcript.gene.symbol", "value": ["TP53"]}}]}
    hits = paged("ssm_occurrences", {"filters": f, "format": "JSON",
        "fields": "case.submitter_id,ssm.consequence.transcript.consequence_type"})
    mut = set()
    for h in hits:
        cons = {t["transcript"]["consequence_type"]
                for t in (h.get("ssm", {}).get("consequence") or [])}
        if cons & NONSILENT:
            mut.add(h["case"]["submitter_id"])
    return mut

def main(slug, project, data_dir):
    d = np.load(os.path.join(data_dir, f"{slug}_features.npz"), allow_pickle=True)
    X, site, samples, genes = d["X"], d["site"], d["samples"], d["genes"]
    case = np.array(["-".join(s.split("-")[:3]) for s in samples])
    stype = np.array([s.split("-")[3] if len(s.split("-")) > 3 else "" for s in samples])
    primary = np.array([t.startswith("01") for t in stype])

    seq = sequenced_cases(project)
    mut = tp53_mutants(project)
    has = np.array([c in seq for c in case])
    keep = primary & has
    seen, sel = set(), []
    for i in np.where(keep)[0]:
        if case[i] in seen:
            continue
        seen.add(case[i]); sel.append(i)
    sel = np.array(sel)

    drop = np.array([g.split(".")[0] == TP53_ENSEMBL for g in genes])
    Xs = X[sel][:, ~drop]
    y = np.array([0 if c in mut else 1 for c in case[sel]], dtype=np.int64)  # 0 = mutant
    out = os.path.join(data_dir, f"{slug}_tp53.npz")
    np.savez_compressed(out, X=Xs, y=y, site=site[sel], samples=samples[sel],
                        genes=genes[~drop])
    u, c = np.unique(y, return_counts=True)
    print(f"{slug} TP53: X {Xs.shape} | mutant={int((y==0).sum())} wild={int((y==1).sum())} "
          f"| mutant rate {(y==0).mean():.1%} | IR {max(c)/min(c):.1f} "
          f"| TP53 gene dropped: {int(drop.sum())}", flush=True)

if __name__ == "__main__":
    data_dir = sys.argv[1]
    for pair in sys.argv[2:]:
        slug, project = pair.split("=")
        main(slug, project, data_dir)
