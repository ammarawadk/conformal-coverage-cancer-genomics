#!/usr/bin/env python3
"""Build the stage task: primary tumour samples, late (III/IV) vs early (I/II) stage."""
import json, os, sys, urllib.request
import numpy as np

API = "https://api.gdc.cancer.gov"
LATE = ("Stage III", "Stage IV")
EARLY = ("Stage I", "Stage II")
DROP = ("Stage 0", "Stage X")

def post(ep, payload):
    req = urllib.request.Request(f"{API}/{ep}", data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())

def stage_map(project):
    filt = {"op": "in", "content": {"field": "project.project_id", "value": [project]}}
    out, frm = [], 0
    while True:
        r = post("cases", {"filters": filt, "fields": "submitter_id,diagnoses.ajcc_pathologic_stage",
                           "format": "JSON", "size": 500, "from": frm})
        h = r["data"]["hits"]; out += h; frm += len(h)
        if frm >= r["data"]["pagination"]["total"]:
            break
    m = {}
    for c in out:
        st = ((c.get("diagnoses") or [{}])[0]).get("ajcc_pathologic_stage")
        if not st or st.startswith(DROP):
            continue
        if st.startswith(LATE):
            m[c["submitter_id"]] = 0          # minority: late stage
        elif st.startswith(EARLY):
            m[c["submitter_id"]] = 1          # majority: early stage
    return m

def main(slug, project, data_dir):
    d = np.load(os.path.join(data_dir, f"{slug}_features.npz"), allow_pickle=True)
    X, site, samples = d["X"], d["site"], d["samples"]
    # sample barcode TCGA-XX-YYYY-01A -> case barcode TCGA-XX-YYYY; keep primary tumours only
    case = np.array(["-".join(s.split("-")[:3]) for s in samples])
    stype = np.array([s.split("-")[3] if len(s.split("-")) > 3 else "" for s in samples])
    primary = np.array([t.startswith("01") for t in stype])
    sm = stage_map(project)
    has = np.array([c in sm for c in case])
    keep = primary & has
    # one sample per case
    seen, sel = set(), []
    for i in np.where(keep)[0]:
        if case[i] in seen:
            continue
        seen.add(case[i]); sel.append(i)
    sel = np.array(sel)
    y = np.array([sm[c] for c in case[sel]], dtype=np.int64)
    out = os.path.join(data_dir, f"{slug}_stage.npz")
    np.savez_compressed(out, X=X[sel], y=y, site=site[sel], samples=samples[sel])
    u, c = np.unique(y, return_counts=True)
    su, sc = np.unique(site[sel], return_counts=True)
    print(f"{slug} stage: X {X[sel].shape} | late(0)={c[0]} early(1)={c[1]} "
          f"| IR {c[1]/c[0]:.1f} | sites {len(su)} (>=20: {(sc>=20).sum()}, largest {sc.max()})",
          flush=True)

if __name__ == "__main__":
    data_dir = sys.argv[1]
    for pair in sys.argv[2:]:
        slug, project = pair.split("=")
        main(slug, project, data_dir)
