#!/usr/bin/env python3
"""Clean tumour-versus-normal task: primary tumour (01) against solid normal (11), one per case.

Nearly every normal sample in these cohorts comes from a patient who also contributes a tumour, so
keeping both would place the same patient on both sides of a split. The normal is kept, because it is
the scarce class, and that patient's tumour is dropped.
"""
import os, sys
import numpy as np

def main(slug, data_dir):
    d = np.load(os.path.join(data_dir, f"{slug}_features.npz"), allow_pickle=True)
    X, site, samples = d["X"], d["site"], d["samples"]
    case = np.array(["-".join(s.split("-")[:3]) for s in samples])
    code = np.array([s.split("-")[3][:2] for s in samples])
    keep = np.isin(code, ["01", "11"])
    y = np.where(code == "11", 0, 1)              # 0 = normal, the minority

    chosen, seen = [], set()
    for lab in (0, 1):                            # normals first: a paired case keeps its normal
        for i in np.where(keep & (y == lab))[0]:
            if case[i] in seen:
                continue
            seen.add(case[i]); chosen.append(i)
    sel = np.sort(np.array(chosen))
    out = os.path.join(data_dir, f"{slug}_tnorm.npz")
    np.savez_compressed(out, X=X[sel], y=y[sel], site=site[sel], samples=samples[sel])
    c = np.bincount(y[sel], minlength=2)
    print(f"{slug} tumour/normal: X {X[sel].shape} | normal={c[0]} tumour={c[1]} "
          f"| IR {c[1]/c[0]:.1f} | cases {len(set(case[sel]))} (one each)", flush=True)

if __name__ == "__main__":
    for slug in sys.argv[2:]:
        main(slug, sys.argv[1])
