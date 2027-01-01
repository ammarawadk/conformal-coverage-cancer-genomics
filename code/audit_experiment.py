
"""
Audit of Ding et al. (2026) ESCP: does the released calibration scheme hold its coverage?

Regime A  (as released, RFSCP/XGBSCP/SVMSCP.py):
    train/test split -> SMOTE on the whole training part -> shuffle -> half train, half calibration
    The calibration set therefore contains synthetic minority points.

Regime Am (same as A, but the calibration set is truncated to the size regime B would have,
    so that any difference is leakage and not calibration-set size).

Regime B  (corrected):
    train/test split -> split the real training part into half train, half calibration
    -> SMOTE on the training half only. Calibration stays real.

Everything else identical: same scaler, same models and hyper-parameters, same alpha,
same nonconformity score s = 1 - p_hat(y), same quantile k = ceil((1-alpha)(n+1)).

Deviation from upstream: the released loader takes column 0 as the label
(X = df.iloc[:,1:], y = df.iloc[:,0]). In IM101, IM103 and IM104 the 'y' column is the
LAST column, so that loader would use a gene as the label. We read the 'y' column
wherever it sits.
"""
import numpy as np, pandas as pd, warnings, sys, time
import pathlib
warnings.filterwarnings("ignore")
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from imblearn.over_sampling import SMOTE
from xgboost import XGBClassifier

ALPHA = 0.05
HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
DATA = None          # set from the command line; see __main__ below
NAME2ID = {"lung_genedata_var_SIS.csv":"IM101","complete_dataframe_SIS_Selected.csv":"IM102",
"miRNA_filtered_gene_data_SIS.csv":"IM103","data_3_filtered_gene_data_SIS.csv":"IM104",
"COUNT_SIS_selected_features.csv":"IM105","KIRC_luad_filtered_gene_data_SIS.csv":"IM106",
"icgc_filtered_gene_data_SIS.csv":"IM107","PRAD_LUAD_filtered_gene_data_SIS.csv":"IM108"}

def load(fn):
    df = pd.read_csv(f"{DATA}/{fn}")
    df.columns = [str(c).replace("\ufeff","") for c in df.columns]
    ycol = [c for c in df.columns if c.strip().lower() == "y"][0]
    y = df[ycol].astype(int).values
    X = df.drop(columns=[ycol]).astype(float).values
    return X, y

def make_model(name, seed):
    if name == "RF":
        return RandomForestClassifier(n_estimators=100, random_state=seed, class_weight="balanced")
    if name == "XGB":
        return XGBClassifier(n_estimators=100, max_depth=6, random_state=seed,
                             eval_metric="logloss", verbosity=0)
    return SVC(C=1.0, kernel="rbf", probability=True, random_state=seed)

def split(X, y, regime, seed):
    Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.2, stratify=y, random_state=seed)
    rng = np.random.RandomState(seed)
    if regime in ("A", "Am"):                           # released: balance, then carve calibration
        Xr, yr = SMOTE(random_state=seed).fit_resample(Xtr, ytr)
        idx = rng.permutation(len(Xr)); h = len(Xr)//2
        Xc, yc = Xr[idx[h:]], yr[idx[h:]]
        if regime == "Am":                              # same leakage, calibration size matched to B
            nb = len(Xtr) - len(Xtr)//2
            Xc, yc = Xc[:nb], yc[:nb]
        return Xr[idx[:h]], yr[idx[:h]], Xc, yc, Xte, yte
    idx = rng.permutation(len(Xtr)); h = len(Xtr)//2    # corrected: carve calibration from real data
    Xp, yp, Xc, yc = Xtr[idx[:h]], ytr[idx[:h]], Xtr[idx[h:]], ytr[idx[h:]]
    Xp, yp = SMOTE(random_state=seed).fit_resample(Xp, yp)
    return Xp, yp, Xc, yc, Xte, yte

def one_run(X, y, model_name, regime, seed):
    Xp, yp, Xc, yc, Xte, yte = split(X, y, regime, seed)
    sc = StandardScaler().fit(Xp)
    Xp, Xc, Xte = sc.transform(Xp), sc.transform(Xc), sc.transform(Xte)
    m = make_model(model_name, seed).fit(Xp, yp)
    s_cal = 1 - m.predict_proba(Xc)[np.arange(len(yc)), yc]
    n = len(s_cal); k = min(int(np.ceil((1-ALPHA)*(n+1))), n)
    q = np.sort(s_cal)[k-1]
    P = m.predict_proba(Xte)
    S = P >= (1 - q)                                    # prediction sets
    hit = S[np.arange(len(yte)), yte]
    size = S.sum(1)
    out = dict(model=model_name, regime=regime, seed=seed, n_cal=n, q_hat=float(q),
               coverage=float(hit.mean()), empty=float((size==0).mean()),
               singleton=float((size==1).mean()), both=float((size==2).mean()),
               set_size=float(size.mean()))
    for c in (0, 1):
        msk = yte == c
        out[f"cov_c{c}"] = float(hit[msk].mean()) if msk.any() else np.nan
        out[f"n_test_c{c}"] = int(msk.sum())
    return out

def main(data_dir, seeds=50, out=None):
    global DATA
    DATA = str(data_dir)
    out = pathlib.Path(out) if out else REPO / "results" / "benchmark" / "audit_runs.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = []; t0 = time.time()
    for fn, iid in NAME2ID.items():
        X, y = load(fn)
        for mdl in ("RF", "XGB", "SVM"):
            for regime in ("A", "Am", "B"):
                for s in range(seeds):
                    r = one_run(X, y, mdl, regime, s); r["dataset"] = iid; rows.append(r)
            print(f"  {iid} {mdl} done  {time.time()-t0:.0f}s", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    print("written", out, df.shape, f"{time.time()-t0:.0f}s")
    return df

if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: audit_experiment.py <ding2026-datasets-dir> [seeds] [out.csv]")
    main(sys.argv[1],
         seeds=int(sys.argv[2]) if len(sys.argv) > 2 else 50,
         out=sys.argv[3] if len(sys.argv) > 3 else None)
