"""Stage 10: null calibration for the frozen 2-gene readout and
composition-adjusted association of NFIC / SLC39A8.
Outputs -> results/hardening/
"""
import os, json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
from scipy import stats
import statsmodels.api as sm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "hardening")
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261212)

expr = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
meta = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
val_ra = pd.read_csv(os.path.join(RES, "stage1/val_ra_gse77298_expr.csv.gz"), index_col=0)
meta_ra = pd.read_csv(os.path.join(RES, "stage1/val_ra_gse77298_meta.csv")).set_index("GSM")
val_oa = pd.read_csv(os.path.join(RES, "stage1/val_oa_gse82107_expr.csv.gz"), index_col=0)
meta_oa = pd.read_csv(os.path.join(RES, "stage1/val_oa_gse82107_meta.csv")).set_index("GSM")
val_cart = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_expr.csv.gz"), index_col=0)
meta_cart = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_meta.csv")).set_index("GSM")

P2 = ["NFIC", "SLC39A8"]
disc = meta[meta["group"].isin(["Normal", "RA"])].index
y_tr = (meta.loc[disc, "group"] == "RA").astype(int).values

def fit_eval(genes, train_idx=disc, y=y_tr):
    Xtr = StandardScaler().fit_transform(expr.loc[genes, train_idx].T.values)
    clf = LogisticRegression(C=0.1, random_state=42).fit(Xtr, y)
    out = {}
    for nm, edf, mdf, clbl in EVAL:
        y_te = (mdf.loc[edf.columns, "group"] == clbl).astype(int).values
        Xte = StandardScaler().fit_transform(edf.loc[genes].T.values)
        out[nm] = roc_auc_score(y_te, clf.predict_proba(Xte)[:, 1])
    return out

oa_idx = meta[meta["group"].isin(["Normal", "OA"])].index
EVAL = [
    ("GSE89408_OA_internal", expr.loc[:, oa_idx], meta.loc[oa_idx], "OA"),
    ("GSE77298_RA", val_ra, meta_ra, "RA"),
    ("GSE82107_KOA", val_oa, meta_oa, "OA"),
    ("GSE114007_cartilage", val_cart, meta_cart, "OA"),
]
obs = fit_eval(P2)
print("observed AUC", {k: round(v, 3) for k, v in obs.items()})

# ---------- null 1: random 2-gene pairs ----------
common = set(expr.index) & set(val_ra.index) & set(val_oa.index) & set(val_cart.index)
common = sorted(common)
print("common genes", len(common))
N_RAND = 500
rand_auc = {k: [] for k, *_ in EVAL}
for _ in range(N_RAND):
    g = list(RNG.choice(common, 2, replace=False))
    try:
        r = fit_eval(g)
    except Exception:
        continue
    for k in rand_auc:
        rand_auc[k].append(r[k])
rand_summary = {}
for k, v in rand_auc.items():
    v = np.array(v)
    p = (np.sum(v >= obs[k]) + 1) / (len(v) + 1)
    rand_summary[k] = dict(n=len(v), mean=float(v.mean()), sd=float(v.std()),
                           q95=float(np.quantile(v, 0.95)), obs=float(obs[k]), p_emp=float(p))
print("random-pair null", json.dumps(rand_summary, indent=1))

# ---------- null 2: label permutation ----------
N_PERM = 200
perm_auc = {k: [] for k, *_ in EVAL}
for _ in range(N_PERM):
    yp = RNG.permutation(y_tr)
    Xtr = StandardScaler().fit_transform(expr.loc[P2, disc].T.values)
    clf = LogisticRegression(C=0.1, random_state=42).fit(Xtr, yp)
    for nm, edf, mdf, clbl in EVAL:
        y_te = (mdf.loc[edf.columns, "group"] == clbl).astype(int).values
        Xte = StandardScaler().fit_transform(edf.loc[P2].T.values)
        perm_auc[nm].append(roc_auc_score(y_te, clf.predict_proba(Xte)[:, 1]))
perm_summary = {}
for k, v in perm_auc.items():
    v = np.array(v)
    p = (np.sum(v >= obs[k]) + 1) / (len(v) + 1)
    perm_summary[k] = dict(n=len(v), mean=float(v.mean()), sd=float(v.std()), obs=float(obs[k]), p_emp=float(p))
print("label-permutation null", json.dumps(perm_summary, indent=1))

json.dump(dict(observed=obs, random_pair=rand_summary, label_perm=perm_summary,
               n_random=N_RAND, n_perm=N_PERM),
          open(os.path.join(OUT, "null_calibration.json"), "w"), indent=1)
np.save(os.path.join(OUT, "rand_pair_auc.npy"), {k: np.array(v) for k, v in rand_auc.items()}, allow_pickle=True)
