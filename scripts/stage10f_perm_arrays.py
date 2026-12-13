"""Persist label-permutation AUC arrays for Figure S12."""
import os
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results"); HARD = os.path.join(RES, "hardening")
expr = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
meta = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
val_ra = pd.read_csv(os.path.join(RES, "stage1/val_ra_gse77298_expr.csv.gz"), index_col=0)
meta_ra = pd.read_csv(os.path.join(RES, "stage1/val_ra_gse77298_meta.csv")).set_index("GSM")
val_oa = pd.read_csv(os.path.join(RES, "stage1/val_oa_gse82107_expr.csv.gz"), index_col=0)
meta_oa = pd.read_csv(os.path.join(RES, "stage1/val_oa_gse82107_meta.csv")).set_index("GSM")
val_cart = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_expr.csv.gz"), index_col=0)
meta_cart = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_meta.csv")).set_index("GSM")
P2 = ["NFIC", "SLC39A8"]
disc = meta[meta.group.isin(["Normal", "RA"])].index
y = (meta.loc[disc, "group"] == "RA").astype(int).values
oa = meta[meta.group.isin(["Normal", "OA"])].index
EVAL = [("GSE89408_OA_internal", expr.loc[:, oa], meta.loc[oa], "OA"),
        ("GSE77298_RA", val_ra, meta_ra, "RA"),
        ("GSE82107_KOA", val_oa, meta_oa, "OA"),
        ("GSE114007_cartilage", val_cart, meta_cart, "OA")]
rng = np.random.default_rng(20261212)
Xtr = StandardScaler().fit_transform(expr.loc[P2, disc].T.values)
store = {k: [] for k, *_ in EVAL}
for _ in range(200):
    yp = rng.permutation(y)
    clf = LogisticRegression(C=0.1, random_state=42).fit(Xtr, yp)
    for nm, edf, mdf, clbl in EVAL:
        yt = (mdf.loc[edf.columns, "group"] == clbl).astype(int).values
        Xte = StandardScaler().fit_transform(edf.loc[P2].T.values)
        store[nm].append(roc_auc_score(yt, clf.predict_proba(Xte)[:, 1]))
np.save(os.path.join(HARD, "label_perm_auc.npy"), {k: np.array(v) for k, v in store.items()}, allow_pickle=True)
print({k: (round(float(np.mean(v)), 3), round(float(np.std(v)), 3)) for k, v in store.items()})
