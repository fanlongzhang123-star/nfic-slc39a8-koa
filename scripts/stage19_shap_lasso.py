
import os, sys, json
import numpy as np
import pandas as pd
import sklearn
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
S1 = os.path.join(RES, "stage1"); S2 = os.path.join(RES, "stage2"); S3 = os.path.join(RES, "stage3")

print("sklearn", sklearn.__version__)
expr = pd.read_csv(os.path.join(S1, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta = pd.read_csv(os.path.join(S1, "discovery_gse89408_meta.csv")).set_index("GSM")
sub = pd.read_csv(os.path.join(S2, "GSE89408_oa_subtypes.csv")).set_index("GSM")
cand = pd.read_csv(os.path.join(S3, "candidate_set_1.csv"), index_col=0)
ml = pd.read_csv(os.path.join(S3, "stage3_ml_feature_selection.csv")).set_index("gene")
genes = cand.index.tolist()

groups = meta["group"].copy()
for gsm, r in sub.iterrows():
    if gsm in groups.index:
        groups.loc[gsm] = "RA_like_Active" if r["KOA_Subtype"] == "High_Inflam_RA_like_KOA" else "Low_OA"
samples = groups[groups.isin(["Normal", "RA", "RA_like_Active"])].index
y = (groups.loc[samples] != "Normal").astype(int).values
X = expr.loc[genes, samples].T.values.astype(float)
print("X", X.shape, "pos", y.sum(), "neg", (1 - y).sum())

cv = StratifiedKFold(n_splits=10, shuffle=True, random_state=42)
best_c, best_auc = 1.0, -1.0
for c in np.logspace(-2.0, 1.5, 12):
    pipe = Pipeline([("scaler", StandardScaler()),
                     ("clf", LogisticRegression(C=c, l1_ratio=1.0, solver="saga",
                                                max_iter=3000, random_state=42))])
    auc = cross_val_score(pipe, X, y, cv=cv, scoring="roc_auc", n_jobs=-1).mean()
    if auc > best_auc:
        best_auc, best_c = auc, c
print("best C", best_c, "cv auc", round(best_auc, 4))

pipe = Pipeline([("scaler", StandardScaler()),
                 ("clf", LogisticRegression(C=best_c, l1_ratio=1.0, solver="saga",
                                            max_iter=3000, random_state=42))]).fit(X, y)
coef = pipe.named_steps["clf"].coef_.ravel()
Z = pipe.named_steps["scaler"].transform(X)

# verification against the coefficients stored by the manuscript pipeline
stored = ml.loc[genes, "LASSO_abs_coef"].values
print("coef corr with stored:", round(float(np.corrcoef(np.abs(coef), stored)[0, 1]), 5))
print("max abs diff:", float(np.max(np.abs(np.abs(coef) - stored))))
print("nonzero:", int((np.abs(coef) > 1e-8).sum()), "stored nonzero:", int((stored > 1e-8).sum()))

# exact Shapley decomposition for a linear model: phi_ij = beta_j (z_ij - E[z_j])
phi = (Z - Z.mean(axis=0)) * coef
shap_df = pd.DataFrame(phi, index=samples, columns=genes)
shap_df.to_csv(os.path.join(S3, "stage3_shap_lasso_ra_vs_normal.csv"))
pd.DataFrame({"gene": genes, "coef": coef, "mean_abs_shap": np.abs(phi).mean(axis=0),
              "feature_mean": Z.mean(axis=0)}).to_csv(
    os.path.join(S3, "stage3_shap_summary.csv"), index=False)
print("saved", shap_df.shape)
print(pd.DataFrame({"gene": genes, "mean_abs_shap": np.abs(phi).mean(axis=0)})
      .sort_values("mean_abs_shap", ascending=False).head(10).to_string(index=False))
