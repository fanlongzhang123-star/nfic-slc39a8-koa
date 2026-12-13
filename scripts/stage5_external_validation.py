import os
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from stage1_preprocess import combat_batch_correct

S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"
S3_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage3"
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage5"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
os.makedirs(OUT_DIR, exist_ok=True)


# Load Candidate genes
ml_df = pd.read_csv(os.path.join(S3_DIR, "stage3_ml_feature_selection.csv"), index_col=0)
cand_df = pd.read_csv(os.path.join(S3_DIR, "candidate_set_1.csv"), index_col=0)
tf_df = pd.read_csv(os.path.join(S3_DIR, "stage3_master_tf_regulons.csv"))
core_hub = ml_df[(ml_df["RRA_PValue"] < 0.05) | (ml_df["Selected_Count"] >= 3)].index.tolist()
top_tfs = tf_df[tf_df["Concordant_Master_TF"]].head(10)["TF"].tolist()
eval_genes = list(dict.fromkeys(core_hub + top_tfs + ["S100A8", "TLR4", "CD14", "SPP1", "CD44", "ITGB1", "MMP1", "IL18"]))

# Load Discovery GSE89408 for frozen direction & multi-gene model training
expr_disc = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta_disc = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_meta.csv")).set_index("GSM")

# Load Independent Validation Cohorts
val_ra = pd.read_csv(os.path.join(S1_DIR, "val_ra_gse77298_expr.csv.gz"), index_col=0)
meta_ra = pd.read_csv(os.path.join(S1_DIR, "val_ra_gse77298_meta.csv")).set_index("GSM")

val_oa = pd.read_csv(os.path.join(S1_DIR, "val_oa_gse82107_expr.csv.gz"), index_col=0)
meta_oa = pd.read_csv(os.path.join(S1_DIR, "val_oa_gse82107_meta.csv")).set_index("GSM")

val_cart_raw = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_expr.csv.gz"), index_col=0)
meta_cart = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_meta.csv")).set_index("GSM")
# Strictly unsupervised ComBat (no group labels) for GSE114007 platform adjustment
val_cart = combat_batch_correct(val_cart_raw, batch=meta_cart.loc[val_cart_raw.columns, "platform"].values, group=None)

cohorts = {
    "GSE77298_RA_Syn": (val_ra, meta_ra, "RA"),
    "GSE82107_KOA_Syn": (val_oa, meta_oa, "OA"),
    "GSE114007_KOA_Cart": (val_cart, meta_cart, "OA"),
}

# Expected direction from Discovery RA vs Normal (GSE89408)
disc_norm = meta_disc[meta_disc["group"] == "Normal"].index
disc_ra = meta_disc[meta_disc["group"] == "RA"].index

rows = []
for g in eval_genes:
    if g not in expr_disc.index:
        continue
    disc_fc = expr_disc.loc[g, disc_ra].mean() - expr_disc.loc[g, disc_norm].mean()
    sign_exp = 1 if disc_fc >= 0 else -1
    rec = {"Gene": g, "Disc_RA_log2FC": disc_fc}
    aucs_dir = []
    for cname, (edf, mdf, case_lbl) in cohorts.items():
        if g not in edf.index:
            rec[f"{cname}_log2FC"] = np.nan
            rec[f"{cname}_AUC"] = np.nan
            rec[f"{cname}_P"] = np.nan
            continue
        y = (mdf.loc[edf.columns, "group"] == case_lbl).astype(int).values
        x = edf.loc[g].values
        fc = x[y == 1].mean() - x[y == 0].mean()
        _, pval = stats.mannwhitneyu(x[y == 1], x[y == 0], alternative="two-sided")
        # Direction-aware AUC: score = sign_exp * x
        auc_dir = roc_auc_score(y, sign_exp * x)
        rec[f"{cname}_log2FC"] = fc
        rec[f"{cname}_AUC"] = auc_dir
        rec[f"{cname}_P"] = pval
        aucs_dir.append(auc_dir)
    rec["Mean_Val_Dir_AUC"] = np.nanmean(aucs_dir) if aucs_dir else np.nan
    rec["Synovium_Val_Mean_AUC"] = np.nanmean([rec["GSE77298_RA_Syn_AUC"], rec["GSE82107_KOA_Syn_AUC"]])
    rows.append(rec)

val_df = pd.DataFrame(rows).sort_values("Synovium_Val_Mean_AUC", ascending=False)
val_df.to_csv(os.path.join(OUT_DIR, "stage5_external_gene_validation.csv"), index=False)
print("=== External Validation (Direction-Aligned AUC across 3 Independent Cohorts) ===")
print(val_df.head(20).round(3).to_string(index=False))

# === Frozen Multi-Gene Diagnostic Model (Trained ONLY on Discovery GSE89408) ===
panel_genes = [g for g in ["S100A9", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "NFIC"] if g in expr_disc.index and g in val_ra.index and g in val_oa.index and g in val_cart.index]
disc_sub_idx = meta_disc[meta_disc["group"].isin(["Normal", "RA"])].index
X_tr = StandardScaler().fit_transform(expr_disc.loc[panel_genes, disc_sub_idx].T.values)
y_tr = (meta_disc.loc[disc_sub_idx, "group"] == "RA").astype(int).values
clf = LogisticRegression(C=0.05, l1_ratio=0.0, random_state=42).fit(X_tr, y_tr)

print(f"\nFrozen 7-Gene Discovery Model ({panel_genes}):")
for g, c in zip(panel_genes, clf.coef_[0]):
    print(f"  {g}: coef={c:.3f}")

# Evaluate on Discovery OA vs Normal + 3 Independent Validation Cohorts
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
dca_data = {}
for cname, (edf, mdf, case_lbl) in cohorts.items():
    X_te = StandardScaler().fit_transform(edf.loc[panel_genes].T.values)
    y_te = (mdf.loc[edf.columns, "group"] == case_lbl).astype(int).values
    prob = clf.predict_proba(X_te)[:, 1]
    auc = roc_auc_score(y_te, prob)
    fpr, tpr, _ = roc_curve(y_te, prob)
    axes[0].plot(fpr, tpr, lw=2.2, label=f"{cname} (AUC = {auc:.3f})")
    print(f"  External {cname} AUC = {auc:.4f}")
    dca_data[cname] = (y_te, prob)

axes[0].plot([0, 1], [0, 1], "k--", lw=1)
axes[0].set_xlabel("False Positive Rate (1 - Specificity)")
axes[0].set_ylabel("True Positive Rate (Sensitivity)")
axes[0].set_title("A. Frozen 7-Gene Signature ROC in External Cohorts", fontweight="bold")
axes[0].legend(loc="lower right", fontsize=9)
axes[0].grid(alpha=0.25)

# Decision Curve Analysis (DCA) on GSE77298 RA & GSE82107 KOA Synovium
pts = np.linspace(0.05, 0.85, 41)
for cname, col in [("GSE77298_RA_Syn", "#1f77b4"), ("GSE82107_KOA_Syn", "#ff7f0e")]:
    y_te, prob = dca_data[cname]
    n = len(y_te)
    prev = y_te.mean()
    nb_model = []
    nb_all = []
    for pt in pts:
        pred = (prob >= pt).astype(int)
        tp = np.sum((pred == 1) & (y_te == 1))
        fp = np.sum((pred == 1) & (y_te == 0))
        nb_model.append(tp / n - (fp / n) * (pt / (1 - pt)))
        nb_all.append(prev - (1 - prev) * (pt / (1 - pt)))
    axes[1].plot(pts, nb_model, lw=2.2, color=col, label=f"{cname} Model")
    axes[1].plot(pts, nb_all, ls="--", lw=1.2, color=col, alpha=0.6, label=f"{cname} Treat All")
axes[1].axhline(0, color="k", lw=1, ls=":", label="Treat None")
axes[1].set_ylim(-0.15, 0.65)
axes[1].set_xlabel("Threshold Probability")
axes[1].set_ylabel("Net Benefit")
axes[1].set_title("B. Decision Curve Analysis (Clinical Net Benefit)", fontweight="bold")
axes[1].legend(fontsize=8)
axes[1].grid(alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig6_stage5_external_validation.png"), dpi=200, bbox_inches="tight")
plt.close()
print("Saved fig6_stage5_external_validation.png successfully.")
