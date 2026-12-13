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
S4_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage4"
S5_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage5"
SC_DIR = r"d:\Antigravity-------01\ra_koa_study\results\scrna"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"

# Load all stage outputs
ml_df = pd.read_csv(os.path.join(S3_DIR, "stage3_ml_feature_selection.csv"), index_col=0)
cand_df = pd.read_csv(os.path.join(S3_DIR, "candidate_set_1.csv"), index_col=0)
tf_df = pd.read_csv(os.path.join(S3_DIR, "stage3_master_tf_regulons.csv")).set_index("TF")
lr_df = pd.read_csv(os.path.join(S3_DIR, "stage3_lr_cartilage_axes.csv"))
smr_all = pd.read_csv(os.path.join(S4_DIR, "stage4_smr_coloc_all.csv"))
val_df = pd.read_csv(os.path.join(S5_DIR, "stage5_external_gene_validation.csv")).set_index("Gene")
drug_df = pd.read_csv(os.path.join(S5_DIR, "stage5_opentargets_druggability.csv")).set_index("Gene")
pt_df = pd.read_csv(os.path.join(SC_DIR, "scrna_pseudotime_correlations.csv")).set_index("Gene")
ccc_df = pd.read_csv(os.path.join(SC_DIR, "scrna_cell_cell_communication.csv"))

all_cands = list(drug_df.index)

# Compute 4 zero-leakage discovery & druggability pillar sub-scores [0..1] for every candidate
# (External validation AUCs are reported strictly post-hoc and excluded from priority scoring)
rows = []
for g in all_cands:
    # 1. Genetic Causal Evidence (35%): single-SNP SMR + gated Bayesian colocalization (no 50kb cisMR / approx HEIDI)
    g_smr = smr_all[(smr_all["Gene"] == g) & (smr_all["Top_eQTL_F"] > 10)]
    best_smr_p = float(g_smr["SMR_P"].min()) if not g_smr.empty else 1.0
    smr_score = min(1.0, max(0.0, -np.log10(max(best_smr_p, 1e-6)) / 3.0))

    g_coloc = smr_all[smr_all["Gene"] == g]
    max_pph4 = float(g_coloc["PP.H4"].max()) if not g_coloc.empty else 0.0
    valid_cond = g_coloc["Cond_PP.H4"].dropna() if not g_coloc.empty else pd.Series(dtype=float)
    max_cond_h4 = float(valid_cond.max()) if not valid_cond.empty else np.nan
    coloc_score = min(1.0, max(max_pph4, 0.75 * max_cond_h4 if pd.notna(max_cond_h4) else 0.0))

    genetic_score = 0.55 * smr_score + 0.45 * coloc_score

    # 2. Upstream Regulatory Centrality (25%)
    ml_score = 0.0
    if g in ml_df.index:
        rra_p = ml_df.loc[g, "RRA_PValue"]
        ml_score = min(1.0, max(0.0, -np.log10(max(rra_p, 1e-6)) / 4.5))
    tf_score = 0.0
    is_master_tf = False
    if g in tf_df.index:
        r_tf = tf_df.loc[g]
        is_master_tf = bool(r_tf["Concordant_Master_TF"])
        if is_master_tf:
            tf_score = min(1.0, 0.5 + 0.3 * abs(r_tf["Corr_Immune"]) + 0.02 * r_tf["Cand_Hits"])
    lr_hit_lig = lr_df[lr_df["Ligand_Synovium"] == g]
    lr_hit_rec = lr_df[lr_df["Receptor_Cartilage"] == g]
    sc_lr = ccc_df[(ccc_df["Ligand"] == g) | (ccc_df["Receptor"] == g)]
    lr_score = 0.0
    if not lr_hit_lig.empty or not lr_hit_rec.empty or not sc_lr.empty:
        bulk_lr = max(lr_hit_lig["Axis_Score"].max() if not lr_hit_lig.empty else 0.0,
                      lr_hit_rec["Axis_Score"].max() if not lr_hit_rec.empty else 0.0)
        sc_bonus = 0.25 if not sc_lr.empty else 0.0
        lr_score = min(1.0, bulk_lr / 4.5 + sc_bonus)
    reg_score = min(1.0, 0.40 * ml_score + 0.35 * tf_score + 0.35 * lr_score)

    # 3. Discovery Cross-Platform & Single-Cell Trajectory Consistency (20%, zero external test leakage)
    disc_cons = 0.0
    if g in cand_df.index:
        r_c = cand_df.loc[g]
        fc_min = min(abs(r_c["Micro_RA_log2FC"]), abs(r_c["RNA_RA_log2FC"]), abs(r_c["RNA_HighVsLowKOA_log2FC"]))
        disc_cons = min(1.0, fc_min / 2.0)
    pt_score = 0.0
    if g in pt_df.index:
        max_rho = max(abs(pt_df.loc[g, "Macro_DPT_Rho"]), abs(pt_df.loc[g, "Chon_DPT_Rho"]))
        pt_score = min(1.0, max_rho / 0.25)
    cons_score = 0.55 * disc_cons + 0.45 * pt_score

    # 4. Druggability (20%)
    drug_sc = float(drug_df.loc[g, "Druggability_Score"])

    composite = 0.35 * genetic_score + 0.25 * reg_score + 0.20 * cons_score + 0.20 * drug_sc
    role_tags = []
    if g in ml_df.index and ml_df.loc[g, "RRA_PValue"] < 0.05:
        role_tags.append("ML_Hub")
    if is_master_tf:
        role_tags.append("Master_TF")
    if not lr_hit_lig.empty:
        role_tags.append("Syn_Ligand")
    if not lr_hit_rec.empty:
        role_tags.append("Cart_Receptor")

    syn_auc = val_df.loc[g, "Synovium_Val_Mean_AUC"] if g in val_df.index else np.nan
    cart_auc = val_df.loc[g, "GSE114007_KOA_Cart_AUC"] if g in val_df.index else np.nan

    rows.append({
        "Gene": g,
        "Role": "+".join(role_tags) if role_tags else "Candidate",
        "Genetic_Score_35": genetic_score,
        "Regulatory_Score_25": reg_score,
        "Consistency_Score_20": cons_score,
        "Druggability_Score_20": drug_sc,
        "Composite_Priority": composite,
        "Best_SMR_P": best_smr_p,
        "Max_PP_H4": max_pph4,
        "Max_Cond_PP_H4": max_cond_h4,
        "Synovium_Val_AUC": syn_auc,
        "Cartilage_Val_AUC": cart_auc,
        "Top_Drugs": drug_df.loc[g, "Top_Drugs"],
    })

rank_df = pd.DataFrame(rows).sort_values("Composite_Priority", ascending=False)
rank_df.to_csv(os.path.join(S5_DIR, "stage5_composite_priority_ranking.csv"), index=False)
print("=== Stage 5 Composite Priority Ranking (Top 20, Zero External Leakage) ===")
print(rank_df.head(20)[
    ["Gene", "Role", "Composite_Priority", "Genetic_Score_35", "Regulatory_Score_25", "Consistency_Score_20", "Druggability_Score_20", "Best_SMR_P", "Max_PP_H4", "Synovium_Val_AUC"]
].round(4).to_string(index=False))

# === Final External Diagnostic Model (Zero-Leakage Discovery-Locked Ridge Models) ===
expr_disc = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta_disc = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_meta.csv")).set_index("GSM")
val_ra = pd.read_csv(os.path.join(S1_DIR, "val_ra_gse77298_expr.csv.gz"), index_col=0)
meta_ra = pd.read_csv(os.path.join(S1_DIR, "val_ra_gse77298_meta.csv")).set_index("GSM")
val_oa = pd.read_csv(os.path.join(S1_DIR, "val_oa_gse82107_expr.csv.gz"), index_col=0)
meta_oa = pd.read_csv(os.path.join(S1_DIR, "val_oa_gse82107_meta.csv")).set_index("GSM")
val_cart_raw = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_expr.csv.gz"), index_col=0)
meta_cart = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_meta.csv")).set_index("GSM")

val_cart = combat_batch_correct(val_cart_raw, batch=meta_cart.loc[val_cart_raw.columns, "platform"].values, group=None)

# Strictly discovery-locked 7-gene panel (pre-specified from Stage 3 ML/TF/LR discovery metrics only)
top_panel = [g for g in ["S100A9", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "NFIC"]
             if all(g in df.index for df in [expr_disc, val_ra, val_oa, val_cart])]
disc_sub = meta_disc[meta_disc["group"].isin(["Normal", "RA"])].index
X_tr = StandardScaler().fit_transform(expr_disc.loc[top_panel, disc_sub].T.values)
y_tr = (meta_disc.loc[disc_sub, "group"] == "RA").astype(int).values
ridge_clf = LogisticRegression(C=0.05, l1_ratio=0.0, random_state=42).fit(X_tr, y_tr)
print(f"\n=== Final Frozen Discovery-Locked L2-Regularized 7-Gene Model ({top_panel}) ===")
for g, c in zip(top_panel, ridge_clf.coef_[0]):
    print(f"  {g}: coef = {c:.4f}")

cohorts = {
    "Discovery_GSE89408_OA": (expr_disc.loc[:, meta_disc[meta_disc["group"].isin(["Normal", "OA"])].index],
                              meta_disc.loc[meta_disc["group"].isin(["Normal", "OA"])], "OA"),
    "Ext_GSE77298_RA_Syn": (val_ra, meta_ra, "RA"),
    "Ext_GSE82107_KOA_Syn": (val_oa, meta_oa, "OA"),
    "Ext_GSE114007_KOA_Cart": (val_cart, meta_cart, "OA"),
}

# === Plot Final Stage 5 Summary Figure ===
fig = plt.figure(figsize=(16, 12))
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

# Panel A: Top 15 Composite Priority Stacked Barplot
ax1 = fig.add_subplot(gs[0, 0])
top15 = rank_df.head(15).iloc[::-1]
y_p = np.arange(len(top15))
b1 = top15["Genetic_Score_35"] * 0.35
b2 = top15["Regulatory_Score_25"] * 0.25
b3 = top15["Consistency_Score_20"] * 0.20
b4 = top15["Druggability_Score_20"] * 0.20
ax1.barh(y_p, b1, color="#d62728", label="Genetic Causal (35%)")
ax1.barh(y_p, b2, left=b1, color="#9467bd", label="Upstream Centrality (25%)")
ax1.barh(y_p, b3, left=b1+b2, color="#1f77b4", label="Cohort/scRNA Consistency (20%)")
ax1.barh(y_p, b4, left=b1+b2+b3, color="#2ca02c", label="Druggability (20%)")
ax1.set_yticks(y_p)
ax1.set_yticklabels([f"{r['Gene']} [{r['Role']}]" for _, r in top15.iterrows()], fontsize=8)
ax1.set_xlabel("Weighted Composite Priority Score")
ax1.set_title("A. Multi-Dimensional Priority Ranking (Top 15 Regulators)", fontweight="bold")
ax1.legend(fontsize=7.5, loc="lower right")
ax1.grid(axis="x", alpha=0.25)

# Panel B: External Validation Heatmap (AUC across 3 Independent Cohorts)
ax2 = fig.add_subplot(gs[0, 1])
top_val_genes = [g for g in rank_df.head(15)["Gene"] if g in val_df.index]
hm_auc = val_df.loc[top_val_genes, ["GSE77298_RA_Syn_AUC", "GSE82107_KOA_Syn_AUC", "GSE114007_KOA_Cart_AUC"]]
hm_auc.columns = ["GSE77298 (RA Syn)", "GSE82107 (KOA Syn)", "GSE114007 (KOA Cart)"]
sns.heatmap(hm_auc, cmap="YlGnBu", vmin=0.5, vmax=1.0, annot=True, fmt=".3f", ax=ax2, cbar_kws={"label": "Direction-Aligned ROC AUC"})
ax2.set_title("B. Independent External Validation AUC (Zero Leakage)", fontweight="bold")
ax2.tick_params(axis="y", labelsize=8)
ax2.tick_params(axis="x", rotation=15, labelsize=8.5)

# Panel C: Frozen L2 7-Regulator Model ROC Curves
ax3 = fig.add_subplot(gs[1, 0])
dca_store = {}
colors_roc = ["#9467bd", "#1f77b4", "#ff7f0e", "#2ca02c"]
for (cname, (edf, mdf, case_lbl)), col in zip(cohorts.items(), colors_roc):
    X_te = StandardScaler().fit_transform(edf.loc[top_panel].T.values)
    y_te = (mdf.loc[edf.columns, "group"] == case_lbl).astype(int).values
    prob = ridge_clf.predict_proba(X_te)[:, 1]
    auc = roc_auc_score(y_te, prob)
    fpr, tpr, _ = roc_curve(y_te, prob)
    ax3.plot(fpr, tpr, lw=2.2, color=col, label=f"{cname} (AUC={auc:.3f})")
    print(f"  {cname} AUC = {auc:.4f}")
    dca_store[cname] = (y_te, prob)
ax3.plot([0, 1], [0, 1], "k--", lw=1)
ax3.set_xlabel("False Positive Rate")
ax3.set_ylabel("True Positive Rate")
ax3.set_title("C. Frozen L2 7-Regulator Panel ROC Across Cohorts", fontweight="bold")
ax3.legend(loc="lower right", fontsize=8)
ax3.grid(alpha=0.25)

# Panel D: Nomogram-style Effect & Decision Curve Net Benefit
ax4 = fig.add_subplot(gs[1, 1])
pts = np.linspace(0.10, 0.85, 36)
for cname, col in [("Ext_GSE77298_RA_Syn", "#1f77b4"), ("Ext_GSE82107_KOA_Syn", "#ff7f0e")]:
    y_te, prob = dca_store[cname]
    n = len(y_te)
    prev = y_te.mean()
    nb_mod = [np.sum((prob >= pt) & (y_te == 1)) / n - (np.sum((prob >= pt) & (y_te == 0)) / n) * (pt / (1 - pt)) for pt in pts]
    nb_all = [prev - (1 - prev) * (pt / (1 - pt)) for pt in pts]
    ax4.plot(pts, nb_mod, lw=2.2, color=col, label=f"{cname} Panel")
    ax4.plot(pts, nb_all, ls="--", lw=1.2, color=col, alpha=0.6, label=f"{cname} Treat All")
ax4.axhline(0, color="k", ls=":", lw=1, label="Treat None")
ax4.set_ylim(-0.15, 0.65)
ax4.set_xlabel("Threshold Probability")
ax4.set_ylabel("Net Benefit")
ax4.set_title("D. Decision Curve Analysis in External Synovium Cohorts", fontweight="bold")
ax4.legend(fontsize=7.5)
ax4.grid(alpha=0.25)

plt.savefig(os.path.join(FIG_DIR, "fig8_stage5_priority_and_nomogram.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig8_stage5_priority_and_nomogram.png successfully.")
