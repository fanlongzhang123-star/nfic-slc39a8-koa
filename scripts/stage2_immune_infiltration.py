import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.svm import NuSVR
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"
REF_DIR = r"d:\Antigravity-------01\ra_koa_study\data\references"
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage2"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
os.makedirs(OUT_DIR, exist_ok=True)


def load_references():
    lm22 = pd.read_csv(os.path.join(REF_DIR, "LM22.txt"), sep="\t", index_col=0)
    mcp = pd.read_csv(os.path.join(REF_DIR, "MCPcounter_genes.txt"), sep="\t")
    mcp_dict = mcp.groupby("Cell population")["HUGO symbols"].apply(list).to_dict()

    # Build marker gene sets from LM22 for ssGSEA (top 30 specific genes per cell type: highest fold over median)
    lm22_sets = {}
    med = lm22.median(axis=1) + 1e-6
    ratio = lm22.div(med, axis=0)
    for col in lm22.columns:
        top_genes = ratio[col].sort_values(ascending=False).head(30).index.tolist()
        lm22_sets[col] = top_genes

    # Add curated key functional synovial / Th / FLS signatures from literature
    lm22_sets["Th1_signature"] = ["TBX21", "IFNG", "STAT4", "IL12RB2", "CXCR3", "CCR5", "TNF", "LTA"]
    lm22_sets["Th17_signature"] = ["RORC", "IL17A", "IL17F", "IL23R", "CCR6", "STAT3", "BATF", "IL21"]
    lm22_sets["Inflammatory_FLS_THY1"] = ["THY1", "PDPN", "FAP", "MMP3", "MMP13", "IL6", "CCL2", "CXCL12", "POSTN", "COL1A1"]
    return lm22, mcp_dict, lm22_sets


def run_cibersort(expr_log2, lm22_df):
    """Newman et al. 2015 nu-SVR CIBERSORT on linear scale (2^expr - 1)."""
    common = expr_log2.index.intersection(lm22_df.index)
    X_sig = lm22_df.loc[common].values.astype(float)
    # Standardize signature matrix across genes (column-wise or overall per Newman: overall z-score of X)
    X_norm = (X_sig - X_sig.mean()) / (X_sig.std() + 1e-8)

    Y_lin = np.maximum(np.power(2.0, expr_log2.loc[common].values.astype(float)) - 1.0, 0.0)
    results = []
    corrs = []
    rmses = []
    for j in range(Y_lin.shape[1]):
        y = Y_lin[:, j]
        y_norm = (y - y.mean()) / (y.std() + 1e-8)
        best_rmse = np.inf
        best_w = None
        best_corr = 0.0
        for nu in (0.25, 0.5, 0.75):
            svr = NuSVR(kernel="linear", nu=nu, C=1.0)
            svr.fit(X_norm, y_norm)
            w = np.maximum(svr.coef_.ravel(), 0.0)
            if w.sum() > 0:
                w = w / w.sum()
            else:
                w = np.ones(X_norm.shape[1]) / X_norm.shape[1]
            pred = X_norm @ w
            rmse = np.sqrt(np.mean((y_norm - pred) ** 2))
            if rmse < best_rmse:
                best_rmse = rmse
                best_w = w
                best_corr = np.corrcoef(y_norm, pred)[0, 1]
        results.append(best_w)
        corrs.append(best_corr)
        rmses.append(best_rmse)
    res_df = pd.DataFrame(results, index=expr_log2.columns, columns=lm22_df.columns)
    qc_df = pd.DataFrame({"CIBERSORT_R": corrs, "CIBERSORT_RMSE": rmses}, index=expr_log2.columns)
    return res_df, qc_df


def run_mcp_counter(expr_log2, mcp_dict):
    scores = {}
    for cell, genes in mcp_dict.items():
        g_hit = [g for g in genes if g in expr_log2.index]
        if len(g_hit) >= 1:
            scores[cell] = expr_log2.loc[g_hit].mean(axis=0)
    return pd.DataFrame(scores)


def run_ssgsea_fast(expr_log2, gene_sets):
    ss = gp.ssgsea(
        data=expr_log2,
        gene_sets=gene_sets,
        outdir=None,
        sample_norm_method="rank",
        min_size=5,
        max_size=500,
        threads=4,
        no_plot=True,
        verbose=False,
    )
    res = ss.res2d.pivot(index="Name", columns="Term", values="NES")
    res = res.loc[expr_log2.columns].astype(float)
    return res


def compare_groups(score_df, meta_df, algo_name):
    """Compare OA vs Normal, RA vs Normal, and Spearman trend across Normal(0)->OA(1)->RA(2)."""
    df = score_df.copy()
    df["group"] = meta_df.set_index("GSM").loc[df.index, "group"].values
    sub = df[df["group"].isin(["Normal", "OA", "RA"])].copy()
    ord_map = {"Normal": 0, "OA": 1, "RA": 2}
    y_ord = sub["group"].map(ord_map).values

    rows = []
    for col in score_df.columns:
        v_norm = sub.loc[sub["group"] == "Normal", col].dropna()
        v_oa = sub.loc[sub["group"] == "OA", col].dropna()
        v_ra = sub.loc[sub["group"] == "RA", col].dropna()
        _, p_oa = stats.mannwhitneyu(v_oa, v_norm, alternative="two-sided")
        _, p_ra = stats.mannwhitneyu(v_ra, v_norm, alternative="two-sided")
        _, p_ra_oa = stats.mannwhitneyu(v_ra, v_oa, alternative="two-sided")
        rho, p_trend = stats.spearmanr(y_ord, sub[col].values)
        rows.append({
            "Algorithm": algo_name,
            "CellType": col,
            "Mean_Normal": v_norm.mean(),
            "Mean_OA": v_oa.mean(),
            "Mean_RA": v_ra.mean(),
            "Diff_OA_Normal": v_oa.mean() - v_norm.mean(),
            "Diff_RA_Normal": v_ra.mean() - v_norm.mean(),
            "P_OA_vs_Normal": p_oa,
            "P_RA_vs_Normal": p_ra,
            "P_RA_vs_OA": p_ra_oa,
            "Trend_Rho": rho,
            "P_Trend": p_trend,
        })
    res = pd.DataFrame(rows)
    res["FDR_OA_vs_Normal"] = multipletests(res["P_OA_vs_Normal"], method="fdr_bh")[1]
    res["FDR_RA_vs_Normal"] = multipletests(res["P_RA_vs_Normal"], method="fdr_bh")[1]
    res["FDR_Trend"] = multipletests(res["P_Trend"], method="fdr_bh")[1]
    return res


def consensus_cluster_oa(oa_features_df, k_range=(2, 3, 4), n_boot=200, seed=42):
    """Consensus clustering on OA samples using shared immune features."""
    rng = np.random.default_rng(seed)
    X = StandardScaler().fit_transform(oa_features_df.values)
    n = X.shape[0]
    best_k, best_sil, best_labels, best_mat = None, -1, None, None
    sil_scores = {}

    for k in k_range:
        coassoc = np.zeros((n, n))
        counts = np.zeros((n, n))
        for _ in range(n_boot):
            idx = rng.choice(n, size=max(4, int(0.8 * n)), replace=False)
            feat_idx = rng.choice(X.shape[1], size=max(3, int(0.8 * X.shape[1])), replace=False)
            cl = AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(X[np.ix_(idx, feat_idx)])
            for a_i, ia in enumerate(idx):
                for b_i, ib in enumerate(idx):
                    counts[ia, ib] += 1
                    if cl[a_i] == cl[b_i]:
                        coassoc[ia, ib] += 1
        cons_mat = np.divide(coassoc, np.maximum(counts, 1))
        # Final clustering on consensus distance (1 - cons_mat)
        dist = 1.0 - cons_mat
        np.fill_diagonal(dist, 0.0)
        final_cl = AgglomerativeClustering(n_clusters=k, metric="precomputed", linkage="average").fit_predict(dist)
        sil = silhouette_score(X, final_cl)
        sil_scores[k] = sil
        if sil > best_sil:
            best_sil = sil
            best_k = k
            best_labels = final_cl
            best_mat = cons_mat
    return best_k, sil_scores, best_labels, best_mat


lm22, mcp_dict, lm22_sets = load_references()

cohorts = {
    "Microarray": (
        pd.read_csv(os.path.join(S1_DIR, "discovery_microarray_expr.csv.gz"), index_col=0),
        pd.read_csv(os.path.join(S1_DIR, "discovery_microarray_meta.csv")),
    ),
    "GSE89408": (
        pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_expr.csv.gz"), index_col=0),
        pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_meta.csv")),
    ),
}

all_stats = []
deconv_store = {}

for cname, (expr, meta) in cohorts.items():
    print(f"\n=== Running Stage 2 Deconvolution on {cname} ({expr.shape[0]} genes x {expr.shape[1]} samples) ===")
    cib, cib_qc = run_cibersort(expr, lm22)
    mcp = run_mcp_counter(expr, mcp_dict)
    ssg = run_ssgsea_fast(expr, lm22_sets)
    print(f"  CIBERSORT median correlation R={cib_qc['CIBERSORT_R'].median():.3f}")

    cib.to_csv(os.path.join(OUT_DIR, f"{cname}_cibersort.csv"))
    mcp.to_csv(os.path.join(OUT_DIR, f"{cname}_mcpcounter.csv"))
    ssg.to_csv(os.path.join(OUT_DIR, f"{cname}_ssgsea.csv"))
    deconv_store[cname] = {"CIBERSORT": cib, "MCPcounter": mcp, "ssGSEA": ssg, "meta": meta, "expr": expr}

    for aname, sdf in [("CIBERSORT", cib), ("MCPcounter", mcp), ("ssGSEA", ssg)]:
        st = compare_groups(sdf, meta, aname)
        st.insert(0, "Cohort", cname)
        all_stats.append(st)

stats_df = pd.concat(all_stats, ignore_index=True)
stats_df.to_csv(os.path.join(OUT_DIR, "stage2_immune_stats_all.csv"), index=False)

# Identify concordant immune features across Microarray & GSE89408
piv_micro = stats_df[stats_df["Cohort"] == "Microarray"].set_index(["Algorithm", "CellType"])
piv_rna = stats_df[stats_df["Cohort"] == "GSE89408"].set_index(["Algorithm", "CellType"])
common_idx = piv_micro.index.intersection(piv_rna.index)

conc_rows = []
for idx in common_idx:
    rm = piv_micro.loc[idx]
    rr = piv_rna.loc[idx]
    same_dir_ra = np.sign(rm["Diff_RA_Normal"]) == np.sign(rr["Diff_RA_Normal"])
    same_dir_oa = np.sign(rm["Diff_OA_Normal"]) == np.sign(rr["Diff_OA_Normal"])
    same_dir_cross = (np.sign(rm["Diff_RA_Normal"]) == np.sign(rm["Diff_OA_Normal"])) and \
                     (np.sign(rr["Diff_RA_Normal"]) == np.sign(rr["Diff_OA_Normal"])) and \
                     same_dir_ra
    sig_ra = (rm["FDR_RA_vs_Normal"] < 0.05) and (rr["FDR_RA_vs_Normal"] < 0.05)
    sig_trend = (rm["FDR_Trend"] < 0.05) and (rr["FDR_Trend"] < 0.05)
    sig_oa_any = (rm["P_OA_vs_Normal"] < 0.1) or (rr["P_OA_vs_Normal"] < 0.1)
    conc_rows.append({
        "Algorithm": idx[0],
        "CellType": idx[1],
        "Micro_Diff_OA": rm["Diff_OA_Normal"],
        "Micro_Diff_RA": rm["Diff_RA_Normal"],
        "Micro_FDR_OA": rm["FDR_OA_vs_Normal"],
        "Micro_FDR_RA": rm["FDR_RA_vs_Normal"],
        "Micro_Rho": rm["Trend_Rho"],
        "RNA_Diff_OA": rr["Diff_OA_Normal"],
        "RNA_Diff_RA": rr["Diff_RA_Normal"],
        "RNA_FDR_OA": rr["FDR_OA_vs_Normal"],
        "RNA_FDR_RA": rr["FDR_RA_vs_Normal"],
        "RNA_Rho": rr["Trend_Rho"],
        "SameDir_CrossDisease": same_dir_cross,
        "Sig_RA_Both": sig_ra,
        "Sig_Trend_Both": sig_trend,
        "OA_Support": sig_oa_any,
        "Shared_Core": bool(same_dir_cross and sig_ra and sig_trend),
    })
conc_df = pd.DataFrame(conc_rows).sort_values(["Shared_Core", "Micro_Rho"], ascending=[False, False])
conc_df.to_csv(os.path.join(OUT_DIR, "stage2_concordant_immune_cells.csv"), index=False)

print("\n=== Top Shared Concordant Immune Subsets (Normal -> OA -> RA) ===")
shared_pos = conc_df[conc_df["Shared_Core"] & (conc_df["Micro_Rho"] > 0)]
print(shared_pos[["Algorithm", "CellType", "Micro_Diff_OA", "Micro_Diff_RA", "Micro_Rho", "RNA_Diff_OA", "RNA_Diff_RA", "RNA_Rho"]].to_string(index=False))

# === KOA Immune Subtyping (Consensus Clustering on OA samples) ===
shared_ssg_cells = shared_pos[shared_pos["Algorithm"] == "ssGSEA"]["CellType"].tolist()
if len(shared_ssg_cells) < 4:
    shared_ssg_cells = conc_df[(conc_df["Algorithm"] == "ssGSEA") & (conc_df["Micro_Rho"] > 0.3)].head(8)["CellType"].tolist()
print("\nFeatures used for OA Consensus Subtyping (ssGSEA):", shared_ssg_cells)

oa_subtype_summary = []
for cname in ["Microarray", "GSE89408"]:
    meta = deconv_store[cname]["meta"]
    ssg = deconv_store[cname]["ssGSEA"]
    expr = deconv_store[cname]["expr"]
    oa_gsms = meta.loc[meta["group"] == "OA", "GSM"].tolist()
    oa_feat = ssg.loc[oa_gsms, shared_ssg_cells]
    k_best, sils, labels, cons_mat = consensus_cluster_oa(oa_feat, k_range=(2, 3, 4))
    # Force k=2 comparison for High vs Low inflammation interpretability if k_best==2, else keep k_best and label highest mean as High-Inflammation
    mean_scores = pd.Series(oa_feat.mean(axis=1).values, index=oa_gsms).groupby(labels).mean()
    high_cluster = mean_scores.idxmax()
    sub_labels = ["High_Inflam_RA_like_KOA" if l == high_cluster else f"Low_Inflam_KOA_C{l}" for l in labels]
    if k_best == 2:
        sub_labels = ["High_Inflam_RA_like_KOA" if l == high_cluster else "Low_Inflam_KOA" for l in labels]

    oa_sub_df = pd.DataFrame({
        "GSM": oa_gsms,
        "Cluster_ID": labels,
        "KOA_Subtype": sub_labels,
        "Mean_Shared_Immune_Score": oa_feat.mean(axis=1).values,
    })
    # Check inflammatory/catabolic gene markers in High vs Low OA subtypes
    for marker in ["MMP13", "MMP3", "IL6", "TNF", "CCL2", "CD68", "SPP1"]:
        if marker in expr.index:
            oa_sub_df[marker] = expr.loc[marker, oa_gsms].values
    oa_sub_df.to_csv(os.path.join(OUT_DIR, f"{cname}_oa_subtypes.csv"), index=False)
    print(f"\n[{cname}] OA Consensus Subtyping: best_k={k_best}, silhouettes={sils}")
    print(oa_sub_df.groupby("KOA_Subtype")[["Mean_Shared_Immune_Score"] + [m for m in ["MMP13", "MMP3", "IL6", "CCL2", "SPP1"] if m in oa_sub_df.columns]].mean().round(3))

# === Plot Stage 2 Summary Figure ===
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

# Panel A: Concordant trend rho scatter (Microarray vs GSE89408 across ssGSEA & MCPcounter)
ax1 = fig.add_subplot(gs[0, 0])
sub_plot = conc_df[conc_df["Algorithm"].isin(["ssGSEA", "MCPcounter"])].copy()
colors = np.where(sub_plot["Shared_Core"] & (sub_plot["Micro_Rho"] > 0), "#d62728",
         np.where(sub_plot["Shared_Core"] & (sub_plot["Micro_Rho"] < 0), "#1f77b4", "#bbbbbb"))
ax1.scatter(sub_plot["Micro_Rho"], sub_plot["RNA_Rho"], c=colors, s=55, alpha=0.85, edgecolors="k", linewidths=0.4)
ax1.axhline(0, ls="--", color="gray", lw=0.8)
ax1.axvline(0, ls="--", color="gray", lw=0.8)
# Label top shared positive cells
for _, r in sub_plot[sub_plot["Shared_Core"]].sort_values("Micro_Rho", ascending=False).head(10).iterrows():
    ax1.text(r["Micro_Rho"] + 0.015, r["RNA_Rho"] + 0.01, f"{r['CellType']} ({r['Algorithm'][:3]})", fontsize=7)
ax1.set_xlabel("Discovery Microarray Spearman rho (Normal -> KOA -> RA)")
ax1.set_ylabel("Discovery GSE89408 Spearman rho (Normal -> KOA -> RA)")
ax1.set_title("A. Cross-Cohort Concordance of Immune Gradient", fontweight="bold")
ax1.grid(alpha=0.25)

# Panel B: Gradient boxplots for top 4 shared immune cells in GSE89408 (Normal -> OA -> RA_early -> RA_est)
ax2 = fig.add_subplot(gs[0, 1])
top_cells_b = shared_pos[shared_pos["Algorithm"] == "ssGSEA"]["CellType"].head(4).tolist()
if not top_cells_b:
    top_cells_b = conc_df[conc_df["Algorithm"] == "ssGSEA"].sort_values("RNA_Rho", ascending=False)["CellType"].head(4).tolist()
rna_meta = deconv_store["GSE89408"]["meta"].set_index("GSM")
rna_ssg = deconv_store["GSE89408"]["ssGSEA"][top_cells_b].copy()
rna_ssg["Stage"] = rna_meta.loc[rna_ssg.index, "group_detail"]
rna_ssg = rna_ssg[rna_ssg["Stage"].isin(["Normal", "OA", "RA_early", "RA_established"])]
melt_b = rna_ssg.melt(id_vars="Stage", var_name="ImmuneCell", value_name="ssGSEA_NES")
sns.boxplot(data=melt_b, x="ImmuneCell", y="ssGSEA_NES", hue="Stage",
            hue_order=["Normal", "OA", "RA_early", "RA_established"],
            palette=["#2ca02c", "#ff7f0e", "#e377c2", "#d62728"], ax=ax2, fliersize=2)
ax2.set_title("B. Progression Gradient in GSE89408 (n=202)", fontweight="bold")
ax2.tick_params(axis="x", rotation=18, labelsize=8)
ax2.legend(fontsize=7, title="Stage", title_fontsize=8)

# Panel C: CIBERSORT composition barplot (Normal vs OA vs RA in Microarray & GSE89408)
ax3 = fig.add_subplot(gs[1, 0])
cib_rna = deconv_store["GSE89408"]["cibersort"] if "cibersort" in deconv_store["GSE89408"] else deconv_store["GSE89408"]["CIBERSORT"]
cib_rna_g = cib_rna.copy()
cib_rna_g["group"] = rna_meta.loc[cib_rna_g.index, "group"]
cib_rna_g = cib_rna_g[cib_rna_g["group"].isin(["Normal", "OA", "RA"])]
cib_means = cib_rna_g.groupby("group").mean().loc[["Normal", "OA", "RA"]]
# Keep top 10 most abundant cell types + Other
top10_cib = cib_means.max(axis=0).sort_values(ascending=False).head(10).index.tolist()
cib_plot = cib_means[top10_cib].copy()
cib_plot["Other"] = 1.0 - cib_plot.sum(axis=1)
cib_plot.plot(kind="bar", stacked=True, ax=ax3, colormap="tab20", width=0.6)
ax3.set_title("C. CIBERSORT Immune Composition (GSE89408)", fontweight="bold")
ax3.set_ylabel("Estimated Fraction")
ax3.tick_params(axis="x", rotation=0)
ax3.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)

# Panel D: Heatmap of Shared Immune Scores across Normal, Low-Inflam KOA, High-Inflam RA-like KOA, and RA (GSE89408)
ax4 = fig.add_subplot(gs[1, 1])
oa_sub_rna = pd.read_csv(os.path.join(OUT_DIR, "GSE89408_oa_subtypes.csv")).set_index("GSM")
stage_series = rna_meta["group"].copy()
for gsm, row in oa_sub_rna.iterrows():
    stage_series.loc[gsm] = row["KOA_Subtype"]
valid_gsms = stage_series[stage_series.isin(["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "RA"])].index
hm_data = deconv_store["GSE89408"]["ssGSEA"].loc[valid_gsms, shared_ssg_cells].copy()
hm_data["Phenotype"] = stage_series.loc[valid_gsms]
hm_means = hm_data.groupby("Phenotype").mean().loc[
    [p for p in ["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "RA"] if p in hm_data["Phenotype"].values]
]
# Z-score across phenotypes for visual clarity
hm_z = (hm_means - hm_means.mean(axis=0)) / (hm_means.std(axis=0) + 1e-8)
sns.heatmap(hm_z.T, cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax4, cbar_kws={"label": "Row Z-score"})
ax4.set_title("D. KOA Immune Subtyping Bridges Normal to RA", fontweight="bold")
ax4.tick_params(axis="x", rotation=18, labelsize=8)
ax4.tick_params(axis="y", labelsize=8)

plt.savefig(os.path.join(FIG_DIR, "fig2_stage2_immune_landscape.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig2_stage2_immune_landscape.png successfully.")
