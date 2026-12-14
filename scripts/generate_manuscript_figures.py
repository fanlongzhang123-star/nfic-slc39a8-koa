import os
import shutil
import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from Bio.PDB import PDBParser
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.image as mpimg
from matplotlib.patches import Ellipse
import seaborn as sns

from stage1_preprocess import combat_batch_correct
from stage4_smr_coloc_cis_mr import load_eqtl_locus, load_outcome_locus, match_and_harmonize_locus

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
DATA = os.path.join(ROOT, "data")
OUT_FIG = os.path.join(ROOT, "manuscript_figures")
ART_FIG = os.path.join(ROOT, "figures", "_artifact_mirror")
os.makedirs(OUT_FIG, exist_ok=True)
os.makedirs(ART_FIG, exist_ok=True)

# Unified publication style
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

PAL = {
    "Normal": "#059669",
    "OA": "#2563EB",
    "Low_Inflam_KOA": "#3B82F6",
    "High_Inflam_RA_like_KOA": "#F59E0B",
    "Arthralgia": "#8B5CF6",
    "UA": "#EC4899",
    "RA_early": "#EF4444",
    "RA_established": "#991B1B",
    "RA": "#DC2626",
}


def draw_ellipse(ax, x, y, color, n_std=1.5):
    if len(x) < 3:
        return
    cov = np.cov(x, y)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2 * n_std * np.sqrt(np.maximum(vals, 1e-6))
    ell = Ellipse(xy=(np.mean(x), np.mean(y)), width=w, height=h, angle=theta,
                  edgecolor=color, fc="none", lw=1.4, ls="--", alpha=0.75)
    ax.add_patch(ell)


def p_to_stars(p):
    if pd.isna(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def save_both(fig, filename):
    p1 = os.path.join(OUT_FIG, filename)
    p2 = os.path.join(ART_FIG, filename)
    fig.savefig(p1, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(p1, p2)
    print(f"Saved 300 DPI figure: {p1}")


# ==============================================================================
# FIGURE 1: Multi-Cohort Synovial Continuum, Shared Immune Core & KOA Subtypes
# ==============================================================================
def make_figure1():
    print("Building Figure 1...")
    expr_m = pd.read_csv(os.path.join(RES, "stage1/discovery_microarray_expr.csv.gz"), index_col=0)
    meta_m = pd.read_csv(os.path.join(RES, "stage1/discovery_microarray_meta.csv")).set_index("GSM")
    expr_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    meta_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
    sub_oa = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
    conc = pd.read_csv(os.path.join(RES, "stage2/stage2_concordant_immune_cells.csv"))

    fig = plt.figure(figsize=(15.5, 11.8))
    gs = fig.add_gridspec(2, 2, hspace=0.34, wspace=0.30)

    # Panel A: ComBat Discovery Microarray PCA
    ax1 = fig.add_subplot(gs[0, 0])
    top_var_m = expr_m.var(axis=1).nlargest(2000).index
    Xm = StandardScaler().fit_transform(expr_m.loc[top_var_m].T.values)
    pca_m = PCA(n_components=2, random_state=42)
    pcs_m = pca_m.fit_transform(Xm)
    for grp, col in [("Normal", PAL["Normal"]), ("OA", PAL["OA"]), ("RA", PAL["RA"])]:
        for coh, mk in [("GSE55235", "o"), ("GSE55457", "^")]:
            m = (meta_m.loc[expr_m.columns, "group"] == grp) & (meta_m.loc[expr_m.columns, "cohort"] == coh)
            ax1.scatter(pcs_m[m, 0], pcs_m[m, 1], c=col, marker=mk, s=55, alpha=0.88,
                        edgecolors="white", lw=0.6, label=f"{coh} {grp} (n={m.sum()})")
        mg = (meta_m.loc[expr_m.columns, "group"] == grp).values
        draw_ellipse(ax1, pcs_m[mg, 0], pcs_m[mg, 1], col)
    ax1.set_xlabel(f"PC1 ({pca_m.explained_variance_ratio_[0]*100:.1f}% variance)")
    ax1.set_ylabel(f"PC2 ({pca_m.explained_variance_ratio_[1]*100:.1f}% variance)")
    ax1.set_title("A. Discovery Microarray ComBat PCA (n = 63)", loc="left", pad=8)
    ax1.legend(loc="upper right", fontsize=7.2, ncol=2, frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.2)

    # Panel B: GSE89408 Synovial Continuum PCA
    ax2 = fig.add_subplot(gs[0, 1])
    top_var_r = expr_r.var(axis=1).nlargest(2500).index
    Xr = StandardScaler().fit_transform(expr_r.loc[top_var_r].T.values)
    pca_r = PCA(n_components=2, random_state=42)
    pcs_r = pca_r.fit_transform(Xr)
    stage_lbl = meta_r.loc[expr_r.columns, "group_detail"].copy()
    for g, r in sub_oa.iterrows():
        if g in stage_lbl.index:
            stage_lbl.loc[g] = r["KOA_Subtype"]
    stage_order = [
        ("Normal", "Normal (n=28)", PAL["Normal"], "o", 40),
        ("Low_Inflam_KOA", "Low-Inflam KOA (n=10)", PAL["Low_Inflam_KOA"], "s", 55),
        ("High_Inflam_RA_like_KOA", "High-Inflam RA-like KOA (n=12)", PAL["High_Inflam_RA_like_KOA"], "D", 65),
        ("Arthralgia", "Arthralgia (n=10)", PAL["Arthralgia"], "^", 50),
        ("UA", "Undiff. Arthritis (n=6)", PAL["UA"], "P", 55),
        ("RA_early", "RA Early (n=57)", PAL["RA_early"], "o", 36),
        ("RA_established", "RA Established (n=95)", PAL["RA_established"], "o", 36),
    ]
    for k, lbl, col, mk, sz in stage_order:
        m = (stage_lbl == k).values
        ax2.scatter(pcs_r[m, 0], pcs_r[m, 1], c=col, marker=mk, s=sz, alpha=0.82,
                    edgecolors="black" if "KOA" in k else "white", lw=0.6, label=lbl,
                    zorder=5 if "KOA" in k else 3)
    ax2.set_xlabel(f"PC1 ({pca_r.explained_variance_ratio_[0]*100:.1f}% variance)")
    ax2.set_ylabel(f"PC2 ({pca_r.explained_variance_ratio_[1]*100:.1f}% variance)")
    ax2.set_title("B. GSE89408 Synovial Continuum & KOA Stratification (n = 218)", loc="left", pad=8)
    ax2.legend(loc="lower right", fontsize=7.0, ncol=1, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.2)

    # Panel C: 14 Shared Immune Features Cross-Cohort Spearman Trend Dumbbell
    ax3 = fig.add_subplot(gs[1, 0])
    sc_df = conc[conc["Shared_Core"]].copy()
    sc_df["Mean_Rho"] = 0.5 * (sc_df["Micro_Rho"] + sc_df["RNA_Rho"])
    sc_df["CleanName"] = sc_df["CellType"].str.replace("_signature", " sig.").str.replace("Inflammatory_FLS_THY1", "Inflammatory FLS (THY1+)")
    sc_df = sc_df.sort_values("Mean_Rho", ascending=True)
    y = np.arange(len(sc_df))
    for i, (_, r) in enumerate(sc_df.iterrows()):
        ax3.plot([r["RNA_Rho"], r["Micro_Rho"]], [i, i], color="#94A3B8", lw=2.0, zorder=1)
    ax3.scatter(sc_df["Micro_Rho"], y, color="#1D4ED8", s=65, zorder=3, label="Discovery Microarray Trend Spearman $\\rho$")
    ax3.scatter(sc_df["RNA_Rho"], y, color="#DC2626", marker="D", s=55, zorder=3, label="GSE89408 RNA-seq Trend Spearman $\\rho$")
    ax3.set_yticks(y)
    ax3.set_yticklabels(sc_df["CleanName"], fontsize=8.3)
    ax3.set_xlim(0.28, 0.88)
    ax3.set_xlabel("Monotonic Trend Spearman $\\rho$ (Normal $\\rightarrow$ KOA $\\rightarrow$ RA)")
    ax3.set_title("C. 14 Cross-Platform Shared Immune Features (All Trend FDR < 0.05)", loc="left", pad=8)
    ax3.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)
    ax3.grid(axis="x", alpha=0.22)

    # Panel D: GSE89408 Consensus KOA Subtype Biomarker Comparison (Zero Overlap!)
    ax4 = fig.add_subplot(gs[1, 1])
    sub_reset = sub_oa.reset_index()
    markers = ["Mean_Shared_Immune_Score", "CD68", "MMP3", "TNF", "SPP1", "MMP13"]
    short_names = ["Shared\nImmune (Z)", "CD68", "MMP3", "TNF", "SPP1*", "MMP13"]
    # Z-score within all 22 OA samples for unified visual scale while printing raw MWU P
    z_rows = []
    p_map = {}
    hi_df = sub_reset[sub_reset["KOA_Subtype"] == "High_Inflam_RA_like_KOA"]
    lo_df = sub_reset[sub_reset["KOA_Subtype"] == "Low_Inflam_KOA"]
    for mk, snm in zip(markers, short_names):
        vals = sub_reset[mk].values
        zvals = (vals - vals.mean()) / (vals.std() + 1e-8)
        _, pval = stats.mannwhitneyu(hi_df[mk], lo_df[mk], alternative="two-sided")
        p_map[snm] = pval
        for zv, stp in zip(zvals, sub_reset["KOA_Subtype"]):
            z_rows.append({"Marker": snm, "Z-score": zv, "Subtype": "High-Inflam KOA (n=12)" if "High" in stp else "Low-Inflam KOA (n=10)"})
    z_df = pd.DataFrame(z_rows)
    sns.boxplot(data=z_df, x="Marker", y="Z-score", hue="Subtype", ax=ax4,
                palette={"Low-Inflam KOA (n=10)": PAL["Low_Inflam_KOA"], "High-Inflam KOA (n=12)": PAL["High_Inflam_RA_like_KOA"]},
                width=0.62, showfliers=False, boxprops=dict(alpha=0.85))
    sns.stripplot(data=z_df, x="Marker", y="Z-score", hue="Subtype", dodge=True, ax=ax4,
                  palette={"Low-Inflam KOA (n=10)": "#1E3A8A", "High-Inflam KOA (n=12)": "#92400E"},
                  size=3.8, alpha=0.8, legend=False)
    for idx, snm in enumerate(short_names):
        pv = p_map[snm]
        stars = p_to_stars(pv)
        txt = f"{stars}\nP={pv:.2g}" if pv < 0.08 else f"ns\nP={pv:.2f}"
        _y = 2.28 if idx % 2 == 0 else 2.52
        ax4.text(idx, _y, txt, ha="center", va="bottom", fontsize=6.8,
                 fontweight="bold" if pv < 0.05 else "normal",
                 color="#B45309" if pv < 0.05 else "#475569")
    ax4.set_ylim(-2.1, 3.15)
    ax4.set_xlabel("")
    ax4.set_ylabel("Within-KOA Standardized Expression (Z-score)")
    ax4.set_title("D. Consensus KOA Subtypes (k = 2; *SPP1 outside clustering sets)", loc="left", pad=22)
    handles, labels = ax4.get_legend_handles_labels()
    ax4.legend(handles[:2], labels[:2], loc="upper center", bbox_to_anchor=(0.5, 1.09),
               ncol=2, frameon=True, fontsize=8.0)
    ax4.grid(axis="y", alpha=0.22)

    save_both(fig, "Figure1_MultiCohort_Immune_Subtypes.png")


# ==============================================================================
# FIGURE 2: Candidate Set 1, 4-Alg ML Prioritization & Master TF Regulons
# ==============================================================================
def make_figure2():
    print("Building Figure 2...")
    cand = pd.read_csv(os.path.join(RES, "stage3/candidate_set_1.csv"), index_col=0)
    ml = pd.read_csv(os.path.join(RES, "stage3/stage3_ml_feature_selection.csv"))
    tfs = pd.read_csv(os.path.join(RES, "stage3/stage3_master_tf_regulons.csv"))
    pw = pd.read_csv(os.path.join(RES, "stage3/stage3_pathway_enrichment.csv"))

    fig = plt.figure(figsize=(16.5, 12.2))
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.56)

    # Panel A: Candidate_Set_1 Cross-Platform RA log2FC & High-KOA highlighting
    ax1 = fig.add_subplot(gs[0, 0])
    up = cand["RNA_RA_log2FC"] > 0
    ax1.scatter(cand.loc[~up, "Micro_RA_log2FC"], cand.loc[~up, "RNA_RA_log2FC"],
                c="#3B82F6", s=18, alpha=0.55, label=f"Concordant Down (n={(~up).sum()})")
    ax1.scatter(cand.loc[up, "Micro_RA_log2FC"], cand.loc[up, "RNA_RA_log2FC"],
                c="#EF4444", s=18, alpha=0.55, label=f"Concordant Up (n={up.sum()})")
    ax1.axhline(0, ls="--", color="#64748B", lw=0.9)
    ax1.axvline(0, ls="--", color="#64748B", lw=0.9)

    landmarks = {
        "SLC39A8": (0.8, 0.5), "NFIC": (-0.6, -0.7), "TCF7L1": (0.8, -0.5),
        "S100A9": (0.9, 0.1), "TFRC": (-0.9, 0.7), "SELL": (0.7, -0.6),
        "CSF1": (-0.8, 0.4), "MMP1": (-1.2, -0.4), "SPP1": (-0.5, 0.6),
    }
    for g, (dx, dy) in landmarks.items():
        if g in cand.index:
            x, y = cand.loc[g, "Micro_RA_log2FC"], cand.loc[g, "RNA_RA_log2FC"]
            is_opta = g in ("SLC39A8", "NFIC")
            ax1.scatter(x, y, c="#F59E0B" if is_opta else "#111827", s=75 if is_opta else 42,
                        edgecolors="black", lw=1.0, zorder=5)
            ax1.annotate(g, xy=(x, y), xytext=(x + dx, y + dy), fontsize=8.2,
                         fontweight="bold" if is_opta else "normal",
                         color="#92400E" if is_opta else "#111827",
                         bbox=dict(boxstyle="round,pad=0.15", fc="#FEF3C7" if is_opta else "white", ec="none", alpha=0.85),
                         arrowprops=dict(arrowstyle="-", color="#475569", lw=0.8))
    r_c, p_c = stats.pearsonr(cand["Micro_RA_log2FC"], cand["RNA_RA_log2FC"])
    ax1.set_xlabel("Discovery Microarray log$_2$FC (RA vs Normal)")
    ax1.set_ylabel("GSE89408 RNA-seq log$_2$FC (RA vs Normal)")
    ax1.set_title(f"A. Candidate Set 1 Cross-Platform Agreement (n = {len(cand)}, r = {r_c:.3f})", loc="left", pad=8)
    ax1.legend(loc="upper left", frameon=True, fontsize=8.0)
    ax1.grid(alpha=0.2)

    # Panel B: Top 18 ML RRA Core Hub Genes + 4-Algorithm Selection Grid (includes #17 NFIC)
    ax2 = fig.add_subplot(gs[0, 1])
    n_core_hub = int(((ml["RRA_PValue"] < 0.05) | (ml["Selected_Count"] >= 3)).sum())
    top_ml = ml.sort_values("RRA_PValue").head(18).iloc[::-1].copy()
    top_ml["neglogP"] = -np.log10(np.maximum(top_ml["RRA_PValue"], 1e-6))
    y2 = np.arange(len(top_ml))
    bar_cols = ["#D97706" if g in ("SLC39A8", "NFIC") else "#2563EB" for g in top_ml["gene"]]
    ax2.barh(y2, top_ml["neglogP"], color=bar_cols, alpha=0.88, height=0.68)
    ax2.axvline(-np.log10(0.05), ls="--", color="#DC2626", lw=1.1, label="RRA P = 0.05")

    # Compact 4-alg presence dots at x = -0.35 to -1.1 (exact match to Table S6 Selected_Count)
    tree_q75 = ml["Tree_Combined_Imp"].quantile(0.75)
    alg_flags = [
        ("L", top_ml["LASSO_abs_coef"] > 0, "#059669"),
        ("S", top_ml["SVM_RFE_selected"].astype(bool), "#7C3AED"),
        ("T", top_ml["Tree_Combined_Imp"] >= tree_q75, "#2563EB"),
        ("B", top_ml["Boruta_pval"] < 0.05, "#EA580C"),
    ]
    for j, (albl, cond, acol) in enumerate(alg_flags):
        xp = -1.15 + j * 0.25
        ax2.scatter(np.full(len(top_ml), xp), y2, c=[acol if c else "#E2E8F0" for c in cond], s=42, marker="s")
        ax2.text(xp, len(top_ml) - 0.15, albl, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#334155")

    for i, (_, r) in enumerate(top_ml.iterrows()):
        ptxt = f"P={r['RRA_PValue']:.1e}" if r["RRA_PValue"] < 0.0001 else f"P={r['RRA_PValue']:.4f}"
        ax2.text(r["neglogP"] + 0.08, i, ptxt, va="center", fontsize=7.4,
                 fontweight="bold" if r["gene"] in ("SLC39A8", "NFIC") else "normal")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(top_ml["gene"], fontsize=8.3, fontweight="bold")
    ax2.set_xlim(-1.4, max(top_ml["neglogP"]) + 1.35)
    ax2.set_xlabel("-log$_{10}$(RRA P-value)   [L: LASSO, S: SVM-RFE, T: RF/GBDT, B: Boruta]")
    ax2.set_title(f"B. 4-Algorithm 10-Fold CV Core Hub Prioritization (Top 18 / {n_core_hub})", loc="left", pad=12)
    ax2.legend(loc="lower right", frameon=True, fontsize=8.0)
    ax2.grid(axis="x", alpha=0.2)

    # Panel C: Master TF Regulon Activity Quadrant
    ax3 = fig.add_subplot(gs[1, 0])
    bg_tf = tfs[~tfs["Concordant_Master_TF"]]
    con_tf = tfs[tfs["Concordant_Master_TF"]].copy()
    ax3.scatter(bg_tf["RNA_RA_ActDiff"], bg_tf["RNA_HighVsLowKOA_ActDiff"],
                c="#CBD5E1", s=18, alpha=0.5, label="Other Regulons")
    sc3 = ax3.scatter(con_tf["RNA_RA_ActDiff"], con_tf["RNA_HighVsLowKOA_ActDiff"],
                      c=con_tf["Corr_Immune"], cmap="coolwarm", vmin=-0.85, vmax=0.85,
                      s=np.maximum(con_tf["Cand_Hits"] * 18, 55), edgecolors="black", lw=1.0, zorder=4)
    cbar = fig.colorbar(sc3, ax=ax3, fraction=0.045, pad=0.02)
    cbar.set_label("Corr. with Immune Score (r)", fontsize=8.2)
    ax3.axhline(0, ls="--", color="#64748B", lw=0.9)
    ax3.axvline(0, ls="--", color="#64748B", lw=0.9)

    tf_offsets = {
        "NFIC": (26, 8), "RXRA": (28, -30), "NR2F2": (24, 28), "CEBPB": (30, 18),
        "KLF4": (-38, 30), "BATF": (-52, 30), "STAT2": (26, -26),
    }
    for _, r in con_tf.iterrows():
        tfn = r["TF"]
        dxy = tf_offsets.get(tfn, (24, 16))
        is_key = tfn in ("NFIC", "BATF")
        ax3.annotate(
            f"{tfn} ({int(r['Cand_Hits'])} hits)" if is_key else tfn,
            xy=(r["RNA_RA_ActDiff"], r["RNA_HighVsLowKOA_ActDiff"]),
            xytext=dxy, textcoords="offset points",
            fontsize=8.2 if is_key else 7.8,
            fontweight="bold" if is_key else "normal",
            color="#92400E" if is_key else "#0F172A",
            ha="left" if dxy[0] >= 0 else "right",
            va="bottom" if dxy[1] >= 0 else "top",
            bbox=dict(boxstyle="round,pad=0.18", fc="#FEF3C7" if is_key else "white",
                      ec="#D97706" if is_key else "none", alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#475569", lw=0.8, shrinkA=1, shrinkB=7),
        )
    ax3.set_xlim(-1.08, 1.0)
    ax3.set_ylim(-0.98, 0.72)
    ax3.set_xlabel("GSE89408 RA vs Normal Regulon Activity Diff.")
    ax3.set_ylabel("High- vs Low-Inflam KOA Regulon Activity Diff.")
    ax3.set_title(f"C. Synovium-Expressed Master TF Regulons (n = {len(con_tf)}; Repressed NFIC)", loc="left", pad=8)
    ax3.grid(alpha=0.2)

    # Panel D: Top Pathway Enrichment of Candidate_Set_1
    ax4 = fig.add_subplot(gs[1, 1])
    _infect = ("infection", "leishmaniasis", "tuberculosis", "malaria", "chagas", "amoebiasis",
               "hepatitis", "influenza", "measles", "legionellosis", "pertussis", "salmonella",
               "shigellosis", "yersinia", "toxoplasmosis", "prion", "epstein", "htlv",
               "cytomegalovirus", "viral", "bacterial", "staphylococcus")
    pw = pw[~pw["Term"].str.lower().apply(lambda t: any(k in t for k in _infect))].copy()
    pw_sub = pw.sort_values(["adjP", "OddsRatio"], ascending=[True, False]).head(12).copy()
    pw_sub["ShortTerm"] = (pw_sub["Term"]
                           .str.replace(r" \(GO:\d+\)", "", regex=True)
                           .str.replace(r" R-HSA-\d+", "", regex=True)
                           .str.replace("Staphylococcus aureus", "S. aureus")
                           .str.replace("Positive Regulation Of ", "+ ")
                           .str.replace("Regulation Of ", "Reg. ")
                           .str.replace("Interleukin-6 Production", "IL-6 Prod.")
                           .str.replace("Type II Interferon Production", "IFN-II Prod.")
                           .str.replace("Intracellular Signal Transduction", "Signaling")
                           .str.slice(0, 32))
    pw_sub["neglogAdjP"] = -np.log10(np.maximum(pw_sub["adjP"], 1e-12))
    pw_sub = pw_sub.sort_values("OddsRatio", ascending=True)
    y4 = np.arange(len(pw_sub))
    lib_pal = {"GO_Biological_Process_2023": "#2563EB", "KEGG_2021_Human": "#DC2626", "Reactome_2022": "#059669"}
    cols4 = [lib_pal.get(l, "#64748B") for l in pw_sub["Library"]]
    ax4.hlines(y4, 0, pw_sub["OddsRatio"], color="#CBD5E1", lw=2.0)
    ax4.scatter(pw_sub["OddsRatio"], y4, s=pw_sub["HitCount"] * 7.5, c=cols4, edgecolors="black", lw=0.7, zorder=4)
    for i, (_, r) in enumerate(pw_sub.iterrows()):
        ax4.text(r["OddsRatio"] + 0.4, i, f"{int(r['HitCount'])}/{int(r['SetSize'])}", va="center", fontsize=7.6)
    ax4.set_yticks(y4)
    ax4.set_yticklabels(pw_sub["ShortTerm"], fontsize=8.0)
    ax4.set_xlim(0, pw_sub["OddsRatio"].max() + 2.5)
    ax4.set_xlabel("Enrichment Odds Ratio (All adj. P < 10$^{-6}$)")
    ax4.set_title("D. Pathway Enrichment of Candidate Set 1 (n = 289)", loc="left", pad=8)
    leg_h = [mpatches.Patch(color=c, label=k.split("_")[0]) for k, c in lib_pal.items()]
    ax4.legend(handles=leg_h, loc="lower right", frameon=True, title="Library", title_fontsize=8.0, fontsize=7.8)
    ax4.grid(axis="x", alpha=0.2)

    save_both(fig, "Figure2_ML_HubGenes_And_MasterTFs.png")


# ==============================================================================
# FIGURE 3: 17,625-Cell scRNA-seq Atlas, Cell Localization, LR Axes & DPT
# ==============================================================================

def _panel_c_crosstalk(fig, slot):
    """Figure 3C: synovial sender states -> prioritized ligand-receptor pairs -> damaged chondrocyte,
    with a ranked dot panel (communication score, sender support, receptor detection)."""
    import textwrap
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.cm import ScalarMappable

    ccc = pd.read_csv(os.path.join(RES, "scrna/scrna_cell_cell_communication.csv"))
    cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].copy()
    agg = (cc.groupby(["Ligand", "Receptor"])
             .agg(comm_max=("Comm_Score", "max"), comm_sum=("Comm_Score", "sum"),
                  n_send=("Sender", "nunique"), rec_pct=("Rec_Pct", "mean"))
             .reset_index().sort_values("comm_max", ascending=False).reset_index(drop=True))
    agg["Pair"] = agg["Ligand"] + "–" + agg["Receptor"]
    agg.to_csv(os.path.join(RES, "stage3/stage3_crosstalk_pairs.csv"), index=False)
    pairs = agg["Pair"].tolist()

    name_map = {"RA_Syn_Macro": "RA macro", "KOA_Syn_Macro": "KOA macro", "RA_Syn_Tcell": "RA T cell",
                "KOA_Syn_Tcell": "KOA T cell", "RA_Syn_FLS": "RA FLS", "KOA_Syn_FLS": "KOA FLS"}
    cc["Disease"] = np.where(cc["Sender"].str.startswith("RA"), "RA", "KOA")
    cc["Pair"] = cc["Ligand"] + "–" + cc["Receptor"]
    cc = cc[cc["Pair"].isin(pairs)]
    dis_col = {"RA": "#DC2626", "KOA": "#2563EB"}
    _tot = cc.groupby("Sender")["Comm_Score"].sum()
    _ra = sorted([x for x in _tot.index if x.startswith("RA")], key=lambda x: -_tot[x])
    _koa = sorted([x for x in _tot.index if x.startswith("KOA")], key=lambda x: -_tot[x])
    sender_tot = _tot.loc[_ra + _koa]
    senders = list(sender_tot.index)
    pair_tot = cc.groupby("Pair")["Comm_Score"].sum().reindex(pairs)

    sub = slot.subgridspec(1, 3, width_ratios=[2.35, 1.05, 0.30], wspace=0.22)
    axs = fig.add_subplot(sub[0, 0]); axd = fig.add_subplot(sub[0, 1]); axl = fig.add_subplot(sub[0, 2])
    axs.set_xlim(0, 1); axs.set_ylim(0, 1); axs.axis("off"); axd.set_ylim(0, 1)

    gap = 0.012
    def _stack(w):
        span = 1 - gap * (len(w) - 1)
        pos, y = {}, 1.0
        for k, v in w.items():
            h = span * v / sum(w.values()); pos[k] = (y - h, y); y -= h + gap
        return pos
    s_pos = _stack(sender_tot.to_dict())
    p_pos = _stack({p: 0.55 + pair_tot[p] for p in pairs})
    x0, x1, x2 = 0.10, 0.56, 0.86
    s_cur = {k: v[1] for k, v in s_pos.items()}
    p_in = {k: v[1] for k, v in p_pos.items()}

    def _ribbon(xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.36):
        t = np.linspace(0, 1, 90); dx = (xb - xa) / 3.0
        xs = (1-t)**3*xa + 3*(1-t)**2*t*(xa+dx) + 3*(1-t)*t**2*(xb-dx) + t**3*xb
        def ys(a, b):
            return (1-t)**3*a + 3*(1-t)**2*t*a + 3*(1-t)*t**2*b + t**3*b
        from matplotlib.colors import to_rgba
        axs.fill_between(xs, ys(ya0, yb0), ys(ya1, yb1), facecolor=to_rgba(color, alpha),
                         edgecolor=(1, 1, 1, 0.85), linewidth=0.35, zorder=2)

    for _, r in cc.sort_values(["Sender", "Comm_Score"], ascending=[True, False]).iterrows():
        s, p = r["Sender"], r["Pair"]
        hs = (s_pos[s][1] - s_pos[s][0]) * r["Comm_Score"] / sender_tot[s]
        hp = (p_pos[p][1] - p_pos[p][0]) * r["Comm_Score"] / pair_tot[p]
        _ribbon(x0, x1, s_cur[s]-hs, s_cur[s], p_in[p]-hp, p_in[p], dis_col[r["Disease"]])
        s_cur[s] -= hs; p_in[p] -= hp
    p_out = {k: v[1] for k, v in p_pos.items()}
    rec_cur = 1.0
    for _, r in cc.sort_values(["Disease", "Comm_Score"], ascending=[True, False]).iterrows():
        hp = (p_pos[r["Pair"]][1] - p_pos[r["Pair"]][0]) * r["Comm_Score"] / pair_tot[r["Pair"]]
        hr = r["Comm_Score"] / cc["Comm_Score"].sum()
        _ribbon(x1, x2, p_out[r["Pair"]]-hp, p_out[r["Pair"]], rec_cur-hr, rec_cur, dis_col[r["Disease"]], alpha=0.26)
        p_out[r["Pair"]] -= hp; rec_cur -= hr

    for s, (lo, hi) in s_pos.items():
        col = dis_col["RA" if s.startswith("RA") else "KOA"]
        axs.add_patch(mpatches.FancyBboxPatch((x0-0.016, lo), 0.013, hi-lo,
                      boxstyle="round,pad=0.0006,rounding_size=0.006", fc=col, ec="none", zorder=4))
        axs.text(x0-0.022, (lo+hi)/2, name_map.get(s, s.replace("_", " ")), ha="right", va="center",
                 fontsize=8.4, fontweight="bold", color=col)
    for p, (lo, hi) in p_pos.items():
        sub2 = cc[cc["Pair"] == p]
        col = dis_col["RA" if sub2["Disease"].eq("RA").sum() >= sub2["Disease"].eq("KOA").sum() else "KOA"]
        _h = 0.018 + 0.020 * pair_tot[p] / pair_tot.max()
        axs.add_patch(mpatches.FancyBboxPatch((x1-0.008, (lo+hi)/2 - _h/2), 0.016, _h,
                      boxstyle="round,pad=0.0004,rounding_size=0.006", fc=col, ec="white", lw=0.8, zorder=5))
        axs.text(x1 + 0.022, (lo+hi)/2, p, ha="left", va="center", fontsize=8.2, color="#0F172A")
    axs.add_patch(mpatches.FancyBboxPatch((x2, 0.0), 0.02, 1.0,
                  boxstyle="round,pad=0.0006,rounding_size=0.008", fc="#FEF3C7", ec="#D97706", lw=0.9, zorder=3))
    axs.text(x2 + 0.030, 0.5, "Damaged\nchondrocyte", ha="left", va="center", fontsize=8.4,
             fontweight="bold", color="#92400E")

    cmap = LinearSegmentedColormap.from_list("recpct", ["#E0F2FE", "#7DD3FC", "#0369A1"])
    norm = Normalize(vmin=float(agg["rec_pct"].min()), vmax=float(agg["rec_pct"].max()))
    for p in pairs:
        row = agg[agg["Pair"] == p].iloc[0]
        lo, hi = p_pos[p]
        axd.axhline((lo+hi)/2, color="#E2E8F0", lw=0.7, zorder=0)
        axd.scatter(row["comm_max"], (lo+hi)/2, s=45 + 55*(row["n_send"]-1),
                    color=cmap(norm(row["rec_pct"])), edgecolors="white", lw=0.9, zorder=5)
    axd.set_xlim(0.30, 1.32); axd.set_yticks([])
    axd.set_xlabel("Communication score", fontsize=8.4)
    axd.grid(axis="x", alpha=0.25)
    for sp in ("top", "right", "left"):
        axd.spines[sp].set_visible(False)

    sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cax = axl.inset_axes([0.02, 0.62, 0.32, 0.26])
    cb = fig.colorbar(sm, cax=cax); cb.set_label("Receptor+ chondrocytes (%)", fontsize=7.2, labelpad=3)
    cb.ax.tick_params(labelsize=6.8)
    axl.text(0.02, 0.42, "Sender states", fontsize=7.6, fontweight="bold", transform=axl.transAxes)
    for j, k in enumerate([1, 2, 3]):
        axl.scatter([0.10], [0.32 - j*0.070], s=45 + 55*(k-1), color="#334155", transform=axl.transAxes, clip_on=False)
        axl.text(0.24, 0.32 - j*0.070, str(k), fontsize=7.2, va="center", transform=axl.transAxes)
    axl.axis("off")
    axs.set_title("C. Synovial immune-to-chondrocyte crosstalk: six prioritized ligand-receptor pairs",
                  loc="left", pad=6, fontsize=10.6, fontweight="bold")


def make_figure3():
    print("Building Figure 3...")
    cache = pd.read_csv(os.path.join(RES, "scrna/scrna_umap_and_dpt_cache.csv"), index_col=0)
    expr_ct = pd.read_csv(os.path.join(RES, "scrna/scrna_core_genes_by_celltype.csv"), index_col=0)
    ccc = pd.read_csv(os.path.join(RES, "scrna/scrna_cell_cell_communication.csv"))
    func = pd.read_csv(os.path.join(RES, "scrna/scrna_functional_scores.csv"))
    pt_corr = pd.read_csv(os.path.join(RES, "scrna/scrna_pseudotime_correlations.csv")).set_index("Gene")

    fig = plt.figure(figsize=(16.5, 15.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 0.80, 0.86], hspace=0.34, wspace=0.26)

    # Panel A: Harmonypy-Integrated Synovium UMAP (independent of cartilage)
    ax1 = fig.add_subplot(gs[0, 0])
    syn_cache = cache[cache["tissue"] == "Synovium"]
    cts = sorted(syn_cache["cell_type"].unique())
    ct_pal = sns.color_palette("Set2", len(cts))
    for ct, col in zip(cts, ct_pal):
        m = (syn_cache["cell_type"] == ct).values
        clean_ct = ct.replace("_", " ")
        ax1.scatter(syn_cache.loc[m, "UMAP_1"], syn_cache.loc[m, "UMAP_2"], c=[col], s=4.0, alpha=0.72,
                    label=f"{clean_ct} ({m.sum():,})", rasterized=True)
    ax1.set_xlabel("UMAP 1")
    ax1.set_ylabel("UMAP 2")
    ax1.set_title(f"A. Harmonypy Synovium scRNA-seq UMAP ({len(syn_cache):,} cells; Cartilage sep.)", loc="left", pad=8)
    ax1.legend(loc="best", fontsize=7.0, markerscale=3.0, frameon=True, framealpha=0.92)

    # Panel B: Single-Cell Expression Z-Score Heatmap
    ax2 = fig.add_subplot(gs[0, 1])
    genes_b = [g for g in ["SLC39A8", "NFIC", "S100A9", "TFRC", "SELL", "CSF1", "TCF7L1", "BATF", "TLR4", "CD44", "ITGB1", "MMP13"] if g in expr_ct.index]
    hm = expr_ct.loc[genes_b].copy()
    hm.columns = [c.replace("Macrophages_Monocytes", "Macro/Mono").replace("B_Plasma_cells", "B/Plasma").replace("_", " ") for c in hm.columns]
    hm_z = (hm.sub(hm.mean(axis=1), axis=0)).div(hm.std(axis=1) + 1e-8, axis=0)
    sns.heatmap(hm_z, cmap="RdBu_r", center=0, annot=True, fmt=".2f", annot_kws={"size": 7.4},
                linewidths=0.4, linecolor="white", ax=ax2, cbar_kws={"label": "Cell-type Z-score"})
    ax2.set_title("B. Single-Cell Localization of Prioritized Regulators and Effectors", loc="left", pad=8)
    ax2.set_xticklabels(ax2.get_xticklabels(), rotation=32, ha="right", fontsize=8.0)
    ax2.set_yticklabels(ax2.get_yticklabels(), rotation=0, fontsize=8.5, fontweight="bold")

    # Panel C: crosstalk Sankey + ranked dot panel
    _panel_c_crosstalk(fig, gs[1, :])

    # Panels D & E: LOESS-smoothed pseudotime trajectories (split by tissue)
    from statsmodels.nonparametric.smoothers_lowess import lowess

    def _trajectory(ax, df, pt_col, genes, title, rho_key):
        x = df[pt_col].values.astype(float)
        x = (pd.Series(x).rank(method="average").values - 0.5) / len(x)
        edges = np.unique(np.quantile(x, np.linspace(0.0, 1.0, 19)))
        edges[0] -= 1e-9
        edges[-1] += 1e-9
        nb = len(edges) - 1
        centers = 0.5 * (edges[:-1] + edges[1:])
        rng = np.random.default_rng(11)
        for g, col in genes:
            y = df[g].values.astype(float)
            ok = np.isfinite(x) & np.isfinite(y)
            xs, ys = x[ok], y[ok]
            mu = np.full(nb, np.nan)
            blo = np.full(nb, np.nan)
            bhi = np.full(nb, np.nan)
            for _i in range(nb):
                _m = (xs >= edges[_i]) & (xs < edges[_i + 1])
                if _m.sum() >= 15:
                    _v = ys[_m]
                    mu[_i] = _v.mean()
                    _bs = np.array([rng.choice(_v, len(_v), replace=True).mean() for _ in range(200)])
                    blo[_i], bhi[_i] = np.percentile(_bs, [2.5, 97.5])
            _good = np.isfinite(mu)
            _m0, _s0 = np.nanmean(mu), np.nanstd(mu) + 1e-8
            zz = (mu - _m0) / _s0
            zo_lo = (blo - _m0) / _s0
            zo_hi = (bhi - _m0) / _s0
            ax.fill_between(centers[_good], zo_lo[_good], zo_hi[_good], color=col, alpha=0.18, lw=0, zorder=2)
            fo = lowess(zz[_good], centers[_good], frac=0.5, return_sorted=True)
            ax.scatter(centers[_good], zz[_good], s=16, color=col, edgecolors="white", lw=0.6, zorder=3)
            rho = pt_corr.loc[g, rho_key] if (g in pt_corr.index and rho_key in pt_corr.columns) else np.nan
            lab = f"{g} ($\\rho$={rho:+.2f})" if np.isfinite(rho) else g
            ax.plot(fo[:, 0], fo[:, 1], color=col, lw=2.6, zorder=4, label=lab)
        ax.set_xlim(0.0, 1.0)
        ax.set_xlabel("Normalized diffusion pseudotime")
        ax.set_ylabel("Expression trajectory (z-score of bin means)")
        ax.set_title(title, loc="left", pad=8)
        ax.legend(loc="best", ncol=1, frameon=True, fontsize=7.4, handlelength=1.6)
        ax.grid(alpha=0.22)

    ax4 = fig.add_subplot(gs[2, 0])
    mac = cache[cache["cell_type"] == "Macrophages_Monocytes"].dropna(subset=["Macro_DPT"]).copy()
    _trajectory(ax4, mac, "Macro_DPT",
                [("NFIC", "#0F766E"), ("SLC39A8", "#2563EB"), ("S100A9", "#DC2626")],
                "D. Synovial Macrophage Pseudotime (naive to activated)", "Macro_DPT_Rho")

    ax5 = fig.add_subplot(gs[2, 1])
    chon = cache[cache["cell_type"] == "Chondrocytes"].dropna(subset=["Chon_DPT"]).copy()
    _trajectory(ax5, chon, "Chon_DPT",
                [("SLC39A8", "#2563EB"), ("SOX9", "#059669"), ("NFIC", "#0F766E")],
                "E. Chondrocyte Pseudotime (intact to damaged)", "Chon_DPT_Rho")

    save_both(fig, "Figure3_SingleCell_Atlas_And_Trajectories.png")


# ==============================================================================
# FIGURE 4: Asymmetric Bidirectional MR, Multi-Cohort Replication & LocusCompare
# ==============================================================================
def make_figure4():
    print("Building Figure 4...")
    ra_fwd = pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_mr_results.csv")).iloc[0]
    koa_rev = pd.read_csv(os.path.join(RES, "option_a/koa_to_ra_reverse_mr.csv")).iloc[0]
    imm_mr = pd.read_csv(os.path.join(RES, "stage4/stage4_immune_to_disease_mr.csv"))
    rep = pd.read_csv(os.path.join(RES, "option_a/option_a_replication_and_steiger.csv"))

    fig = plt.figure(figsize=(16.2, 12.2))
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.34)

    # Panel A: Disease & Peripheral Immune Two-Sample MR Forest Plot
    ax1 = fig.add_subplot(gs[0, 0])
    forest_rows = [
        (f"RA -> KOA (IVW, {int(ra_fwd['n_snps'])} non-MHC IVs)", ra_fwd["ivw_or"], ra_fwd["ivw_or_l95"], ra_fwd["ivw_or_u95"], ra_fwd["ivw_p"], "#64748B"),
        ("RA -> KOA (Weighted Median)", ra_fwd["wm_or"], np.exp(ra_fwd["wm_beta"] - 1.96*ra_fwd["wm_se"]), np.exp(ra_fwd["wm_beta"] + 1.96*ra_fwd["wm_se"]), ra_fwd["wm_p"], "#94A3B8"),
        (f"KOA -> RA Reverse (IVW, {int(koa_rev['n_snps'])} IVs)", koa_rev["ivw_or"], koa_rev["ivw_or_l95"], koa_rev["ivw_or_u95"], koa_rev["ivw_p"], "#DC2626"),
        ("KOA -> RA Reverse (WM)", koa_rev["wm_or"], np.exp(koa_rev["wm_beta"] - 1.96*koa_rev["wm_se"]), np.exp(koa_rev["wm_beta"] + 1.96*koa_rev["wm_se"]), koa_rev["wm_p"], "#EF4444"),
    ]
    for _, r in imm_mr.iterrows():
        l95 = np.exp(r["IVW_Beta"] - 1.96 * r["IVW_SE"])
        u95 = np.exp(r["IVW_Beta"] + 1.96 * r["IVW_SE"])
        tr = r["Immune_Trait"].replace("ImmMono", "Monocyte Count").replace("ImmLymph", "Lymphocyte Count").replace("ImmNeut", "Neutrophil Count")
        forest_rows.append((f"{tr} -> {r['Outcome']} ({int(r['N_IVs'])} IVs)", r["IVW_OR"], l95, u95, r["IVW_P"], "#2563EB"))

    fdf = pd.DataFrame(forest_rows, columns=["Label", "OR", "L95", "U95", "P", "Color"]).iloc[::-1].reset_index(drop=True)
    y1 = np.arange(len(fdf))
    for i, r in fdf.iterrows():
        ax1.errorbar(r["OR"], i, xerr=[[r["OR"] - r["L95"]], [r["U95"] - r["OR"]]],
                     fmt="o", color=r["Color"], ecolor=r["Color"], elinewidth=1.8, capsize=4, ms=6.5)
        ax1.text(max(r["U95"], 1.38) + 0.03, i, f"OR={r['OR']:.3f}, P={r['P']:.4f}" if r["P"] >= 0.001 else f"OR={r['OR']:.3f}, P={r['P']:.2e}",
                 va="center", fontsize=7.6, fontweight="bold" if r["P"] < 0.05 else "normal",
                 color="#991B1B" if r["P"] < 0.05 else "#334155")
    ax1.axvline(1.0, ls="--", color="#0F172A", lw=1.1)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(fdf["Label"], fontsize=8.2)
    ax1.set_xlim(0.50, 1.85)
    ax1.set_xlabel("Odds Ratio (95% CI)")
    ax1.set_title("A. Bidirectional RA $\\leftrightarrow$ KOA & Leukocyte Count Two-Sample MR", loc="left", pad=8)
    ax1.grid(axis="x", alpha=0.2)

    # Panel B: Multi-Tissue eQTL x Multi-GWAS Replication Matrix for NFIC & SLC39A8
    ax2 = fig.add_subplot(gs[0, 1])
    sub_rep = rep[rep["Gene"].isin(["NFIC", "SLC39A8"])].copy()
    sub_rep["RowKey"] = sub_rep["Gene"] + " | " + sub_rep["eQTL_Tissue"].str.replace("_QTD000216", "").str.replace("_QTD000001", "")
    col_map = {
        "KOA": "KOA\n(550k)",
        "OA_MVP_GCST90476383": "OA MVP\n(168k)",
        "OA_Eur_GCST90134290": "OA Eur\n(398k)",
        "RA": "RA Eur\n(69k)",
        "RA_Ishigaki_Multi": "RA Multi\n(115k)",
    }
    sub_rep["ColKey"] = sub_rep["GWAS_Cohort"].map(col_map)
    row_order = [
        "NFIC | Blood", "NFIC | Mono", "NFIC | MacroIFNg", "NFIC | Fibroblast",
        "SLC39A8 | Blood", "SLC39A8 | Mono", "SLC39A8 | MacroIFNg", "SLC39A8 | MacroNaive",
    ]
    col_order = ["KOA\n(550k)", "OA MVP\n(168k)", "OA Eur\n(398k)", "RA Eur\n(69k)", "RA Multi\n(115k)"]
    sub_rep["Best_OR"] = sub_rep["SMR_OR"]
    sub_rep["Best_P"] = sub_rep["SMR_P"]

    mat_logor = sub_rep.pivot_table(index="RowKey", columns="ColKey", values="Best_OR").reindex(index=row_order, columns=col_order)
    mat_p = sub_rep.pivot_table(index="RowKey", columns="ColKey", values="Best_P").reindex(index=row_order, columns=col_order)
    mat_ch4 = sub_rep.pivot_table(index="RowKey", columns="ColKey", values="Cond_PP.H4").reindex(index=row_order, columns=col_order)
    mat_h3 = sub_rep.pivot_table(index="RowKey", columns="ColKey", values="PP.H3").reindex(index=row_order, columns=col_order)

    annot_txt = pd.DataFrame("", index=row_order, columns=col_order)
    for r in row_order:
        for c in col_order:
            ov, pv, h4, h3 = mat_logor.loc[r, c], mat_p.loc[r, c], mat_ch4.loc[r, c], mat_h3.loc[r, c]
            if pd.notna(ov):
                st = "**" if pv < 0.005 else ("*" if pv < 0.05 else "")
                if pd.notna(h4) and h4 >= 0.75:
                    coloc_s = f"\nH4={h4:.2f}"
                elif pd.notna(h3) and h3 >= 0.50:
                    coloc_s = f"\nH3={h3:.2f}"
                else:
                    coloc_s = ""
                annot_txt.loc[r, c] = f"{ov:.3f}{st}{coloc_s}"
            else:
                annot_txt.loc[r, c] = "NA"

    sns.heatmap(np.log(mat_logor.fillna(1.0)), cmap="RdBu_r", center=0, vmin=-0.15, vmax=0.15,
                annot=annot_txt, fmt="", annot_kws={"size": 7.3}, linewidths=0.8, linecolor="white",
                ax=ax2, cbar_kws={"label": "log(OR) [Single-SNP SMR]"})
    ax2.axhline(4, color="black", lw=2.0)
    ax2.set_xlabel("")
    ax2.set_ylabel("")
    ax2.set_xticklabels(col_order, rotation=0, fontsize=8.2)
    ax2.set_yticklabels(row_order, rotation=0, fontsize=8.2)
    ax2.set_title("B. Multi-Tissue eQTL $\\times$ 5 GWAS SMR (*Nominal P<0.05; H3$\\geq$0.50 / H4$\\geq$0.75)", loc="left", pad=8)

    def load_ld_r2(lead_snp):
        ld_path = os.path.join(DATA, "gwas/ld", f"{lead_snp}_EUR_ld.json")
        r2_map = {lead_snp: 1.0}
        if os.path.exists(ld_path):
            with open(ld_path, "r", encoding="utf-8") as f:
                for item in json.load(f):
                    v2 = item.get("variation2")
                    if v2:
                        r2_map[v2] = max(r2_map.get(v2, 0.0), float(item.get("r2", 0.0)))
        return r2_map

    # Helper for harmonized LocusCompare panel with genuine 1000G EUR LD r^2
    def plot_locuscompare(ax, sym, eq_name, gw_name, lead_snp, title_str):
        eq_df = load_eqtl_locus(sym, eq_name)
        gw_df = load_outcome_locus(sym, gw_name)
        m = match_and_harmonize_locus(eq_df, gw_df)
        rs_col = "rsid_eq" if "rsid_eq" in m.columns else ("rsid" if "rsid" in m.columns else None)
        m["rsid_clean"] = m[rs_col] if rs_col else ""
        m["logP_eq"] = -np.log10(m["p_eq"].clip(lower=1e-300))
        m["logP_gw"] = -np.log10(m["p_gw"].clip(lower=1e-300))
        r2_map = load_ld_r2(lead_snp)
        m["r2"] = m["rsid_clean"].map(r2_map).fillna(0.0)
        m = m.sort_values("r2", ascending=True).copy()
        sc = ax.scatter(m["logP_eq"], m["logP_gw"], c=m["r2"], vmin=0.0, vmax=1.0,
                        cmap="YlOrRd", s=24, alpha=0.82, edgecolors="#334155", lw=0.25)
        lead_row = m[m["rsid_clean"] == lead_snp]
        if not lead_row.empty:
            lx, ly = lead_row["logP_eq"].values[0], lead_row["logP_gw"].values[0]
            ax.scatter(lx, ly, marker="D", s=95, c="#7C3AED", edgecolors="black", lw=1.0, zorder=6)
            ax.annotate(lead_snp, xy=(lx, ly), xytext=(max(lx - 1.45, 0.35), ly + 0.45),
                        fontsize=8.3, fontweight="bold", color="#5B21B6",
                        arrowprops=dict(arrowstyle="->", color="#5B21B6", lw=1.0))
        cbar_lc = fig.colorbar(sc, ax=ax, fraction=0.042, pad=0.02)
        cbar_lc.set_label(f"1000G EUR LD $r^2$ (Lead: {lead_snp})", fontsize=7.6)

        rrow = rep[(rep["Gene"] == sym) & (rep["eQTL_Tissue"] == eq_name) & (rep["GWAS_Cohort"] == gw_name)].iloc[0]
        if pd.notna(rrow["Cond_PP.H4"]):
            coloc_line = f"PP.H3={rrow['PP.H3']:.3f} | Cond. PP.H4={rrow['Cond_PP.H4']:.3f}"
        else:
            coloc_line = f"PP.H3={rrow['PP.H3']:.3f} | PP.H4={rrow['PP.H4']:.3f} (Low Power)"
        subtitle_txt = (
            f"{len(m):,} harmonized shared SNPs\n"
            f"SMR OR={rrow['SMR_OR']:.3f} (nominal P={rrow['SMR_P']:.4f})\n"
            f"{coloc_line}\n"
            f"Steiger P={rrow['Steiger_P']:.2e}"
        )
        ax.text(0.03, 0.96, subtitle_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CBD5E1", alpha=0.92))
        ax.set_xlabel("eQTL -log$_{10}$(P)")
        ax.set_ylabel("Knee OA GWAS -log$_{10}$(P)")
        ax.set_title(title_str, loc="left", pad=8)
        ax.grid(alpha=0.2)

    ax3 = fig.add_subplot(gs[1, 0])
    plot_locuscompare(
        ax3, "NFIC", "Blood", "KOA", "rs75107868",
        "C. LocusCompare: NFIC Whole Blood eQTL vs Knee OA"
    )

    ax4 = fig.add_subplot(gs[1, 1])
    plot_locuscompare(
        ax4, "SLC39A8", "Blood", "KOA", "rs35651507",
        "D. LocusCompare: SLC39A8 Whole Blood eQTL vs Knee OA"
    )

    save_both(fig, "Figure4_Genetic_Causality_MR_SMR_Coloc.png")


# ==============================================================================
# FIGURE 5: Option A Trajectory, Dual-Compartment ECM Coupling, ROC & DCA
# ==============================================================================
def make_figure5():
    print("Building Figure 5...")
    expr_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    meta_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
    sub_oa = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
    imm_c = pd.read_csv(os.path.join(RES, "option_a/option_a_immune_correlations.csv"), index_col=0)
    ecm_c = pd.read_csv(os.path.join(RES, "option_a/option_a_cartilage_ecm_correlations.csv"), index_col=0)

    val_ra = pd.read_csv(os.path.join(RES, "stage1/val_ra_gse77298_expr.csv.gz"), index_col=0)
    meta_ra = pd.read_csv(os.path.join(RES, "stage1/val_ra_gse77298_meta.csv")).set_index("GSM")
    val_oa = pd.read_csv(os.path.join(RES, "stage1/val_oa_gse82107_expr.csv.gz"), index_col=0)
    meta_oa = pd.read_csv(os.path.join(RES, "stage1/val_oa_gse82107_meta.csv")).set_index("GSM")
    val_cart_raw = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_expr.csv.gz"), index_col=0)
    meta_cart = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_meta.csv")).set_index("GSM")
    val_cart = combat_batch_correct(val_cart_raw, meta_cart.loc[val_cart_raw.columns, "platform"].values, group=None)

    fig = plt.figure(figsize=(16.0, 12.0))
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.32)

    # Panel A: GSE89408 7-Stage Step-Inflection Trajectory with Error Bars (Mean +- SEM)
    ax1 = fig.add_subplot(gs[0, 0])
    stage_lbl = meta_r.loc[expr_r.columns, "group_detail"].copy()
    for g, r in sub_oa.iterrows():
        if g in stage_lbl.index:
            stage_lbl.loc[g] = r["KOA_Subtype"]
    stages = ["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "Arthralgia", "UA", "RA_early", "RA_established"]
    short_st = ["Normal\n(n=28)", "Low-KOA\n(n=10)", "High-KOA\n(n=12)", "Arthralgia\n(n=10)", "UA\n(n=6)", "RA-Early\n(n=57)", "RA-Est\n(n=95)"]
    x = np.arange(len(stages))
    nfic_m = [expr_r.loc["NFIC", stage_lbl == s].mean() for s in stages]
    nfic_se = [expr_r.loc["NFIC", stage_lbl == s].std() / np.sqrt((stage_lbl == s).sum()) for s in stages]
    slc_m = [expr_r.loc["SLC39A8", stage_lbl == s].mean() for s in stages]
    slc_se = [expr_r.loc["SLC39A8", stage_lbl == s].std() / np.sqrt((stage_lbl == s).sum()) for s in stages]

    ax1.errorbar(x, nfic_m, yerr=nfic_se, marker="o", ms=7, lw=2.4, capsize=4, color="#1D4ED8", label="NFIC (log$_2$ normalized expr.)")
    ax1.errorbar(x, slc_m, yerr=slc_se, marker="^", ms=7.5, lw=2.4, capsize=4, color="#DC2626", label="SLC39A8 (log$_2$ normalized expr.)")
    _rng5 = np.random.default_rng(7)
    for _j, _s in enumerate(stages):
        _v1 = expr_r.loc["NFIC", stage_lbl == _s].values
        _v2 = expr_r.loc["SLC39A8", stage_lbl == _s].values
        if len(_v1):
            ax1.scatter(_j + _rng5.uniform(-0.17, 0.17, len(_v1)), _v1, s=7, color="#1D4ED8",
                        alpha=0.28, lw=0, zorder=2)
        if len(_v2):
            ax1.scatter(_j + _rng5.uniform(-0.17, 0.17, len(_v2)), _v2, s=7, color="#DC2626",
                        alpha=0.28, lw=0, zorder=2)
    ax1.axvspan(1.5, 2.5, color="#FEF3C7", alpha=0.6, label="KOA Inflammatory Inflection")
    ax1.annotate("NFIC collapse:\n7.96 $\\rightarrow$ 5.72\n(MWU P = 0.0033)", xy=(2, 5.72), xytext=(0.45, 4.35),
                 fontsize=7.8, fontweight="bold", color="#1E3A8A",
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#1D4ED8", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#1D4ED8", lw=1.0))
    ax1.annotate("SLC39A8 surge:\n3.15 $\\rightarrow$ 4.17 $\\rightarrow$ 5.43\n(MWU P = 0.0062)", xy=(2, 4.17), xytext=(3.15, 2.55),
                 fontsize=7.8, fontweight="bold", color="#991B1B",
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#DC2626", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.0))
    ax1.set_xticks(x)
    ax1.set_xticklabels(short_st, fontsize=8.0)
    ax1.set_ylim(2.0, 9.0)
    ax1.set_ylabel("Mean Synovial Expression (log$_2$ scale, $\\pm$ SEM)")
    ax1.set_title("A. Step Inflection of NFIC & SLC39A8 Across Synovial Continuum", loc="left", pad=8)
    ax1.legend(loc="upper right", frameon=True, fontsize=8.0)
    ax1.grid(alpha=0.22)

    # Panel B: Dual-Compartment Correlation Heatmap (Synovium ssGSEA + Cartilage ECM)
    ax2 = fig.add_subplot(gs[0, 1])
    imm_sel = imm_c.iloc[:8].copy()
    ecm_sel = ecm_c.loc[[m for m in ["SOX9", "MMP13", "ADAMTS5", "COL2A1", "MMP3", "ACAN"] if m in ecm_c.index]].copy()
    imm_sel.index = ["Syn: " + i.replace("_signature", " sig.").replace("_FLS_THY1", " FLS") for i in imm_sel.index]
    ecm_sel.index = ["Cart: " + i for i in ecm_sel.index]
    comb_r = pd.concat([imm_sel[["NFIC_r", "SLC39A8_r"]], ecm_sel[["NFIC_r", "SLC39A8_r"]]])
    comb_p = pd.concat([imm_sel[["NFIC_P", "SLC39A8_P"]], ecm_sel[["NFIC_P", "SLC39A8_P"]]])
    comb_r.columns = ["NFIC (r)", "SLC39A8 (r)"]
    annot_c = comb_r.copy().astype(str)
    for idx_r in comb_r.index:
        for col_n, p_col in [("NFIC (r)", "NFIC_P"), ("SLC39A8 (r)", "SLC39A8_P")]:
            rv = comb_r.loc[idx_r, col_n]
            pv = comb_p.loc[idx_r, p_col]
            st = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
            annot_c.loc[idx_r, col_n] = f"{rv:+.2f}{st}"
    sns.heatmap(comb_r, cmap="RdBu_r", center=0, vmin=-0.9, vmax=0.9, annot=annot_c, fmt="",
                annot_kws={"size": 7.8}, linewidths=0.5, linecolor="white", ax=ax2,
                cbar_kws={"label": "Pearson r"})
    ax2.axhline(len(imm_sel), color="black", lw=2.0)
    ax2.set_title("B. Synovial Immune (GSE89408) & Cartilage ECM Coupling (GSE114007)", loc="left", pad=8)
    ax2.set_xticklabels(ax2.get_xticklabels(), fontsize=8.8, fontweight="bold")
    ax2.set_yticklabels(ax2.get_yticklabels(), fontsize=8.0)

    # Panel C: Composition-adjusted effect sizes (immune deconvolution covariates)
    ax3 = fig.add_subplot(gs[1, 0])
    comp = pd.read_csv(os.path.join(RES, "hardening/composition_sensitivity.csv"))
    order = [("High_Inflam_vs_Low_Inflam_KOA", "NFIC"),
             ("High_Inflam_vs_Low_Inflam_KOA", "SLC39A8"),
             ("RA_vs_Normal", "NFIC"),
             ("RA_vs_Normal", "SLC39A8")]
    ylab = ["High vs low KOA" + "\n" + "NFIC", "High vs low KOA" + "\n" + "SLC39A8",
            "RA vs normal" + "\n" + "NFIC", "RA vs normal" + "\n" + "SLC39A8"]
    ypos = np.arange(len(order))[::-1]
    x_lo = min((comp.beta_unadj - 1.96 * comp.se_unadj).min(), (comp.beta_adj4 - 1.96 * comp.se_adj4).min())
    x_hi = max((comp.beta_unadj + 1.96 * comp.se_unadj).max(), (comp.beta_adj4 + 1.96 * comp.se_adj4).max())
    for yp, (c, g), lb in zip(ypos, order, ylab):
        r = comp[(comp.contrast == c) & (comp.gene == g)].iloc[0]
        ax3.errorbar([r.beta_unadj], [yp + 0.17], xerr=[1.96 * r.se_unadj], fmt="o", ms=7.0,
                     color="#94A3B8", ecolor="#94A3B8", capsize=3, lw=1.4, zorder=3,
                     label="Unadjusted" if yp == ypos[0] else None)
        ax3.errorbar([r.beta_adj4], [yp - 0.17], xerr=[1.96 * r.se_adj4], fmt="s", ms=6.5,
                     color="#DC2626", ecolor="#DC2626", capsize=3, lw=1.4, zorder=3,
                     label="Adjusted for immune fractions" if yp == ypos[0] else None)
        ax3.text(x_hi + 0.12, yp, ("P < 1e-15" if r.p_adj4 < 1e-15 else "P = " + format(r.p_adj4, ".3g")), va="center", fontsize=7.6, color="#7F1D1D")
    ax3.axvline(0, color="black", lw=1.0, ls=":")
    ax3.set_yticks(ypos)
    ax3.set_yticklabels(ylab, fontsize=7.8)
    ax3.set_xlim(x_lo - 0.35, x_hi + 0.95)
    ax3.set_xlabel("Regression coefficient on group (log$_2$ expression units, 95% CI)")
    ax3.set_title("C. Association Survives Immune-Composition Adjustment", loc="left", pad=8)
    ax3.legend(loc="lower left", frameon=True, fontsize=7.4)
    ax3.grid(alpha=0.22, axis="x")

    # Panel D: Within-cell-type single-cell contrasts (composition-free)
    ax4 = fig.add_subplot(gs[1, 1])
    sc = pd.read_csv(os.path.join(RES, "hardening/scrna_within_celltype.csv"))
    picks = [("NFIC", "FLS_Fibroblasts", "NFIC  |  FLS"),
             ("NFIC", "T_cells", "NFIC  |  T cells"),
             ("SLC39A8", "Macrophages_Monocytes", "SLC39A8  |  Macrophages"),
             ("SLC39A8", "FLS_Fibroblasts", "SLC39A8  |  FLS")]
    yy = np.arange(len(picks))[::-1]
    for yp, (g, ct, lab) in zip(yy, picks):
        r = sc[(sc.gene == g) & (sc.cell_type == ct)].iloc[0]
        ax4.plot([r.mean_KOA, r.mean_RA], [yp, yp], color="#CBD5E1", lw=3.0, zorder=1)
        ax4.scatter([r.mean_KOA], [yp], s=60, color="#0EA5E9", zorder=3,
                    label="KOA" if yp == yy[0] else None)
        ax4.scatter([r.mean_RA], [yp], s=60, color="#DC2626", zorder=3,
                    label="RA" if yp == yy[0] else None)
        star = "***" if r.p < 0.001 else ("**" if r.p < 0.01 else ("*" if r.p < 0.05 else "ns"))
        xt = max(r.mean_RA, r.mean_KOA) + 0.045
        ax4.text(xt, yp, "AUC=" + format(r.auc_RA_vs_KOA, ".2f") + " " + star, va="center", fontsize=7.2)
    ax4.set_yticks(yy)
    ax4.set_yticklabels([p[2] for p in picks], fontsize=7.8)
    ax4.set_xlim(-0.05, 1.45)
    ax4.set_xlabel("Mean log-normalised expression per cell")
    ax4.set_title("D. Cell-Intrinsic Lineage Contrasts (scRNA-seq)", loc="left", pad=8)
    ax4.legend(loc="lower right", frameon=True, fontsize=7.6)
    ax4.grid(alpha=0.22, axis="x")

    save_both(fig, "Figure5_OptionA_Trajectory_ECM_ExternalVal.png")


# ==============================================================================
# FIGURE 6: AlphaFold Domains, Vina Virtual Screening, QED Quadrant & PyMOL 3D
# ==============================================================================
def make_figure6():
    print("Building Figure 6...")
    vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))
    dist_mat = pd.read_csv(os.path.join(RES, "docking/slc39a8_pore_residue_distances.csv"))
    occ = pd.read_csv(os.path.join(RES, "md/analysis/contact_occupancy_statistics.csv"))
    dyn = pd.read_csv(os.path.join(RES, "md/analysis/md_dynamics_statistics.csv"))

    fig = plt.figure(figsize=(15.8, 12.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.02], hspace=0.34, wspace=0.30)

    def cat_color(c):
        if "S100A9" in c:
            return "#DC2626"
        if "NSAID" in c:
            return "#EA580C"
        if "DMARD" in c or "JAKi" in c:
            return "#1D4ED8"
        if "Chelator" in c:
            return "#7C3AED"
        return "#059669"

    # Panel A: binding affinity vs QED Pareto frontier
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.axvspan(7.2, 8.85, ymin=(0.70 - 0.08) / (0.96 - 0.08), ymax=1.0, color="#DCFCE7", alpha=0.75,
                label="Optimal Drug-Like Window")
    ax1.axvline(7.2, ls="--", color="#15803D", lw=1.0)
    ax1.axhline(0.70, ls="--", color="#15803D", lw=1.0)
    c_cols = [cat_color(c) for c in vina["Category"]]
    ax1.scatter(-vina["Vina_Affinity_kcal"], vina["QED"], c=c_cols,
                s=vina["Ligand_Efficiency"] * 180 + 25, alpha=0.82, edgecolors="black", lw=0.6)
    q_offsets = {
        "Meloxicam": (5.55, 0.90), "Paquinimod": (5.20, 0.80), "Upadacitinib": (5.10, 0.71),
        "Celecoxib": (7.95, 0.85), "Tasquinimod": (7.95, 0.68), "Sulfasalazine": (7.95, 0.56),
        "Deferasirox": (7.95, 0.45), "Methotrexate": (7.95, 0.25),
        "Doxycycline": (5.05, 0.36), "TPEN": (5.15, 0.24),
    }
    for nm, (tx, ty) in q_offsets.items():
        row = vina[vina["Name"] == nm]
        if not row.empty:
            r0 = row.iloc[0]
            px, py = -r0["Vina_Affinity_kcal"], r0["QED"]
            ax1.annotate(nm, xy=(px, py), xytext=(tx, ty), fontsize=7.6,
                         ha="left" if tx > px else "right", va="center",
                         fontweight="bold" if nm in ("Tasquinimod", "Meloxicam", "Celecoxib", "Sulfasalazine", "Deferasirox") else "normal",
                         bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#CBD5E1", lw=0.6, alpha=0.90),
                         arrowprops=dict(arrowstyle="-", color="#475569", lw=0.75, shrinkB=4))
    ax1.set_xlim(3.3, 9.25)
    ax1.set_ylim(0.08, 0.96)
    ax1.set_xlabel("Binding Strength |$-\\Delta G$| (kcal/mol)")
    ax1.set_ylabel("Quantitative Estimate of Drug-likeness (QED)")
    ax1.set_title("A. Affinity vs Drug-Likeness Pareto Frontier (42 Compounds)", loc="left", pad=8)
    ax1.legend(loc="lower left", frameon=True, fontsize=7.6)
    ax1.grid(alpha=0.2)

    # Panel B: contact-distance heatmap across canonical pore residues
    ax2 = fig.add_subplot(gs[0, 1])
    keep_res = ["Cys310", "Asp311", "His314", "Asn315", "Glu343", "His347", "Glu348", "Asp351", "Asp410", "Glu414"]
    hm_d = dist_mat.set_index("Name")[keep_res].copy()
    hm_d.index = [n.replace("Epigallocatechin gallate", "EGCG") for n in hm_d.index]
    sns.heatmap(hm_d, cmap="YlGnBu_r", vmin=2.6, vmax=6.5, annot=True, fmt=".1f",
                annot_kws={"size": 7.4}, linewidths=0.45, linecolor="white", ax=ax2,
                cbar_kws={"label": r"Min Heavy-Atom Distance ($\mathrm{\AA}$)"})
    ax2.set_title("B. 3D Contact Profiling Across Canonical ZIP8 Pore Residues", loc="left", pad=8)
    ax2.set_xticklabels(ax2.get_xticklabels(), rotation=28, ha="right", fontsize=8.2, fontweight="bold")
    ax2.set_yticklabels(ax2.get_yticklabels(), rotation=0, fontsize=7.8)

    # Panel C: PyMOL pore-occlusion poses
    ax3 = fig.add_subplot(gs[1, 0])
    pymol_img = mpimg.imread(os.path.join(RES, "docking/pymol_slc39a8_pore_docking.png"))
    ax3.imshow(pymol_img)
    ax3.axis("off")
    ax3.set_title("C. 3D Pore-Occlusion Poses in the SLC39A8 Vestibule (PyMOL)", loc="left", pad=8)

    # Panel D: explicit-membrane gate occupancy across two replicas
    ax4 = fig.add_subplot(gs[1, 1])
    ligands = ["Tasquinimod", "Meloxicam", "Deferasirox"]
    disp = {"Tasquinimod": "#1D4ED8", "Meloxicam": "#DC2626", "Deferasirox": "#047857"}
    xpos = np.arange(len(ligands))
    w = 0.36
    for k, rep in enumerate([1, 2]):
        vals, elo, ehi = [], [], []
        for lig in ligands:
            row = occ[(occ.ligand == lig) & (occ.replica == rep) & (occ.threshold == 2)].iloc[0]
            vals.append(row.fraction)
            elo.append(row.fraction - row.wilson_lo)
            ehi.append(row.wilson_hi - row.fraction)
        ax4.bar(xpos + (k - 0.5) * w, vals, width=w, color=[disp[l] for l in ligands],
                alpha=0.95 if rep == 1 else 0.52, hatch=None if rep == 1 else "//",
                edgecolor="white", lw=0.8, yerr=[elo, ehi], capsize=3,
                error_kw=dict(lw=1.0, ecolor="#334155"), label=f"Replica {rep}")
    _lbls = []
    for j, lig in enumerate(ligands):
        d1 = dyn[(dyn.ligand == lig) & (dyn.replica == 1)]["dist_mean"].values[0]
        d2 = dyn[(dyn.ligand == lig) & (dyn.replica == 2)]["dist_mean"].values[0]
        _lbls.append(f"{lig}\n{d1:.2f} / {d2:.2f} nm")
    ax4.set_xticks(xpos)
    ax4.set_xticklabels(_lbls, fontsize=8.6, fontweight="bold")
    ax4.set_xlabel("mean ligand-to-pore distance, Replica 1 / Replica 2", fontsize=8.2)
    ax4.set_ylim(0, 0.50)
    ax4.set_ylabel("Fraction of frames with $\\geq$2 canonical pore contacts")
    ax4.set_title("D. Membrane-Dynamics Gate Occupancy (2 x 20 ns)", loc="left", pad=8)
    ax4.legend(loc="upper right", frameon=True, fontsize=7.8)
    ax4.grid(axis="y", alpha=0.2)
    ax4.annotate("only Tasquinimod holds the gate", xy=(0.0, 0.38), xytext=(0.55, 0.44),
                 fontsize=8.0, fontweight="bold", color="#1E3A8A",
                 arrowprops=dict(arrowstyle="->", color="#1D4ED8", lw=1.0))

    save_both(fig, "Figure6_SLC39A8_Structural_VirtualScreening.png")




# ==============================================================================
# FIGURE 7: Cross-Species Perturbation Validation of the Two Parallel Arms
# ==============================================================================
def make_figure7():
    print("Building Figure 7...")
    s23 = pd.read_csv(os.path.join(RES, "perturbation/Table_S23_core_gene_perturbation.csv"))
    adz = s23[s23["Contrast"].str.startswith("Ad-Zip8")].set_index("Gene")
    il1 = s23[s23["Contrast"].str.startswith("IL-1beta")].set_index("Gene")
    genes = [g for g in ["MMP3", "MMP13", "ADAMTS5", "SLC39A8", "TLR4", "CEBPB", "SPP1",
                         "COL2A1", "ACAN", "SOX9", "TCF7L1", "NFIC", "KLF4", "MTF1", "S100A9"] if g in adz.index]

    fig = plt.figure(figsize=(16.6, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.12], wspace=0.62)

    def _bars(ax, df, title, note):
        sub = df.loc[genes].copy().sort_values("log2FC")
        y = np.arange(len(sub))
        cols = ["#DC2626" if v > 0 else "#2563EB" for v in sub["log2FC"]]
        for i, (g, r) in enumerate(sub.iterrows()):
            if not r["Significant_FDR_0.05"]:
                cols[i] = "#94A3B8"
        ax.barh(y, sub["log2FC"], color=cols, alpha=0.9, height=0.68)
        ax.axvline(0, color="black", lw=1.0)
        for i, (g, r) in enumerate(sub.iterrows()):
            st = "***" if r["FDR_BH"] < 0.001 else ("**" if r["FDR_BH"] < 0.01 else ("*" if r["FDR_BH"] < 0.05 else "ns"))
            xoff = 0.12 if r["log2FC"] >= 0 else -0.12
            ax.text(r["log2FC"] + xoff, i, st, va="center", ha="left" if r["log2FC"] >= 0 else "right",
                    fontsize=7.4, color="#334155")
        ax.set_yticks(y)
        ax.set_yticklabels(sub.index, fontsize=8.4, fontweight="bold")
        for lab in ax.get_yticklabels():
            if lab.get_text() == "NFIC":
                lab.set_color("#0F766E")
        ax.set_xlabel("log$_2$ fold change")
        ax.set_title(title, loc="left", pad=8)
        ax.text(0.99, 0.02, note, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.4,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", lw=0.7))
        ax.grid(axis="x", alpha=0.2)

    ax1 = fig.add_subplot(gs[0, 0])
    _bars(ax1, adz, "A. Forced Slc39a8 Overexpression (Ad-Zip8)", "Mmp3 +5.99, Mmp13 +4.41, Adamts5 +1.52\nNfic unchanged (P = 0.796)")
    ax2 = fig.add_subplot(gs[0, 1])
    _bars(ax2, il1, "B. IL-1$\\beta$ Challenge", "Slc39a8 up and Nfic down\nsimultaneous switch")

    ax3 = fig.add_subplot(gs[0, 2])
    shared = [g for g in genes if g in adz.index and g in il1.index]
    xv = adz.loc[shared, "log2FC"].values
    yv = il1.loc[shared, "log2FC"].values
    sig = (adz.loc[shared, "Significant_FDR_0.05"].values) | (il1.loc[shared, "Significant_FDR_0.05"].values)
    ax3.scatter(xv[~sig], yv[~sig], s=42, color="#94A3B8", edgecolors="black", lw=0.6, label="Not significant")
    ax3.scatter(xv[sig], yv[sig], s=52, color="#7C3AED", alpha=0.85, edgecolors="black", lw=0.6, label="FDR < 0.05")
    lim = (-1.6, 6.6)
    ax3.plot(lim, lim, ls=":", color="#64748B", lw=1.0, label="y = x")
    ax3.axhline(0, color="#CBD5E1", lw=0.9)
    ax3.axvline(0, color="#CBD5E1", lw=0.9)
    off = {"NFIC": (10, -14), "SLC39A8": (-8, 12), "MMP3": (-10, 10), "MMP13": (-30, -8),
           "ADAMTS5": (8, 10), "ACAN": (10, -12), "COL2A1": (10, 10)}
    _label_genes = {"NFIC", "SLC39A8", "MMP3", "MMP13", "ADAMTS5", "ACAN", "COL2A1"}
    for g, xi, yi in zip(shared, xv, yv):
        if g not in _label_genes:
            continue
        dx, dy = off.get(g, (7, 7))
        ax3.annotate(g, xy=(xi, yi), xytext=(dx, dy), textcoords="offset points", fontsize=7.8,
                     fontweight="bold" if g in ("NFIC", "SLC39A8") else "normal",
                     color="#0F766E" if g == "NFIC" else "#0F172A")
    ax3.set_xlim(*lim)
    ax3.set_ylim(*lim)
    ax3.set_xlabel("log$_2$FC (Ad-Zip8 vs Ad-null)")
    ax3.set_ylabel("log$_2$FC (IL-1$\\beta$ vs untreated)")
    ax3.set_title("C. The Two Arms Are Dissociable", loc="left", pad=8)
    ax3.legend(loc="lower right", frameon=True, fontsize=7.4)
    ax3.grid(alpha=0.2)

    save_both(fig, "Figure7_Perturbation_TwoArms.png")


# ==============================================================================
# SUPPLEMENTARY FIGURE S9: AlphaFold2 confidence and Vina ranking (moved from Fig 6)
# ==============================================================================
def make_supp_figure9():
    print("Building Supplementary Figure S9...")
    vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))
    parser = PDBParser(QUIET=True)
    fig = plt.figure(figsize=(15.5, 5.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.30)

    ax1 = fig.add_subplot(gs[0, 0])
    s_slc = parser.get_structure("slc", os.path.join(RES, "option_a/SLC39A8_Q9C0K1_AF.pdb"))[0]
    res_slc = [r for r in list(s_slc.get_chains())[0].get_residues() if "CA" in r]
    ax1.plot([r.id[1] for r in res_slc], [r["CA"].get_bfactor() for r in res_slc],
             color="#DC2626", lw=1.7, label="SLC39A8 (ZIP8 TM-core pLDDT=90.4)")
    s_nfic = parser.get_structure("nfic", os.path.join(RES, "option_a/NFIC_P08651_AF.pdb"))[0]
    res_nfic = [r for r in list(s_nfic.get_chains())[0].get_residues() if "CA" in r]
    ax1.plot([r.id[1] for r in res_nfic], [r["CA"].get_bfactor() for r in res_nfic],
             color="#1D4ED8", lw=1.5, alpha=0.85, label="NFIC (MH1=85.6 vs C-term TAD=43.1)")
    ax1.axvspan(224, 296, color="#FEF3C7", alpha=0.55, label="Disordered gate 224-296")
    ax1.axvspan(254, 262, color="#FDE68A", alpha=0.85, label="Lowest-confidence core 254-262")
    ax1.axvspan(310, 414, color="#E0F2FE", alpha=0.55, label="ZIP8 pore vestibule 310-414")
    ax1.axhline(70, ls="--", color="#64748B", lw=1.0)
    ax1.set_xlim(1, 510)
    ax1.set_ylim(20, 102)
    ax1.set_xlabel("Residue Index (aa)")
    ax1.set_ylabel("AlphaFold2 pLDDT Confidence")
    ax1.set_title("A. AlphaFold2 Structural Druggability Profiles", loc="left", pad=8)
    ax1.legend(loc="lower left", frameon=True, fontsize=7.2)
    ax1.grid(alpha=0.2)

    ax2 = fig.add_subplot(gs[0, 1])
    sel_b = pd.concat([vina.head(15), vina[vina["Name"].isin(["Doxycycline", "TPEN", "D-penicillamine"])]]).drop_duplicates("Name")
    sel_b = sel_b.sort_values("Vina_Affinity_kcal", ascending=False).copy()
    sel_b["PlotName"] = sel_b["Name"].replace({"Epigallocatechin gallate": "EGCG"})
    y2 = np.arange(len(sel_b))
    def _cat_color(c):
        if "S100A9" in c:
            return "#DC2626"
        if "NSAID" in c:
            return "#EA580C"
        if "DMARD" in c or "JAKi" in c:
            return "#1D4ED8"
        if "Chelator" in c:
            return "#7C3AED"
        return "#059669"
    bcols = ["#64748B" if n in ("Doxycycline", "TPEN", "D-penicillamine") else _cat_color(c)
             for n, c in zip(sel_b["Name"], sel_b["Category"])]
    ax2.barh(y2, -sel_b["Vina_Affinity_kcal"], color=bcols, alpha=0.88, height=0.68)
    ax2.axvline(6.276, ls="--", color="#475569", lw=1.1, label="TPEN ref. (6.28)")
    for i, (_, r) in enumerate(sel_b.iterrows()):
        ax2.text(-r["Vina_Affinity_kcal"] + 0.08, i, f"{r['Vina_Affinity_kcal']:.2f}", va="center", fontsize=7.2)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(sel_b["PlotName"], fontsize=7.9)
    ax2.set_xlim(0, 11.4)
    ax2.set_xlabel("Docking Score |$-\\Delta G$| (kcal/mol, AutoDock Vina v1.2.5)")
    ax2.set_title("B. Top Pore Candidates vs Reference Controls", loc="left", pad=8)
    leg_b = [mpatches.Patch(color=c, label=l) for c, l in [
        ("#DC2626", "S100A9 Inhib."), ("#EA580C", "NSAID/COX-2"), ("#1D4ED8", "DMARD/JAKi"),
        ("#7C3AED", "Chelator"), ("#059669", "Natural"), ("#64748B", "Control")]]
    ax2.legend(handles=leg_b, loc="lower right", frameon=True, fontsize=6.9)
    ax2.grid(axis="x", alpha=0.2)

    out = os.path.join(ROOT, "supplementary_materials", "FigureS9_AlphaFold_Vina_Ranking.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved 300 DPI figure: {out}")

if __name__ == "__main__":
    for fn in (make_figure1, make_figure2, make_figure3, make_figure4, make_figure5, make_figure6, make_figure7, make_supp_figure9):
        try:
            fn()
        except Exception as exc:
            print(f"[WARN] {fn.__name__} failed: {type(exc).__name__}: {exc}")
    print("figure pass complete")
