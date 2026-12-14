
import os, sys, json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import seaborn as sns

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
RES = os.path.join(ROOT, "results")
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "manuscript_figures")
ART = os.path.join(ROOT, "figures", "_artifact_mirror")
TIF = os.path.join(ROOT, "submission_package", "02_Figures")

import nature_style as ns
from nature_style import hull
MM = ns.MM
W = 180 * MM
ns.apply_style()
C = ns.C
LG = 4.9


def ax_at(fig, x, y, w, h):
    return fig.add_axes([x, y, w, h])




def _shap_panel(ax, ax2, n_show=12):
    """SHAP beeswarm for the exact LASSO model used for feature selection."""
    from matplotlib.colors import Normalize
    shap = pd.read_csv(os.path.join(RES, "stage3/stage3_shap_lasso_ra_vs_normal.csv"), index_col=0)
    summ = pd.read_csv(os.path.join(RES, "stage3/stage3_shap_summary.csv")).set_index("gene")
    expr = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    summ = summ[summ["coef"].abs() > 1e-8].sort_values("mean_abs_shap", ascending=False)
    genes = summ.index[:n_show].tolist()
    X = expr.loc[genes, shap.index].T.values.astype(float)
    Z = (X - X.mean(0)) / (X.std(0) + 1e-8)
    rng = np.random.default_rng(7)
    order = genes[::-1]
    norm = Normalize(vmin=-2.2, vmax=2.2)
    for k, g in enumerate(order):
        sv = shap[g].values
        ax.scatter(sv, k + rng.uniform(-0.24, 0.24, len(sv)), c=Z[:, genes.index(g)],
                   cmap="coolwarm", norm=norm, s=1.6, lw=0, alpha=0.9, rasterized=True, zorder=3)
    ax.axvline(0, color="#7C848C", lw=0.5, zorder=1)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=4.8)
    for t in ax.get_yticklabels():
        if t.get_text() in ("S100A9", "SLC39A8"):
            t.set_fontweight("bold")
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("SHAP value (RA-like vs normal)")
    ns.soft_grid(ax, "x")
    cax = ax.inset_axes([0.58, 1.035, 0.36, 0.032])
    cb = ax.figure.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="coolwarm"), cax=cax,
                            orientation="horizontal")
    cb.set_label("feature value (z)", fontsize=3.7, labelpad=0.5)
    cb.ax.tick_params(labelsize=3.5, length=1.0, width=0.3, pad=1)
    cb.ax.xaxis.set_ticks([-2, 0, 2])
    cb.outline.set_linewidth(0.3)
    v = summ.loc[order, "mean_abs_shap"].values
    ax2.barh(range(len(order)), v, height=0.62, color="#4C6E8A", alpha=0.85, lw=0)
    ax2.set_yticks([])
    ax2.set_ylim(-0.7, len(order) - 0.3)
    ax2.set_xlim(0, v.max() * 1.12)
    ax2.set_xlabel("mean |SHAP|", fontsize=3.9, labelpad=1)
    ax2.tick_params(labelsize=3.6, length=1.2, width=0.35, pad=1)
    for s in ("top", "right", "left"):
        ax2.spines[s].set_visible(False)


# =========================================================== FIGURE 2 =======
def make_figure2():
    cand = pd.read_csv(os.path.join(RES, "stage3/candidate_set_1.csv"), index_col=0)
    ml = pd.read_csv(os.path.join(RES, "stage3/stage3_ml_feature_selection.csv"))
    tfs = pd.read_csv(os.path.join(RES, "stage3/stage3_master_tf_regulons.csv"))
    pw = pd.read_csv(os.path.join(RES, "stage3/stage3_pathway_enrichment.csv"))

    fig = plt.figure(figsize=(W, 118 * MM))
    axA = ax_at(fig, 0.085, 0.575, 0.365, 0.335)
    axB = ax_at(fig, 0.590, 0.575, 0.385, 0.335)
    axC = ax_at(fig, 0.085, 0.075, 0.365, 0.330)
    axD = ax_at(fig, 0.590, 0.075, 0.345, 0.330)
    

    # --- A ----------------------------------------------------------------
    ax = axA
    up = cand["RNA_RA_log2FC"] > 0
    ax.scatter(cand.loc[~up, "Micro_RA_log2FC"], cand.loc[~up, "RNA_RA_log2FC"],
               s=2.4, c="#7FA8C4", alpha=0.55, lw=0, label="Concordant down (98)", rasterized=True)
    ax.scatter(cand.loc[up, "Micro_RA_log2FC"], cand.loc[up, "RNA_RA_log2FC"],
               s=2.4, c="#C08080", alpha=0.55, lw=0, label="Concordant up (191)", rasterized=True)
    ax.axhline(0, ls=(0, (3, 3)), color="#A6ADB4", lw=0.5, zorder=0)
    ax.axvline(0, ls=(0, (3, 3)), color="#A6ADB4", lw=0.5, zorder=0)
    marks = {"SLC39A8": (9, 8), "NFIC": (-7, -8), "TCF7L1": (7, -8),
             "S100A9": (7, 2), "TFRC": (-8, 7), "SELL": (8, -10),
             "CSF1": (-7, 4), "MMP1": (-8, -6), "SPP1": (-5, 7)}
    for g, (dx, dy) in marks.items():
        if g not in cand.index:
            continue
        x, y = cand.loc[g, "Micro_RA_log2FC"], cand.loc[g, "RNA_RA_log2FC"]
        key = g in ("SLC39A8", "NFIC")
        ax.scatter(x, y, s=15 if key else 7, c=C["accent"] if key else C["ink"],
                   edgecolors="white", lw=0.4, zorder=6)
        ax.annotate(g, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                    fontsize=5.1, fontweight="bold" if key else "normal",
                    color="#8A5E06" if key else C["ink"],
                    ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top", zorder=7)
    r_c, _ = stats.pearsonr(cand["Micro_RA_log2FC"], cand["RNA_RA_log2FC"])
    ax.set_xlabel("Microarray log$_2$FC (RA vs normal)")
    ax.set_ylabel("RNA-seq log$_2$FC (RA vs normal)")
    ax.legend(loc="lower right", fontsize=LG, handletextpad=0.3, markerscale=2.0, borderpad=0.1)
    ns.soft_grid(ax)
    ns.panel(ax, "A", "Cross-platform agreement (r = %.2f)" % r_c, dx=-0.205, dy=1.065)

    # --- B ----------------------------------------------------------------
    ax = axB
    top = ml.sort_values("RRA_PValue").head(18).iloc[::-1].copy()
    top["nlp"] = -np.log10(np.maximum(top["RRA_PValue"], 1e-7))
    y = np.arange(len(top))
    cols = [C["accent"] if g in ("SLC39A8", "NFIC") else "#4C6E8A" for g in top["gene"]]
    ax.hlines(y, 0, top["nlp"], color="#DEE3E7", lw=1.2, zorder=1)
    ax.scatter(top["nlp"], y, s=12, c=cols, edgecolors="white", lw=0.35, zorder=4)
    q75 = ml["Tree_Combined_Imp"].quantile(0.75)
    flags = [("L", top["LASSO_abs_coef"] > 0), ("S", top["SVM_RFE_selected"].astype(bool)),
             ("T", top["Tree_Combined_Imp"] >= q75), ("B", top["Boruta_pval"] < 0.05)]
    x0 = -1.45
    for j, (lab, cond) in enumerate(flags):
        xs = x0 + j * 0.27
        ax.scatter(np.full(len(top), xs), y, marker="s", s=4.6,
                   c=["#3F6FA8" if v else "#E9ECEF" for v in cond], lw=0)
        ax.text(xs, len(top) - 0.55, lab, ha="center", va="bottom", fontsize=4.6, color=C["mid"])
    ax.text(x0 - 0.80, len(top) - 0.55, "alg.", ha="left", va="bottom", fontsize=4.4, color=C["mid"])
    ax.axvline(-np.log10(0.05), ls=(0, (3, 3)), color="#B59A9A", lw=0.55, zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels([g if g != "NFIC" else "NFIC" for g in top["gene"]], fontsize=5.0)
    ax.set_xlim(-2.05, top["nlp"].max() + 0.9)
    ax.set_ylim(-0.8, len(top) + 0.2)
    ax.set_xlabel("-log$_{10}$(RRA P)")
    ns.soft_grid(ax, "x")
    ns.panel(ax, "B", "Consensus core hubs", dx=-0.155, dy=1.065)

    # --- C ----------------------------------------------------------------
    ax = axC
    bg = tfs[~tfs["Concordant_Master_TF"]]
    con = tfs[tfs["Concordant_Master_TF"]].copy()
    ax.scatter(bg["RNA_RA_ActDiff"], bg["RNA_HighVsLowKOA_ActDiff"], s=3.0,
               c="#E1E5E8", lw=0, label="Other regulons", zorder=2, rasterized=True)
    sc = ax.scatter(con["RNA_RA_ActDiff"], con["RNA_HighVsLowKOA_ActDiff"],
                    c=con["Corr_Immune"], cmap="coolwarm", vmin=-0.85, vmax=0.85,
                    s=np.maximum(con["Cand_Hits"] * 4.5, 15), edgecolors="white", lw=0.45, zorder=5)
    caxC = ax.inset_axes([0.035, 0.865, 0.28, 0.030])
    cb = fig.colorbar(sc, cax=caxC, orientation="horizontal")
    cb.set_label("r with immune score", fontsize=4.2, labelpad=0.0)
    cb.ax.tick_params(labelsize=4.0, length=1.2, width=0.35, pad=1)
    cb.ax.xaxis.set_ticks([-0.8, 0, 0.8])
    cb.outline.set_linewidth(0.35)
    ax.axhline(0, ls=(0, (3, 3)), color="#B6BDC3", lw=0.5)
    ax.axvline(0, ls=(0, (3, 3)), color="#B6BDC3", lw=0.5)
    offsets = {"NFIC": (4, -8), "RXRA": (-4, -8), "NR2F2": (4, 4), "CEBPB": (4, 3),
               "KLF4": (-4, 4), "BATF": (-2, 5), "STAT2": (4, -6)}
    for _, r in con.iterrows():
        g = r["TF"]
        key = g in ("NFIC", "BATF")
        dx, dy = offsets.get(g, (4, 3))
        ax.annotate(g, xy=(r["RNA_RA_ActDiff"], r["RNA_HighVsLowKOA_ActDiff"]),
                    xytext=(dx, dy), textcoords="offset points", fontsize=4.7,
                    fontweight="bold" if key else "normal",
                    color="#8A5E06" if key else C["ink"],
                    ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top", zorder=6)
    ax.set_xlabel("RA vs normal regulon activity")
    ax.set_ylabel("High- vs low-inflam KOA")
    ax.set_ylim(-1.02, 0.80)
    ns.soft_grid(ax)
    ns.panel(ax, "C", "Master TF regulons", dx=-0.205, dy=1.065)

    # --- D ----------------------------------------------------------------
    ax = axD
    bad = ("infection", "leishmaniasis", "tuberculosis", "malaria", "chagas", "amoebiasis",
           "hepatitis", "influenza", "measles", "legionellosis", "pertussis", "salmonella",
           "shigellosis", "yersinia", "toxoplasmosis", "prion", "epstein", "htlv",
           "cytomegalovirus", "viral", "bacterial", "staphylococcus")
    pw = pw[~pw["Term"].str.lower().apply(lambda t: any(k in t for k in bad))].copy()
    sub = pw.sort_values(["adjP", "OddsRatio"], ascending=[True, False]).head(12).copy()
    sub["short"] = (sub["Term"].str.replace(r" \(GO:\d+\)", "", regex=True)
                    .str.replace(r" R-HSA-\d+", "", regex=True)
                    .str.replace("Positive Regulation Of ", "+ ")
                    .str.replace("Regulation Of ", "Reg. ")
                    .str.replace("Interleukin-6 Production", "IL-6 prod.")
                    .str.replace("Type II Interferon Production", "IFN-II prod.")
                    .str.replace("Intracellular Signal Transduction", "signalling")
                    .str.replace("Hematopoietic cell lineage", "Haematopoietic")
                    .str.replace("Neutrophil Degranulation", "Neutrophil degran.")
                    .str.slice(0, 28))
    sub = sub.sort_values("OddsRatio")
    y = np.arange(len(sub))
    libc = {"GO_Biological_Process_2023": "#3F6FA8", "KEGG_2021_Human": "#B8564C",
            "Reactome_2022": "#4F8A6B"}
    cols = [libc.get(l, C["mid"]) for l in sub["Library"]]
    ax.hlines(y, 0, sub["OddsRatio"], color="#DEE3E7", lw=1.1, zorder=1)
    ax.scatter(sub["OddsRatio"], y, s=np.sqrt(sub["HitCount"]) * 5.2, c=cols,
               edgecolors="white", lw=0.35, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(sub["short"], fontsize=4.7)
    ax.set_xlabel("Enrichment odds ratio")
    ax.set_xlim(0, sub["OddsRatio"].max() * 1.10)
    ax.set_ylim(-0.8, len(sub) - 0.2)
    ns.soft_grid(ax, "x")
    h = [mpatches.Patch(facecolor=v, label=k.split("_")[0]) for k, v in libc.items()]
    ax.legend(handles=h, loc="lower right", fontsize=4.6, handlelength=0.7, borderpad=0.1,
              labelspacing=0.25)
    ns.panel(ax, "D", "Pathway enrichment", dx=-0.165, dy=1.065)

    ns.save(fig, OUT, "Figure2_ML_HubGenes_And_MasterTFs", art_dir=ART, tif_dir=TIF)


# =========================================================== FIGURE 5 =======
def make_figure5():
    expr_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    meta_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
    sub_oa = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
    imm_c = pd.read_csv(os.path.join(RES, "option_a/option_a_immune_correlations.csv"), index_col=0)
    ecm_c = pd.read_csv(os.path.join(RES, "option_a/option_a_cartilage_ecm_correlations.csv"), index_col=0)
    comp = pd.read_csv(os.path.join(RES, "hardening/composition_sensitivity.csv"))
    sc = pd.read_csv(os.path.join(RES, "hardening/scrna_within_celltype.csv"))

    fig = plt.figure(figsize=(W, 120 * MM))
    axA = ax_at(fig, 0.085, 0.575, 0.365, 0.335)
    axB = ax_at(fig, 0.615, 0.575, 0.105, 0.335)
    caxB = ax_at(fig, 0.735, 0.60, 0.007, 0.24)
    axC = ax_at(fig, 0.085, 0.075, 0.365, 0.330)
    axD = ax_at(fig, 0.615, 0.075, 0.345, 0.330)

    # --- A step trajectory ------------------------------------------------
    ax = axA
    stage = meta_r.loc[expr_r.columns, "group_detail"].copy()
    for g, r in sub_oa.iterrows():
        if g in stage.index:
            stage.loc[g] = r["KOA_Subtype"]
    stages = ["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "Arthralgia",
              "UA", "RA_early", "RA_established"]
    short = ["Normal\n(28)", "Low-KOA\n(10)", "High-KOA\n(12)", "Arthralgia\n(10)",
             "UA\n(6)", "RA early\n(57)", "RA est.\n(95)"]
    x = np.arange(len(stages))
    genes = [("NFIC", C["nfic"], "o", "NFIC"), ("SLC39A8", C["slc39a8"], "s", "SLC39A8")]
    ax.axvspan(0.5, 2.5, color="#F3E7CE", alpha=0.55, lw=0, zorder=0)
    rng = np.random.default_rng(5)
    for g, col, mk, lab in genes:
        m = [expr_r.loc[g, stage == s].mean() for s in stages]
        se = [expr_r.loc[g, stage == s].std() / np.sqrt((stage == s).sum()) for s in stages]
        for j, s in enumerate(stages):
            v = expr_r.loc[g, stage == s].values
            ax.scatter(j + rng.uniform(-0.14, 0.14, len(v)), v, s=1.8, color=col,
                       alpha=0.22, lw=0, zorder=2)
        ax.errorbar(x, m, yerr=se, fmt=mk + "-", ms=3.2, lw=1.1, capsize=2,
                    color=col, mec="white", mew=0.4, zorder=4, label=lab)
    ax.set_xticks(x); ax.set_xticklabels(short, fontsize=4.7)
    ax.set_ylabel("Synovial expression (log$_2$, mean $\\pm$ SEM)")
    ax.set_xlim(-0.5, 6.5)
    ax.set_ylim(2.0, 9.0)
    ax.text(1.5, 8.62, "inflammatory inflection", ha="center", va="center",
            fontsize=4.6, color="#8A6A2A")
    ax.legend(loc="lower right", fontsize=4.7, handlelength=1.2, handletextpad=0.4,
              ncol=2, borderpad=0.15, columnspacing=1.0)
    ns.soft_grid(ax, "y")
    ns.panel(ax, "A", "Step change across the continuum", dx=-0.24, dy=1.065)

    # --- B dual compartment correlation ----------------------------------
    ax = axB
    imm_sel = imm_c.iloc[:8].copy()
    ecm_sel = ecm_c.loc[[m for m in ["SOX9", "MMP13", "ADAMTS5", "COL2A1", "MMP3", "ACAN"]
                         if m in ecm_c.index]].copy()
    imm_names = {"B_cells_memory": "B cell memory", "Macrophages_M1": "Macrophage M1",
                 "Macrophages_M2": "Macrophage M2", "Dendritic_cells_resting": "Resting DC",
                 "Monocytic_lineage": "Monocytic", "Th1_signature": "T helper 1",
                 "Plasma_cells": "Plasma cell", "Monocytes": "Monocyte",
                 "Inflammatory_FLS_THY1": "Inflam. FLS", "B_lineage": "B lineage",
                 "Dendritic_cells_activated": "Activated DC", "Macrophages_M0": "Macrophage M0",
                 "Myeloid_dendritic_cells": "Myeloid DC", "B_cells_naive": "B cell naive"}
    imm_sel.index = ["Syn " + imm_names.get(i, i.replace("_", " ")) for i in imm_sel.index]
    ecm_sel.index = ["Cart " + i for i in ecm_sel.index]
    comb = pd.concat([imm_sel[["NFIC_r", "SLC39A8_r"]], ecm_sel[["NFIC_r", "SLC39A8_r"]]])
    combp = pd.concat([imm_sel[["NFIC_P", "SLC39A8_P"]], ecm_sel[["NFIC_P", "SLC39A8_P"]]])
    comb.columns = ["NFIC", "SLC39A8"]
    annot = comb.copy().astype(object)
    for i in comb.index:
        for col, pcol in [("NFIC", "NFIC_P"), ("SLC39A8", "SLC39A8_P")]:
            annot.loc[i, col] = "%.2f%s" % (comb.loc[i, col], ns.stars(combp.loc[i, pcol]))
    sns.heatmap(comb, cmap="RdBu_r", center=0, vmin=-0.9, vmax=0.9, annot=annot, fmt="",
                annot_kws={"size": 4.4}, linewidths=0.4, linecolor="white", ax=ax, cbar=False)
    ax.axhline(len(imm_sel), color="black", lw=1.1)
    ax.tick_params(axis="both", labelsize=4.6, length=0)
    ax.set_xticklabels(["NFIC", "SLC39A8"], rotation=0, fontsize=4.8)
    ax.set_yticklabels(comb.index, rotation=0, fontsize=4.5)
    import matplotlib.cm as cm
    from matplotlib.colors import Normalize
    sm = cm.ScalarMappable(norm=Normalize(-0.9, 0.9), cmap="RdBu_r")
    cb = fig.colorbar(sm, cax=caxB)
    cb.set_label("Pearson r", fontsize=4.8, labelpad=1)
    cb.ax.tick_params(labelsize=4.2, length=1.4, width=0.4)
    cb.outline.set_linewidth(0.4)
    ns.panel(ax, "B", "Two compartments", dx=-0.95, dy=1.065, tdx=0.20)

    # --- C composition-adjusted effects ----------------------------------
    ax = axC
    order = [("High_Inflam_vs_Low_Inflam_KOA", "NFIC", "NFIC", "KOA state"),
             ("High_Inflam_vs_Low_Inflam_KOA", "SLC39A8", "SLC39A8", "KOA state"),
             ("RA_vs_Normal", "NFIC", "NFIC", "RA vs normal"),
             ("RA_vs_Normal", "SLC39A8", "SLC39A8", "RA vs normal")]
    ypos = np.arange(len(order))[::-1]
    for yp, (c, g, lab, grp) in zip(ypos, order):
        r = comp[(comp.contrast == c) & (comp.gene == g)].iloc[0]
        col = C["nfic"] if g == "NFIC" else C["slc39a8"]
        ax.errorbar([r.beta_unadj], [yp + 0.16], xerr=[1.96 * r.se_unadj], fmt="o", ms=3.0,
                    color="#9AA2AA", ecolor="#9AA2AA", capsize=1.6, lw=0.7, zorder=3)
        ax.errorbar([r.beta_adj4], [yp - 0.16], xerr=[1.96 * r.se_adj4], fmt="s", ms=3.0,
                    color=col, ecolor=col, capsize=1.6, lw=0.7, zorder=3)
    ax.axvline(0, color="#5C6470", lw=0.6, ls=(0, (2, 2)))
    ax.set_yticks(ypos)
    ax.set_yticklabels(["%s\n%s" % (lab, grp) for _, _, lab, grp in order], fontsize=4.7)
    ax.set_xlabel("Coefficient on group (95% CI, log$_2$ units)")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=2.6, mfc="#9AA2AA", mec="#9AA2AA", label="Unadjusted"),
                       Line2D([], [], ls="", marker="s", ms=2.6, mfc="#666666", mec="#666666", label="Adjusted")],
              loc="upper right", fontsize=4.8, handletextpad=0.3, borderpad=0.2)
    ns.soft_grid(ax, "x")
    ns.panel(ax, "C", "Survives composition adjustment", dx=-0.24, dy=1.065)

    # --- D within-cell-type ----------------------------------------------
    ax = axD
    picks = [("NFIC", "FLS_Fibroblasts", "NFIC  FLS"),
             ("NFIC", "T_cells", "NFIC  T cell"),
             ("SLC39A8", "Macrophages_Monocytes", "SLC39A8  macrophage"),
             ("SLC39A8", "FLS_Fibroblasts", "SLC39A8  FLS")]
    yy = np.arange(len(picks))[::-1]
    for yp, (g, ct, lab) in zip(yy, picks):
        r = sc[(sc.gene == g) & (sc.cell_type == ct)].iloc[0]
        col = C["nfic"] if g == "NFIC" else C["slc39a8"]
        ax.plot([r.mean_KOA, r.mean_RA], [yp, yp], color="#D9DEE2", lw=2.4, zorder=1)
        ax.scatter([r.mean_KOA], [yp], s=22, facecolor="white", edgecolor=col, lw=0.8, zorder=3)
        ax.scatter([r.mean_RA], [yp], s=22, color=col, edgecolor="white", lw=0.4, zorder=4)
        star = ns.stars(r.p)
        ax.text(1.42, yp, "AUC %.2f %s" % (r.auc_RA_vs_KOA, star), va="center", ha="right",
                fontsize=4.6, color=C["ink"] if r.p < 0.05 else C["mid"])
    ax.set_yticks(yy); ax.set_yticklabels([p[2] for p in picks], fontsize=4.7)
    ax.set_xlim(0.0, 1.45)
    ax.set_xlabel("Mean log-normalised expression per cell")
    ax.set_ylim(-1.0, 3.45)
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.0, mfc="white", mec="#666666", label="KOA"),
                       Line2D([], [], ls="", marker="o", ms=3.0, mfc="#666666", mec="#666666", label="RA")],
              loc="lower left", fontsize=4.8, handletextpad=0.3, ncol=2, borderpad=0.1,
              bbox_to_anchor=(-0.01, 0.0))
    ns.soft_grid(ax, "x")
    ns.panel(ax, "D", "Cell-intrinsic contrast", dx=-0.165, dy=1.065)

    ns.save(fig, OUT, "Figure5_Trajectory_ECM_ExternalVal", art_dir=ART, tif_dir=TIF)


# =========================================================== FIGURE 7 =======
def make_figure7():
    s23 = pd.read_csv(os.path.join(RES, "perturbation/Table_S23_core_gene_perturbation.csv"))
    adz = s23[s23["Contrast"].str.startswith("Ad-Zip8")].set_index("Gene")
    il1 = s23[s23["Contrast"].str.startswith("IL-1beta")].set_index("Gene")
    genes = [g for g in ["MMP3", "MMP13", "ADAMTS5", "SLC39A8", "TLR4", "CEBPB", "SPP1",
                         "COL2A1", "ACAN", "SOX9", "TCF7L1", "NFIC", "KLF4", "MTF1", "S100A9"]
             if g in adz.index and g in il1.index]

    fig = plt.figure(figsize=(W, 80 * MM))
    axA = ax_at(fig, 0.105, 0.215, 0.225, 0.700)
    axB = ax_at(fig, 0.420, 0.215, 0.225, 0.700)
    axC = ax_at(fig, 0.735, 0.215, 0.250, 0.700)

    def _lolli(ax, df, letter, title, note):
        sub = df.loc[genes].copy().sort_values("log2FC")
        y = np.arange(len(sub))
        for i, (g, r) in enumerate(sub.iterrows()):
            sig = bool(r["Significant_FDR_0.05"])
            col = (C["s100a9"] if r["log2FC"] > 0 else C["slc39a8"]) if sig else "#CDD2D6"
            ax.plot([0, r["log2FC"]], [i, i], color=col, lw=0.8, alpha=0.9, zorder=2)
            ax.scatter([r["log2FC"]], [i], s=8, color=col, edgecolor="white", lw=0.3, zorder=4)
            if sig:
                ax.text(r["log2FC"] + (0.14 if r["log2FC"] > 0 else -0.14), i, ns.stars(r["FDR_BH"]),
                        va="center", ha="left" if r["log2FC"] > 0 else "right",
                        fontsize=4.1, color=col)
        ax.axvline(0, color="#7C848C", lw=0.5)
        ax.set_yticks(y); ax.set_yticklabels(sub.index, fontsize=4.8)
        for t in ax.get_yticklabels():
            if t.get_text() in ("NFIC", "SLC39A8"):
                t.set_fontweight("bold")
                t.set_color(C["nfic"] if t.get_text() == "NFIC" else C["slc39a8"])
        ax.set_xlabel("log$_2$ fold change")
        ax.set_xlim(sub["log2FC"].min() - 0.6, sub["log2FC"].max() + 0.8)
        ax.set_ylim(-0.7, len(sub) - 0.3)
        ns.soft_grid(ax, "x")
        ax.text(0.5, -0.16, note, transform=ax.transAxes, fontsize=4.5, va="top", ha="center",
                color=C["mid"], linespacing=1.35)
        ns.panel(ax, letter, title, dx=-0.40, dy=1.03)

    _lolli(axA, adz, "A", "Ad-Zip8", "Mmp3 +5.99, Mmp13 +4.41\nAdamts5 +1.52; Nfic P = 0.80")
    _lolli(axB, il1, "B", "IL-1$\\beta$", "Slc39a8 up, Nfic down")

    ax = axC
    xv = adz.loc[genes, "log2FC"].values
    yv = il1.loc[genes, "log2FC"].values
    sig = (adz.loc[genes, "Significant_FDR_0.05"].values) | (il1.loc[genes, "Significant_FDR_0.05"].values)
    ax.scatter(xv[~sig], yv[~sig], s=7, c="#D5DADE", edgecolors="white", lw=0.25, label="n.s.")
    ax.scatter(xv[sig], yv[sig], s=10, c="#6E5B92", edgecolors="white", lw=0.3, label="FDR < 0.05")
    lim = (-1.6, 6.6)
    ax.plot(lim, lim, ls=(0, (2, 2)), color="#A6ADB4", lw=0.5)
    ax.axhline(0, color="#DEE3E7", lw=0.5); ax.axvline(0, color="#DEE3E7", lw=0.5)
    off = {"NFIC": (-4, -6), "SLC39A8": (3, 3), "MMP3": (-4, 5), "MMP13": (-4, -6),
           "ADAMTS5": (4, 2), "ACAN": (5, -3), "COL2A1": (3, 3)}
    for g, xi, yi in zip(genes, xv, yv):
        if g not in off:
            continue
        dx, dy = off[g]
        ax.annotate(g, xy=(xi, yi), xytext=(dx, dy), textcoords="offset points", fontsize=4.6,
                    fontweight="bold" if g in ("NFIC", "SLC39A8") else "normal",
                    color=C["nfic"] if g == "NFIC" else C["ink"],
                    ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top")
    ax.set_xlim(*lim); ax.set_ylim(*lim)
    ax.set_xlabel("Ad-Zip8 vs Ad-null (log$_2$FC)")
    ax.set_ylabel("IL-1$\\beta$ vs untreated (log$_2$FC)")
    ax.legend(loc="lower right", fontsize=4.6, markerscale=1.6, handletextpad=0.3, borderpad=0.15)
    ns.soft_grid(ax)
    ns.panel(ax, "C", "Arms are dissociable", dx=-0.33, dy=1.03)

    ns.save(fig, OUT, "Figure7_Perturbation_TwoArms", art_dir=ART, tif_dir=TIF)


if __name__ == "__main__":
    for fn in (make_figure2, make_figure5, make_figure7):
        try:
            fn()
        except Exception:
            import traceback; traceback.print_exc()
