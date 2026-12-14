# -*- coding: utf-8 -*-
"""Upgraded Figure 2: Cross-platform consensus hubs, multi-algorithm heatmap, TF regulons,
and gene-to-pathway bipartite enrichment flow.
"""
import os
import sys
import re
import textwrap
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

MM = ns.MM
W = 180.0 * MM
ns.apply_style()
C = ns.C
P = ns.get_paths()


def _bezier_ribbon(ax, xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.35):
    t = np.linspace(0, 1, 60)
    dx = (xb - xa) * 0.42
    xs = (1 - t) ** 3 * xa + 3 * (1 - t) ** 2 * t * (xa + dx) + 3 * (1 - t) * t ** 2 * (xb - dx) + t ** 3 * xb
    y0 = (1 - t) ** 3 * ya0 + 3 * (1 - t) ** 2 * t * ya0 + 3 * (1 - t) * t ** 2 * yb0 + t ** 3 * yb0
    y1 = (1 - t) ** 3 * ya1 + 3 * (1 - t) ** 2 * t * ya1 + 3 * (1 - t) * t ** 2 * yb1 + t ** 3 * yb1
    ax.fill_between(xs, y0, y1, color=color, alpha=alpha, lw=0, zorder=2)


def make_figure2():
    cand = pd.read_csv(os.path.join(P["RES"], "stage3/candidate_set_1.csv"), index_col=0)
    ml = pd.read_csv(os.path.join(P["RES"], "stage3/stage3_ml_feature_selection.csv"))
    tfs = pd.read_csv(os.path.join(P["RES"], "stage3/stage3_master_tf_regulons.csv"))
    pw = pd.read_csv(os.path.join(P["RES"], "stage3/stage3_pathway_enrichment.csv"))

    fig = plt.figure(figsize=(W, 134.0 * MM))
    axA = fig.add_axes([0.078, 0.575, 0.345, 0.345])
    axB_hm = fig.add_axes([0.540, 0.575, 0.140, 0.345])
    axB_bar = fig.add_axes([0.692, 0.575, 0.275, 0.345])
    axC = fig.add_axes([0.078, 0.080, 0.345, 0.345])
    axD_flow = fig.add_axes([0.505, 0.080, 0.320, 0.345])
    axD_or = fig.add_axes([0.840, 0.080, 0.130, 0.345])

    # ---------------- A: Cross-platform agreement -------------------------
    ax = axA
    up = cand["RNA_RA_log2FC"] > 0
    x_all = cand["Micro_RA_log2FC"].values
    y_all = cand["RNA_RA_log2FC"].values
    r_c, p_c = stats.pearsonr(x_all, y_all)

    ax.scatter(cand.loc[~up, "Micro_RA_log2FC"], cand.loc[~up, "RNA_RA_log2FC"],
               s=5.5, c="#6C9DC2", alpha=0.60, lw=0, label="Concordant down (98)", rasterized=True, zorder=2)
    ax.scatter(cand.loc[up, "Micro_RA_log2FC"], cand.loc[up, "RNA_RA_log2FC"],
               s=5.5, c="#CC7A76", alpha=0.60, lw=0, label="Concordant up (191)", rasterized=True, zorder=2)

    # Linear fit with 95% band
    slope, intercept = np.polyfit(x_all, y_all, 1)
    xg = np.linspace(x_all.min(), x_all.max(), 100)
    ax.plot(xg, slope * xg + intercept, color="#475569", lw=0.85, ls="-", alpha=0.7, zorder=3)
    ax.axhline(0, ls=(0, (3, 3)), color="#94A3B8", lw=0.55, zorder=1)
    ax.axvline(0, ls=(0, (3, 3)), color="#94A3B8", lw=0.55, zorder=1)

    marks = {
        "SLC39A8": (10, -2),
        "NFIC": (-8, -8),
        "TCF7L1": (7, -4),
        "S100A9": (7, 4),
        "TFRC": (-10, 9),
        "SELL": (8, -11),
        "CSF1": (-8, 6),
        "MMP1": (-6, -9),
        "SPP1": (-7, 8),
    }
    for g, (dx, dy) in marks.items():
        if g not in cand.index:
            continue
        x, y = cand.loc[g, "Micro_RA_log2FC"], cand.loc[g, "RNA_RA_log2FC"]
        if g == "NFIC":
            col, sz = C["nfic"], 26
        elif g == "SLC39A8":
            col, sz = C["slc39a8"], 26
        else:
            col, sz = C["ink"], 11
        ax.scatter(x, y, s=sz, c=col, edgecolors="white", lw=0.55, zorder=6)
        ax.annotate(
            g, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
            fontsize=5.0, fontweight="bold" if g in ("NFIC", "SLC39A8") else "normal",
            color=col, ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top",
            zorder=8,
            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.72),
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.45, shrinkB=2) if abs(dx) > 6 or abs(dy) > 6 else None,
        )

    ax.set_xlabel("Microarray log$_2$FC (RA vs normal)")
    ax.set_ylabel("RNA-seq log$_2$FC (RA vs normal)")
    ax.legend(loc="lower right", fontsize=5.1, handletextpad=0.3, markerscale=1.5, borderpad=0.2,
              frameon=True, facecolor="white", framealpha=0.88, edgecolor="none")
    ns.soft_grid(ax)
    ns.panel(ax, "A", f"Cross-platform agreement (r = {r_c:.2f})", dx=-0.20, dy=1.055, tdx=0.072)

    # ---------------- B: Multi-algorithm continuous score heatmap + RRA ---
    top = ml.sort_values("RRA_PValue").head(18).iloc[::-1].copy().reset_index(drop=True)
    top["nlp"] = -np.log10(np.maximum(top["RRA_PValue"], 1e-7))

    # Build normalized [0,1] importance score across the 4 algorithms
    # LASSO: |coef| normalized to top; SVM-RFE: 1 - (rank-1)/max_rank; Tree: imp / max; Boruta: -log10(pval)
    l_max = max(ml["LASSO_abs_coef"].max(), 1e-6)
    s_max = max(ml["SVM_RFE_rank"].max(), 1)
    t_max = max(ml["Tree_Combined_Imp"].max(), 1e-6)
    b_vals = -np.log10(np.clip(ml["Boruta_pval"].values, 1e-18, 1.0))
    b_max = max(b_vals.max(), 1e-6)

    mat = np.column_stack([
        np.clip(top["LASSO_abs_coef"].values / l_max, 0, 1) ** 0.55,
        1.0 - (top["SVM_RFE_rank"].values - 1.0) / s_max,
        np.clip(top["Tree_Combined_Imp"].values / t_max, 0, 1) ** 0.65,
        np.clip(-np.log10(np.clip(top["Boruta_pval"].values, 1e-18, 1.0)) / b_max, 0, 1),
    ])
    q75 = ml["Tree_Combined_Imp"].quantile(0.75)
    sel = np.column_stack([
        top["LASSO_abs_coef"].values > 0,
        top["SVM_RFE_selected"].astype(bool).values,
        top["Tree_Combined_Imp"].values >= q75,
        top["Boruta_pval"].values < 0.05,
    ])

    sns.heatmap(mat, cmap="Blues", vmin=0, vmax=1, linewidths=0.45, linecolor="white",
                cbar=False, ax=axB_hm)
    for ri in range(len(top)):
        for ci in range(4):
            if sel[ri, ci]:
                axB_hm.scatter(ci + 0.5, ri + 0.5, s=6.5,
                               color="white" if mat[ri, ci] > 0.52 else C["ink"],
                               lw=0, zorder=5)
    axB_hm.set_ylim(0, len(top))
    axB_hm.set_xticks([0.5, 1.5, 2.5, 3.5])
    axB_hm.set_xticklabels(["LASSO", "SVM", "Tree", "Boruta"], rotation=38, ha="right", fontsize=4.8)
    axB_hm.set_yticks(np.arange(len(top)) + 0.5)
    axB_hm.set_yticklabels(top["gene"], rotation=0, fontsize=5.1)
    axB_hm.tick_params(length=0)
    for t in axB_hm.get_yticklabels():
        nm = t.get_text()
        if nm == "SLC39A8":
            t.set_fontweight("bold"); t.set_color(C["slc39a8"])
        elif nm == "NFIC":
            t.set_fontweight("bold"); t.set_color(C["nfic"])
        elif nm == "S100A9":
            t.set_fontweight("bold"); t.set_color(C["s100a9"])

    # RRA lollipop on axB_bar
    y = np.arange(len(top)) + 0.5
    bar_cols = [
        C["slc39a8"] if g == "SLC39A8" else (C["nfic"] if g == "NFIC" else (C["s100a9"] if g == "S100A9" else "#4C6E8A"))
        for g in top["gene"]
    ]
    axB_bar.axvline(-np.log10(0.05), ls=(0, (3, 2)), color="#B8564C", lw=0.7, zorder=1)
    axB_bar.hlines(y, 0, top["nlp"], color="#DCE3EA", lw=1.4, zorder=2)
    axB_bar.scatter(top["nlp"], y, s=[26 if g in ("SLC39A8", "NFIC", "S100A9") else 14 for g in top["gene"]],
                    c=bar_cols, edgecolors="white", lw=0.45, zorder=4)
    for yi, (_, row) in zip(y, top.iterrows()):
        if row["gene"] in ("SLC39A8", "S100A9", "TCF7L1", "NFIC"):
            rank_num = int(ml.sort_values("RRA_PValue").reset_index(drop=True).index[
                ml.sort_values("RRA_PValue").reset_index(drop=True)["gene"] == row["gene"]
            ][0]) + 1
            axB_bar.text(row["nlp"] + 0.16, yi, f"#{rank_num}", va="center", ha="left",
                         fontsize=4.6, fontweight="bold",
                         color=C["slc39a8"] if row["gene"] == "SLC39A8" else (C["nfic"] if row["gene"] == "NFIC" else C["mid"]))
    axB_bar.set_ylim(0, len(top))
    axB_bar.set_xlim(0, top["nlp"].max() + 1.05)
    axB_bar.set_yticks([])
    axB_bar.spines["left"].set_visible(False)
    axB_bar.set_xlabel("-log$_{10}$(RRA P)")
    axB_bar.text(-np.log10(0.05) + 0.08, 1.1, "P = 0.05", fontsize=4.5, color="#B8564C", rotation=90, va="bottom")
    ns.soft_grid(axB_bar, "x")
    ns.panel(axB_hm, "B", "Consensus core hubs (4 algorithms)", dx=-0.38, dy=1.055, tdx=0.14)

    # ---------------- C: Master TF regulons with quadrant shading ----------
    ax = axC
    bg = tfs[~tfs["Concordant_Master_TF"]]
    con = tfs[tfs["Concordant_Master_TF"]].copy()

    ax.axvspan(0, 1.65, ymin=0.56, ymax=1.0, color="#FEF2F2", alpha=0.55, lw=0, zorder=0)
    ax.axvspan(-1.75, 0, ymin=0.0, ymax=0.56, color="#ECFDF5", alpha=0.55, lw=0, zorder=0)
    ax.axhline(0, ls=(0, (3, 3)), color="#94A3B8", lw=0.55, zorder=1)
    ax.axvline(0, ls=(0, (3, 3)), color="#94A3B8", lw=0.55, zorder=1)

    ax.scatter(bg["RNA_RA_ActDiff"], bg["RNA_HighVsLowKOA_ActDiff"], s=4.5,
               c="#DCE2E8", lw=0, zorder=2, rasterized=True)
    sc = ax.scatter(con["RNA_RA_ActDiff"], con["RNA_HighVsLowKOA_ActDiff"],
                    c=con["Corr_Immune"], cmap="RdBu_r", vmin=-0.85, vmax=0.85,
                    s=np.maximum(con["Cand_Hits"] * 5.2, 18), edgecolors="white", lw=0.5, zorder=5)

    caxC = ax.inset_axes([0.04, 0.855, 0.30, 0.035])
    cb = fig.colorbar(sc, cax=caxC, orientation="horizontal")
    cb.set_label("r with immune score", fontsize=4.4, labelpad=1.0)
    cb.ax.tick_params(labelsize=4.1, length=1.2, width=0.35, pad=1)
    cb.ax.xaxis.set_ticks([-0.8, 0, 0.8])
    cb.outline.set_linewidth(0.35)

    offsets = {
        "NFIC": (6, -8), "RXRA": (-5, -8), "NR2F2": (5, 5), "CEBPB": (5, -6),
        "KLF4": (-5, 5), "BATF": (-5, 6), "STAT2": (5, -6),
    }
    for _, r in con.iterrows():
        g = r["TF"]
        dx, dy = offsets.get(g, (4, 3))
        col = C["nfic"] if g == "NFIC" else (C["s100a9"] if g == "BATF" else C["ink"])
        ax.annotate(g, xy=(r["RNA_RA_ActDiff"], r["RNA_HighVsLowKOA_ActDiff"]),
                    xytext=(dx, dy), textcoords="offset points", fontsize=5.0,
                    fontweight="bold" if g in ("NFIC", "BATF") else "normal",
                    color=col, ha="left" if dx > 0 else "right", va="bottom" if dy > 0 else "top",
                    zorder=7,
                    bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.65))

    ax.text(0.97, 0.96, "Co-activated\ninflammatory", transform=ax.transAxes,
            ha="right", va="top", fontsize=4.7, color=C["s100a9"], fontweight="bold")
    ax.text(0.04, 0.46, "Co-repressed\nhomeostatic", transform=ax.transAxes,
            ha="left", va="center", fontsize=4.7, color=C["nfic"], fontweight="bold")
    ax.set_xlim(-1.65, 1.55)
    ax.set_ylim(-1.02, 0.80)
    ax.set_xlabel("RA vs normal regulon activity")
    ax.set_ylabel("High- vs low-inflam KOA")
    ns.soft_grid(ax)
    ns.panel(ax, "C", "Master TF regulons", dx=-0.20, dy=1.055, tdx=0.072)

    # ---------------- D: Gene-to-Pathway Bipartite Flow + Odds Ratio ------
    bad = ("infection", "leishmaniasis", "tuberculosis", "malaria", "chagas", "amoebiasis",
           "hepatitis", "influenza", "measles", "legionellosis", "pertussis", "salmonella",
           "shigellosis", "yersinia", "toxoplasmosis", "prion", "epstein", "htlv",
           "cytomegalovirus", "viral", "bacterial", "staphylococcus", "diabetes", "thyroid",
           "allograft", "graft-versus", "asthma", "lupus", "myocarditis", "intestinal immune")
    pw_clean = pw[~pw["Term"].str.lower().apply(lambda t: any(k in t for k in bad))].copy()
    pw_clean["CleanTerm"] = (
        pw_clean["Term"]
        .str.replace(r" \(GO:\d+\)", "", regex=True)
        .str.replace(r" R-HSA-\d+", "", regex=True)
        .replace({
            "Positive Regulation Of Cytokine Production": "Pos. Reg. Cytokine Prod.",
            "Positive Regulation Of T Cell Activation": "Pos. Reg. T Cell Activ.",
            "Regulation Of Type II Interferon Production": "IFN-II Production",
            "Inflammatory Response": "Inflammatory Response",
            "Regulation Of T Cell Proliferation": "T Cell Proliferation",
            "Regulation Of Interleukin-6 Production": "IL-6 Production",
            "Positive Regulation Of Intracellular Signal Transduction": "Intracellular Signaling",
            "Neutrophil Degranulation": "Neutrophil Degranulation",
            "Hematopoietic cell lineage": "Hematopoietic Lineage",
            "Rheumatoid arthritis": "Rheumatoid Arthritis",
            "Osteoclast differentiation": "Osteoclast Differentiation",
        })
    )
    # Pick 7 representative non-redundant pathways
    pick_names = [
        "Pos. Reg. Cytokine Prod.",
        "Neutrophil Degranulation",
        "Pos. Reg. T Cell Activ.",
        "Inflammatory Response",
        "IFN-II Production",
        "IL-6 Production",
        "Rheumatoid Arthritis",
    ]
    sub = pw_clean[pw_clean["CleanTerm"].isin(pick_names)].drop_duplicates("CleanTerm")
    sub = sub.sort_values("adjP", ascending=True).reset_index(drop=True)

    # Select representative shared hub/candidate genes that connect across these pathways
    priority_genes = ["S100A9", "TFRC", "SELL", "CSF1", "CD14", "CCL5", "MMP1", "SYK", "STAT1", "TLR8", "XBP1"]
    term_genes = {}
    gene_counts = {g: 0 for g in priority_genes}
    for _, r in sub.iterrows():
        gs = [g for g in str(r["Genes"]).split(";") if g in priority_genes]
        term_genes[r["CleanTerm"]] = gs
        for g in gs:
            gene_counts[g] += 1
    genes_used = [g for g in priority_genes if gene_counts[g] > 0]

    # Stack bars cleanly on axD_flow
    ax = axD_flow
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.0)
    ns.hide_axes(ax)

    def _stack(items_w, gap=0.016):
        tot = sum(items_w.values())
        span = 1.0 - gap * (len(items_w) - 1)
        pos, y = {}, 1.0
        for k, v in items_w.items():
            h = span * v / tot
            pos[k] = (y - h, y)
            y -= h + gap
        return pos

    gw = {g: 1.0 + 0.6 * gene_counts[g] for g in genes_used}
    tw = {r["CleanTerm"]: 1.2 + 0.6 * len(term_genes[r["CleanTerm"]]) for _, r in sub.iterrows()}
    gpos = _stack(gw, gap=0.014)
    tpos = _stack(tw, gap=0.022)

    xg0, xg1 = 0.17, 0.215
    xt0, xt1 = 0.62, 0.665
    g_pal = ["#B83B35", "#234B8E", "#0F766E", "#D96B27", "#6B5B95", "#2D8A68",
             "#4F81BD", "#9A6324", "#7B5EA7", "#3D7A80", "#8C564B"]
    gcol = {g: g_pal[i % len(g_pal)] for i, g in enumerate(genes_used)}
    libc = {"GO_Biological_Process_2023": "#3B6FB6", "KEGG_2021_Human": "#C24D43", "Reactome_2022": "#2D8A68"}

    g_cur = {g: gpos[g][1] for g in genes_used}
    t_cur = {t: tpos[t][1] for t in tpos}

    for _, r in sub.iterrows():
        t = r["CleanTerm"]
        gs = term_genes[t]
        if not gs:
            continue
        ht = (tpos[t][1] - tpos[t][0]) / len(gs)
        for g in gs:
            hg = (gpos[g][1] - gpos[g][0]) / gene_counts[g]
            _bezier_ribbon(ax, xg1, xt0, g_cur[g] - hg, g_cur[g], t_cur[t] - ht, t_cur[t], gcol[g], alpha=0.33)
            g_cur[g] -= hg
            t_cur[t] -= ht

    for g, (lo, hi) in gpos.items():
        ax.add_patch(mpatches.FancyBboxPatch((xg0, lo), xg1 - xg0, hi - lo,
                     boxstyle="round,pad=0.001,rounding_size=0.006", fc=gcol[g], ec="none", zorder=4))
        ax.text(xg0 - 0.02, 0.5 * (lo + hi), g, ha="right", va="center",
                fontsize=4.9, fontweight="bold" if g in ("S100A9", "TFRC", "SELL", "CSF1") else "normal",
                color=C["ink"])

    for _, r in sub.iterrows():
        t = r["CleanTerm"]
        lo, hi = tpos[t]
        fc = libc.get(r["Library"], "#64748B")
        ax.add_patch(mpatches.FancyBboxPatch((xt0, lo), xt1 - xt0, hi - lo,
                     boxstyle="round,pad=0.001,rounding_size=0.006", fc=fc, ec="none", zorder=4))
        ax.text(xt1 + 0.02, 0.5 * (lo + hi), "\n".join(textwrap.wrap(t, 20)),
                ha="left", va="center", fontsize=4.8, color=C["ink"], linespacing=1.1)

    # Right aligned Odds Ratio & -log10(FDR) bars
    ax_r = axD_or
    ax_r.set_ylim(0, 1.0)
    or_max = sub["OddsRatio"].max()
    ax_r.set_xlim(0, or_max * 1.25)
    _hc = sub.set_index("CleanTerm")["HitCount"].astype(float)
    _smin, _smax = float(_hc.min()), float(_hc.max())

    def _dsize(c):
        return 8.0 + 64.0 * (float(c) - _smin) / max(_smax - _smin, 1.0)

    for _, r in sub.iterrows():
        t = r["CleanTerm"]
        yc = 0.5 * (tpos[t][0] + tpos[t][1])
        fc = libc.get(r["Library"], "#64748B")
        ax_r.axhline(yc, color="#EEF2F6", lw=0.6, zorder=0)
        ax_r.plot([0, r["OddsRatio"]], [yc, yc], color="#CBD5E1", lw=1.4, zorder=1)
        ax_r.scatter([r["OddsRatio"]], [yc], s=_dsize(r["HitCount"]), color=fc,
                     edgecolors="white", lw=0.45, zorder=4)
    ax_r.set_yticks([])
    ax_r.spines["left"].set_visible(False)
    ax_r.set_xlabel("Odds ratio", fontsize=5.8)
    ax_r.tick_params(axis="x", labelsize=5.2)
    ns.soft_grid(ax_r, "x")
    lg_lib = [mpatches.Patch(fc=v, label=k.split("_")[0]) for k, v in libc.items()]
    ax_r.legend(handles=lg_lib, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3,
                fontsize=4.3, handlelength=0.6, columnspacing=0.6, borderpad=0.1,
                frameon=False)

    ns.panel(ax, "D", "Candidate gene-to-pathway enrichment", dx=-0.04, dy=1.055, tdx=0.068)

    ns.save_main(fig, "Figure2_ML_HubGenes_And_MasterTFs")


if __name__ == "__main__":
    make_figure2()
