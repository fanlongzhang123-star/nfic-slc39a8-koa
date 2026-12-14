# -*- coding: utf-8 -*-
"""Polished Figure 1 & Figure 5 (95% confidence ellipses + continuum vector,
dual-compartment side brackets, and cell-level contrast).
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

MM = ns.MM
W = 180.0 * MM
ns.apply_style()
C = ns.C
P = ns.get_paths()


def make_figure1():
    expr_m = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_microarray_expr.csv.gz"), index_col=0)
    meta_m = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_microarray_meta.csv")).set_index("GSM")
    expr_r = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    meta_r = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
    sub_oa = pd.read_csv(os.path.join(P["RES"], "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
    conc = pd.read_csv(os.path.join(P["RES"], "stage2/stage2_concordant_immune_cells.csv"))

    fig = plt.figure(figsize=(W, 130.0 * MM))
    axA = fig.add_axes([0.105, 0.585, 0.365, 0.325])
    axB = fig.add_axes([0.560, 0.585, 0.410, 0.325])
    axC = fig.add_axes([0.105, 0.085, 0.365, 0.330])
    axD = fig.add_axes([0.560, 0.085, 0.410, 0.330])

    # ---------------- A: Discovery PCA with 95% confidence ellipses -------
    ax = axA
    sub = expr_m.var(axis=1).nlargest(2000).index
    X = expr_m.loc[sub].T.values
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    U, S, _ = np.linalg.svd(X - X.mean(0), full_matrices=False)
    pcs = U[:, :2] * S[:2]
    var = (S ** 2 / (S ** 2).sum())[:2] * 100
    grp = meta_m.loc[expr_m.columns, "group"].values
    coh = meta_m.loc[expr_m.columns, "cohort"].values
    colmap = {"Normal": C["normal"], "OA": C["oa"], "RA": C["ra"]}
    centroids = {}
    for g in ["Normal", "OA", "RA"]:
        for ch, mk in [("GSE55235", "o"), ("GSE55457", "^")]:
            m = (grp == g) & (coh == ch)
            ax.scatter(pcs[m, 0], pcs[m, 1], s=11, c=colmap[g], marker=mk,
                       edgecolors="white", linewidths=0.3, alpha=0.95, zorder=4)
        m = grp == g
        ns.confidence_ellipse(ax, pcs[m, 0], pcs[m, 1], n_std=1.85, color=colmap[g], alpha=0.10, lw=0.9)
        cx, cy = np.mean(pcs[m, 0]), np.mean(pcs[m, 1])
        centroids[g] = (cx, cy)
        off = {"Normal": 1.2, "OA": -3.2, "RA": 1.6}[g]
        ax.text(cx, cy + off, g, ha="center", va="center", fontsize=6.0, color=colmap[g],
                fontweight="bold", zorder=9,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=colmap[g], lw=0.4, alpha=0.88))

    # Subtle trajectory progression arrows Normal -> OA -> RA
    ax.annotate("", xy=centroids["OA"], xytext=centroids["Normal"],
                arrowprops=dict(arrowstyle="-|>", color="#64748B", lw=0.9, ls="--",
                                shrinkA=8, shrinkB=8, connectionstyle="arc3,rad=0.15"), zorder=5)
    ax.annotate("", xy=centroids["RA"], xytext=centroids["OA"],
                arrowprops=dict(arrowstyle="-|>", color="#64748B", lw=0.9, ls="--",
                                shrinkA=8, shrinkB=8, connectionstyle="arc3,rad=0.15"), zorder=5)

    ax.set_xlabel(f"PC1 ({var[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
    ax.set_xticks([]); ax.set_yticks([])
    ax.margins(0.10)
    leg = [Line2D([], [], ls="", marker="o", ms=3.0, mfc="#475569", mec="white", label="GSE55235"),
           Line2D([], [], ls="", marker="^", ms=3.4, mfc="#475569", mec="white", label="GSE55457")]
    ax.legend(handles=leg, loc="lower left", fontsize=4.9, handletextpad=0.3, frameon=True,
              facecolor="white", framealpha=0.88, edgecolor="none")
    ns.panel(ax, "A", "Synovial immune continuum", dx=-0.205, dy=1.065, tdx=0.072)

    # ---------------- B: GSE89408 7-stage continuum -----------------------
    ax = axB
    sub = expr_r.var(axis=1).nlargest(2500).index
    Xr = expr_r.loc[sub].T.values
    Xr = (Xr - Xr.mean(0)) / (Xr.std(0) + 1e-9)
    U, S, _ = np.linalg.svd(Xr - Xr.mean(0), full_matrices=False)
    pcs = U[:, :2] * S[:2]
    var = (S ** 2 / (S ** 2).sum())[:2] * 100
    stage = meta_r.loc[expr_r.columns, "group_detail"].copy()
    for g, r in sub_oa.iterrows():
        if g in stage.index:
            stage.loc[g] = r["KOA_Subtype"]
    order = [("Normal", "Healthy (28)", C["normal"], "o", 9),
             ("Low_Inflam_KOA", "Low-inflam KOA (10)", C["koa_low"], "s", 16),
             ("High_Inflam_RA_like_KOA", "High-inflam KOA (12)", C["koa_high"], "D", 18),
             ("Arthralgia", "Arthralgia (10)", C["arthralgia"], "^", 12),
             ("UA", "Undiff. arthritis (6)", C["ua"], "P", 13),
             ("RA_early", "Early RA (57)", C["ra_early"], "o", 9),
             ("RA_established", "Established RA (95)", C["ra_late"], "o", 9)]
    for k, lbl, col, mk, sz in order:
        m = (stage == k).values
        ax.scatter(pcs[m, 0], pcs[m, 1], s=sz, c=col, marker=mk, alpha=0.82,
                   edgecolors="white" if "KOA" in k else "none", lw=0.35,
                   label=lbl, zorder=5 if "KOA" in k else 3)
    for k, col in [("Normal", C["normal"]), ("RA_established", C["ra_late"])]:
        m = (stage == k).values
        ns.confidence_ellipse(ax, pcs[m, 0], pcs[m, 1], n_std=1.85, color=col, alpha=0.09, lw=0.9)

    # Continuum trajectory arrow: Healthy -> Low-KOA -> High-KOA -> Established RA
    pts_c = []
    for k in ["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "RA_established"]:
        m = (stage == k).values
        pts_c.append((np.median(pcs[m, 0]), np.median(pcs[m, 1])))
    for p0, p1 in zip(pts_c[:-1], pts_c[1:]):
        ax.annotate("", xy=p1, xytext=p0,
                    arrowprops=dict(arrowstyle="-|>", color="#334155", lw=0.85, alpha=0.65,
                                    shrinkA=4, shrinkB=4), zorder=6)

    ax.set_xlabel(f"PC1 ({var[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
    ax.set_xticks([]); ax.set_yticks([])
    ax.margins(0.10)
    ax.legend(loc="lower left", fontsize=4.7, handletextpad=0.3, labelspacing=0.18,
              borderpad=0.25, frameon=True, facecolor="white", framealpha=0.90, edgecolor="none")
    ns.panel(ax, "B", "Stage-resolved joint continuum", dx=-0.16, dy=1.065, tdx=0.068)

    # ---------------- C: 14 shared immune features ------------------------
    ax = axC
    d = conc[conc["Shared_Core"]].copy()
    d["mean"] = 0.5 * (d["Micro_Rho"] + d["RNA_Rho"])
    short = {"Dendritic cells activated": "Activated DC", "B cells naive": "B cell naive",
             "B cells memory": "B cell memory", "Macrophages M2": "Macrophage M2",
             "Macrophages M1": "Macrophage M1", "Macrophages M0": "Macrophage M0",
             "Monocytic lineage": "Monocytic", "B lineage": "B lineage",
             "Dendritic cells resting": "Resting DC", "Plasma cells": "Plasma cell",
             "Th1_signature": "T helper 1", "Myeloid dendritic cells": "Myeloid DC",
             "Monocytes": "Monocyte", "Inflammatory_FLS_THY1": "Inflam. FLS"}
    d["name"] = d["CellType"].map(lambda s: short.get(s, s.replace("_", " ")))
    d = d.sort_values("mean")
    y = np.arange(len(d))
    c_micro, c_rna = "#234B8E", "#C8553D"
    ax.hlines(y, d["RNA_Rho"], d["Micro_Rho"], color="#CBD5E1", lw=2.2, zorder=1)
    ax.scatter(d["RNA_Rho"], y, s=16, marker="D", facecolor="white", edgecolor=c_rna, lw=0.9, zorder=3)
    ax.scatter(d["Micro_Rho"], y, s=16, color=c_micro, edgecolor="white", lw=0.35, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(d["name"], fontsize=5.2)
    ax.set_xlim(0.25, 0.88); ax.set_ylim(-0.8, len(d) - 0.2)
    ax.set_xlabel("Trend Spearman r (normal → KOA → RA)")
    ns.soft_grid(ax, "x")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.0, mfc=c_micro, mec="white", label="Microarray"),
                       Line2D([], [], ls="", marker="D", ms=2.8, mfc="white", mec=c_rna, label="RNA-seq")],
              loc="lower right", ncol=2, fontsize=4.8, handletextpad=0.25, columnspacing=1.0,
              frameon=True, facecolor="white", framealpha=0.9, edgecolor="none")
    ns.panel(ax, "C", "14 concordant immune features", dx=-0.245, dy=1.065, tdx=0.075)

    # ---------------- D: Raincloud KOA inflammatory states ----------------
    ax = axD
    rowa = sub_oa.reset_index()
    keys = ["Mean_Shared_Immune_Score", "CD68", "MMP3", "TNF", "SPP1", "MMP13"]
    names = ["Shared\nimmune", "CD68", "MMP3", "TNF", "SPP1*", "MMP13"]
    lo = rowa[rowa["KOA_Subtype"] == "Low_Inflam_KOA"]
    hi = rowa[rowa["KOA_Subtype"] == "High_Inflam_RA_like_KOA"]
    rng = np.random.default_rng(3)
    zstore, pstore = {}, {}
    for i, (k, nm) in enumerate(zip(keys, names)):
        v = rowa[k].values.astype(float)
        z = (v - v.mean()) / (v.std() + 1e-8)
        zl = z[rowa["KOA_Subtype"].values == "Low_Inflam_KOA"]
        zh = z[rowa["KOA_Subtype"].values == "High_Inflam_RA_like_KOA"]
        zstore[i] = (zl, zh)
        for off, zz, col, side in [(-0.20, zl, C["koa_low"], "left"),
                                   (0.20, zh, C["koa_high"], "right")]:
            ns.half_violin(ax, i + off, zz, side=side, color=col, width=0.20, alpha=0.45)
            ax.boxplot([zz], positions=[i + off * 0.48], widths=0.065, patch_artist=True,
                       showfliers=False, medianprops=dict(color="white", lw=0.8),
                       boxprops=dict(facecolor=col, edgecolor="none", lw=0, alpha=0.95),
                       whiskerprops=dict(color=col, lw=0.55),
                       capprops=dict(color=col, lw=0.4), zorder=4)
            ax.scatter(i + off + rng.uniform(-0.045, 0.045, len(zz)), zz, s=2.2,
                       color="#1E293B", alpha=0.45, lw=0, zorder=5)
        _, pstore[i] = stats.mannwhitneyu(hi[k], lo[k], alternative="two-sided")
    zall = np.concatenate([np.r_[a, b] for a, b in zstore.values()])
    top = zall.max() + 0.24
    for i in range(len(names)):
        pv = pstore[i]
        ax.plot([i - 0.17, i - 0.17, i + 0.17, i + 0.17], [top - 0.09, top, top, top - 0.09],
                lw=0.55, color=C["mid"], clip_on=False)
        ax.text(i, top + 0.05, ns.p_text(pv).replace("P = ", "P="), ha="center", va="bottom",
                fontsize=4.7, fontweight="bold" if pv < 0.05 else "normal",
                color=C["ink"] if pv < 0.05 else C["mid"], clip_on=False)
    ax.axhline(0, color="#CBD5E1", lw=0.5, zorder=0)
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names, fontsize=5.1)
    ax.set_ylim(zall.min() - 0.38, zall.max() + 0.68)
    ax.set_ylabel("Within-KOA z-score")
    ax.set_xlim(-0.55, len(names) - 0.45)
    ns.soft_grid(ax, "y")
    h = [mpatches.Patch(facecolor=C["koa_low"], label="Low-inflam (10)"),
         mpatches.Patch(facecolor=C["koa_high"], label="High-inflam (12)")]
    ax.legend(handles=h, loc="lower right", ncol=2, fontsize=4.8, handlelength=0.75,
              frameon=True, facecolor="white", framealpha=0.92, edgecolor="none",
              bbox_to_anchor=(1.005, 1.005), borderaxespad=0.0)
    ns.panel(ax, "D", "Two KOA inflammatory states", dx=-0.245, dy=1.065, tdx=0.068)

    ns.save_main(fig, "Figure1_MultiCohort_Immune_Subtypes")


def make_figure5():
    expr_r = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    meta_r = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
    sub_oa = pd.read_csv(os.path.join(P["RES"], "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
    imm_c = pd.read_csv(os.path.join(P["RES"], "option_a/option_a_immune_correlations.csv"), index_col=0)
    ecm_c = pd.read_csv(os.path.join(P["RES"], "option_a/option_a_cartilage_ecm_correlations.csv"), index_col=0)
    comp = pd.read_csv(os.path.join(P["RES"], "hardening/composition_sensitivity.csv"))
    sc = pd.read_csv(os.path.join(P["RES"], "hardening/scrna_within_celltype.csv"))

    fig = plt.figure(figsize=(W, 126.0 * MM))
    axA = fig.add_axes([0.082, 0.575, 0.370, 0.335])
    axB_bar = fig.add_axes([0.525, 0.575, 0.014, 0.335])
    axB = fig.add_axes([0.655, 0.575, 0.135, 0.335])
    caxB = fig.add_axes([0.808, 0.615, 0.008, 0.235])
    axC = fig.add_axes([0.082, 0.075, 0.370, 0.330])
    axD = fig.add_axes([0.605, 0.075, 0.355, 0.330])

    # ---------------- A: Step change across 7 diagnostic stages -----------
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
    ax.axvspan(0.5, 2.5, color="#F6EAD2", alpha=0.65, lw=0, zorder=0)
    rng = np.random.default_rng(5)
    for g, col, mk, lab in genes:
        m = [expr_r.loc[g, stage == s].mean() for s in stages]
        se = [expr_r.loc[g, stage == s].std() / np.sqrt((stage == s).sum()) for s in stages]
        for j, s in enumerate(stages):
            v = expr_r.loc[g, stage == s].values
            ax.scatter(j + rng.uniform(-0.14, 0.14, len(v)), v, s=2.6, color=col,
                       alpha=0.22, lw=0, zorder=2)
        ax.errorbar(x, m, yerr=se, fmt=mk + "-", ms=3.8, lw=1.35, capsize=2.2,
                    color=col, mec="white", mew=0.45, zorder=4, label=lab)
    ax.set_xticks(x); ax.set_xticklabels(short, fontsize=4.7)
    ax.set_ylabel("Synovial expression (log$_2$, mean ± SEM)")
    ax.set_xlim(-0.5, 6.5); ax.set_ylim(2.0, 9.0)
    ax.text(1.5, 8.65, "Inflammatory inflection", ha="center", va="center",
            fontsize=4.7, fontweight="bold", color="#926C21")
    ax.legend(loc="lower right", fontsize=4.9, handlelength=1.2, ncol=2,
              frameon=True, facecolor="white", framealpha=0.9, edgecolor="none")
    ns.soft_grid(ax, "y")
    ns.panel(ax, "A", "Step change across the continuum", dx=-0.22, dy=1.065, tdx=0.072)

    # ---------------- B: Dual-compartment correlations + side brackets ----
    imm_sel = imm_c.copy()
    ecm_sel = ecm_c.loc[[m for m in ["SOX9", "TCF7L1", "MMP13", "ADAMTS5", "COL2A1", "MMP3", "ACAN"]
                         if m in ecm_c.index]].copy()
    imm_names = {"B_cells_memory": "B cell memory", "Macrophages_M1": "Macrophage M1",
                 "Macrophages_M2": "Macrophage M2", "Dendritic_cells_resting": "Resting DC",
                 "Monocytic_lineage": "Monocytic", "Th1_signature": "T helper 1",
                 "Plasma_cells": "Plasma cell", "Monocytes": "Monocyte",
                 "Inflammatory_FLS_THY1": "Inflam. FLS", "B_lineage": "B lineage",
                 "Dendritic_cells_activated": "Activated DC", "Macrophages_M0": "Macrophage M0",
                 "Myeloid_dendritic_cells": "Myeloid DC", "B_cells_naive": "B cell naive"}
    imm_sel.index = [imm_names.get(i, i.replace("_", " ")) for i in imm_sel.index]
    comb = pd.concat([imm_sel[["NFIC_r", "SLC39A8_r"]], ecm_sel[["NFIC_r", "SLC39A8_r"]]])
    combp = pd.concat([imm_sel[["NFIC_P", "SLC39A8_P"]], ecm_sel[["NFIC_P", "SLC39A8_P"]]])
    comb.columns = ["NFIC", "SLC39A8"]
    annot = comb.copy().astype(object)
    for i in comb.index:
        for col, pcol in [("NFIC", "NFIC_P"), ("SLC39A8", "SLC39A8_P")]:
            st = ns.stars(combp.loc[i, pcol])
            annot.loc[i, col] = f"{comb.loc[i, col]:.2f}" + ("" if st == "ns" else st)

    sns.heatmap(comb, cmap="RdBu_r", center=0, vmin=-0.9, vmax=0.9, annot=annot, fmt="",
                annot_kws={"size": 4.0}, linewidths=0.45, linecolor="white", ax=axB, cbar=False)
    axB.axhline(len(imm_sel), color="#1E293B", lw=1.25)
    axB.tick_params(axis="both", labelsize=4.1, length=0)
    axB.set_xticklabels(["NFIC", "SLC39A8"], rotation=0, fontsize=4.7, fontweight="bold")
    for t, col in zip(axB.get_xticklabels(), [C["nfic"], C["slc39a8"]]):
        t.set_color(col)
    axB.set_yticklabels(comb.index, rotation=0, fontsize=4.0)

    # Compartment side bars on axB_bar
    n_tot = len(comb)
    n_imm = len(imm_sel)
    axB_bar.set_xlim(0, 1); axB_bar.set_ylim(0, n_tot); ns.hide_axes(axB_bar)
    axB_bar.add_patch(mpatches.Rectangle((0.35, n_tot - n_imm + 0.15), 0.55, n_imm - 0.30, fc="#3B6FB6", ec="none"))
    axB_bar.add_patch(mpatches.Rectangle((0.35, 0.15), 0.55, n_tot - n_imm - 0.30, fc="#C48712", ec="none"))
    axB_bar.text(-0.05, n_tot - n_imm * 0.5, "Synovium\n(n=218)", rotation=90, va="center", ha="right",
                 fontsize=4.5, fontweight="bold", color="#3B6FB6", clip_on=False)
    axB_bar.text(-0.05, (n_tot - n_imm) * 0.5, "Cartilage\n(n=38)", rotation=90, va="center", ha="right",
                 fontsize=4.5, fontweight="bold", color="#C48712", clip_on=False)

    import matplotlib.cm as cm
    from matplotlib.colors import Normalize
    sm = cm.ScalarMappable(norm=Normalize(-0.9, 0.9), cmap="RdBu_r")
    cb = fig.colorbar(sm, cax=caxB)
    cb.set_label("Pearson r", fontsize=4.8, labelpad=1.5)
    cb.ax.tick_params(labelsize=4.2, length=1.3, width=0.4)
    cb.outline.set_linewidth(0.4)
    ns.panel(axB, "B", "Two-compartment coupling", dx=-1.05, dy=1.065, tdx=0.18)

    # ---------------- C: Composition adjustment ---------------------------
    ax = axC
    order = [("High_Inflam_vs_Low_Inflam_KOA", "NFIC", "NFIC", "KOA state"),
             ("High_Inflam_vs_Low_Inflam_KOA", "SLC39A8", "SLC39A8", "KOA state"),
             ("RA_vs_Normal", "NFIC", "NFIC", "RA vs normal"),
             ("RA_vs_Normal", "SLC39A8", "SLC39A8", "RA vs normal")]
    ypos = np.arange(len(order))[::-1]
    for yp, (c, g, lab, grp) in zip(ypos, order):
        r = comp[(comp.contrast == c) & (comp.gene == g)].iloc[0]
        col = C["nfic"] if g == "NFIC" else C["slc39a8"]
        ax.errorbar([r.beta_unadj], [yp + 0.16], xerr=[1.96 * r.se_unadj], fmt="o", ms=3.5,
                    color="#94A3B8", ecolor="#94A3B8", capsize=1.8, lw=0.85, zorder=3)
        ax.errorbar([r.beta_adj4], [yp - 0.16], xerr=[1.96 * r.se_adj4], fmt="s", ms=3.5,
                    color=col, ecolor=col, capsize=1.8, lw=0.95, zorder=4)
    ax.axvline(0, color="#475569", lw=0.65, ls=(0, (2, 2)))
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"{lab}\n{grp}" for _, _, lab, grp in order], fontsize=4.8)
    ax.set_xlabel("Coefficient on group (95% CI, log$_2$ units)")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.0, mfc="#94A3B8", mec="#94A3B8", label="Unadjusted"),
                       Line2D([], [], ls="", marker="s", ms=3.0, mfc="#475569", mec="#475569", label="Composition-adjusted")],
              loc="upper right", fontsize=4.8, handletextpad=0.3, frameon=True,
              facecolor="white", framealpha=0.9, edgecolor="none")
    ns.soft_grid(ax, "x")
    ns.panel(ax, "C", "Survives composition adjustment", dx=-0.22, dy=1.065, tdx=0.072)

    # ---------------- D: Cell-intrinsic single-cell contrast --------------
    ax = axD
    picks = [("NFIC", "FLS_Fibroblasts", "NFIC · FLS"),
             ("NFIC", "T_cells", "NFIC · T cell"),
             ("SLC39A8", "Macrophages_Monocytes", "SLC39A8 · macrophage"),
             ("SLC39A8", "FLS_Fibroblasts", "SLC39A8 · FLS")]
    yy = np.arange(len(picks))[::-1]
    for yp, (g, ct, lab) in zip(yy, picks):
        r = sc[(sc.gene == g) & (sc.cell_type == ct)].iloc[0]
        col = C["nfic"] if g == "NFIC" else C["slc39a8"]
        ax.plot([r.mean_KOA, r.mean_RA], [yp, yp], color="#CBD5E1", lw=2.6, zorder=1, solid_capstyle="round")
        ax.scatter([r.mean_KOA], [yp], s=32, facecolor="white", edgecolor=col, lw=1.0, zorder=3)
        ax.scatter([r.mean_RA], [yp], s=32, color=col, edgecolor="white", lw=0.5, zorder=4)
        star = ns.stars(r.p)
        ax.text(1.42, yp, f"AUC {r.auc_RA_vs_KOA:.2f} {star}", va="center", ha="right",
                fontsize=4.8, fontweight="bold" if r.p < 0.05 else "normal",
                color=C["ink"] if r.p < 0.05 else C["mid"])
    ax.set_yticks(yy); ax.set_yticklabels([p[2] for p in picks], fontsize=4.9, fontweight="bold")
    for t, (g, _, _) in zip(ax.get_yticklabels(), picks):
        t.set_color(C["nfic"] if g == "NFIC" else C["slc39a8"])
    ax.set_xlim(0.0, 1.46); ax.set_ylim(-0.85, 3.45)
    ax.set_xlabel("Mean log-normalised expression per cell")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=3.4, mfc="white", mec="#475569", label="KOA"),
                       Line2D([], [], ls="", marker="o", ms=3.4, mfc="#475569", mec="#475569", label="RA")],
              loc="lower left", fontsize=4.8, handletextpad=0.3, ncol=2, frameon=True,
              facecolor="white", framealpha=0.9, edgecolor="none")
    ax.text(1.46, -0.72, "***P<0.001  **P<0.01  *P<0.05 (Mann-Whitney U)", ha="right", va="center",
            fontsize=4.1, color=C["mid"])
    ns.soft_grid(ax, "x")
    ns.panel(ax, "D", "Cell-level contrast", dx=-0.24, dy=1.065, tdx=0.072)

    ns.save_main(fig, "Figure5_Trajectory_ECM_ExternalVal")


if __name__ == "__main__":
    make_figure1()
    make_figure5()
