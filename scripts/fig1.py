
import os, sys, json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import ConvexHull
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.image as mpimg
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
MM = ns.MM
W = 180 * MM
ns.apply_style()
C = ns.C
LR = dict(legend=4.9, tick=5.4)


def hull(ax, x, y, color, alpha=0.08, lw=0.55):
    pts = np.c_[np.asarray(x, float), np.asarray(y, float)]
    if len(pts) < 3:
        return
    try:
        h = ConvexHull(pts)
    except Exception:
        return
    poly = pts[h.vertices]
    ax.fill(poly[:, 0], poly[:, 1], color=color, alpha=alpha, lw=0, zorder=1)
    ax.plot(np.r_[poly[:, 0], poly[0, 0]], np.r_[poly[:, 1], poly[0, 1]],
            color=color, lw=lw, alpha=0.8, zorder=2)


def axes_at(fig, x, y, w, h):
    return fig.add_axes([x, y, w, h])


# =========================================================== FIGURE 1 =======
def make_figure1():
    expr_m = pd.read_csv(os.path.join(RES, "stage1/discovery_microarray_expr.csv.gz"), index_col=0)
    meta_m = pd.read_csv(os.path.join(RES, "stage1/discovery_microarray_meta.csv")).set_index("GSM")
    expr_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    meta_r = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_meta.csv")).set_index("GSM")
    sub_oa = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv")).set_index("GSM")
    conc = pd.read_csv(os.path.join(RES, "stage2/stage2_concordant_immune_cells.csv"))

    fig = plt.figure(figsize=(W, 126 * MM))
    axA = axes_at(fig, 0.105, 0.595, 0.365, 0.315)
    axB = axes_at(fig, 0.560, 0.595, 0.415, 0.315)
    axC = axes_at(fig, 0.105, 0.085, 0.365, 0.320)
    axD = axes_at(fig, 0.560, 0.085, 0.415, 0.320)

    # --- A discovery PCA ---------------------------------------------------
    ax = axA
    sub = expr_m.var(axis=1).nlargest(2000).index
    X = expr_m.loc[sub].T.values
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    U, S, Vt = np.linalg.svd(X - X.mean(0), full_matrices=False)
    pcs = U[:, :2] * S[:2]
    var = (S ** 2 / (S ** 2).sum())[:2] * 100
    grp = meta_m.loc[expr_m.columns, "group"].values
    coh = meta_m.loc[expr_m.columns, "cohort"].values
    colmap = {"Normal": C["normal"], "OA": C["oa"], "RA": C["ra"]}
    for g in ["Normal", "OA", "RA"]:
        for ch, mk in [("GSE55235", "o"), ("GSE55457", "^")]:
            m = (grp == g) & (coh == ch)
            ax.scatter(pcs[m, 0], pcs[m, 1], s=9, c=colmap[g], marker=mk,
                       edgecolors="white", linewidths=0.25, alpha=0.95, zorder=3)
        m = grp == g
        hull(ax, pcs[m, 0], pcs[m, 1], colmap[g])
        off = {"Normal": 0.8, "OA": -2.2, "RA": 1.4}[g]
        cx, cy = np.median(pcs[m, 0]), np.median(pcs[m, 1]) + off
        ax.text(cx, cy, g, ha="center", va="bottom", fontsize=5.8, color=colmap[g],
                fontweight="bold", zorder=9,
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    ax.set_xlabel("PC1 (%.1f%%)" % var[0]); ax.set_ylabel("PC2 (%.1f%%)" % var[1])
    ax.set_xticks([]); ax.set_yticks([])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.margins(0.05)
    leg = [Line2D([], [], ls="", marker="o", ms=2.6, mfc="#4A4A4A", mec="white", label="GSE55235"),
           Line2D([], [], ls="", marker="^", ms=3.0, mfc="#4A4A4A", mec="white", label="GSE55457")]
    ax.legend(handles=leg, loc="lower left", fontsize=LR["legend"], handletextpad=0.3,
              borderpad=0.1, labelspacing=0.2)
    ns.panel(ax, "A", "Synovial immune continuum", dx=-0.205, dy=1.075)

    # --- B stage-resolved continuum ---------------------------------------
    ax = axB
    sub = expr_r.var(axis=1).nlargest(2500).index
    Xr = expr_r.loc[sub].T.values
    Xr = (Xr - Xr.mean(0)) / (Xr.std(0) + 1e-9)
    U, S, Vt = np.linalg.svd(Xr - Xr.mean(0), full_matrices=False)
    pcs = U[:, :2] * S[:2]
    var = (S ** 2 / (S ** 2).sum())[:2] * 100
    stage = meta_r.loc[expr_r.columns, "group_detail"].copy()
    for g, r in sub_oa.iterrows():
        if g in stage.index:
            stage.loc[g] = r["KOA_Subtype"]
    order = [("Normal", "Healthy (28)", C["normal"], "o", 6),
             ("Low_Inflam_KOA", "Low-inflam KOA (10)", C["koa_low"], "s", 11),
             ("High_Inflam_RA_like_KOA", "High-inflam KOA (12)", C["koa_high"], "D", 12),
             ("Arthralgia", "Arthralgia (10)", C["arthralgia"], "^", 9),
             ("UA", "Undiff. arthritis (6)", C["ua"], "P", 10),
             ("RA_early", "Early RA (57)", C["ra_early"], "o", 6),
             ("RA_established", "Established RA (95)", C["ra_late"], "o", 6)]
    for k, lbl, col, mk, sz in order:
        m = (stage == k).values
        ax.scatter(pcs[m, 0], pcs[m, 1], s=sz, c=col, marker=mk, alpha=0.80,
                   edgecolors="none", label=lbl, zorder=3 if "KOA" in k else 2)
    for k, col in [("Normal", C["normal"]), ("RA_established", C["ra_late"])]:
        m = (stage == k).values
        hull(ax, pcs[m, 0], pcs[m, 1], col)
    ax.set_xlabel("PC1 (%.1f%%)" % var[0]); ax.set_ylabel("PC2 (%.1f%%)" % var[1])
    ax.set_xticks([]); ax.set_yticks([])
    ax.margins(0.05)
    ax.legend(loc="lower left", fontsize=LR["legend"], handletextpad=0.3, labelspacing=0.16,
              borderpad=0.3, frameon=True, facecolor="white", framealpha=0.9, edgecolor="none")
    ns.panel(ax, "B", "Stage-resolved joint continuum", dx=-0.16, dy=1.075)

    # --- C cross-platform shared features ---------------------------------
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
    c_micro, c_rna = "#2B5C7A", "#B4693C"
    ax.hlines(y, d["RNA_Rho"], d["Micro_Rho"], color="#D9DEE2", lw=2.0, zorder=1)
    ax.scatter(d["RNA_Rho"], y, s=12, marker="D", facecolor="white", edgecolor=c_rna, lw=0.7, zorder=3)
    ax.scatter(d["Micro_Rho"], y, s=12, color=c_micro, edgecolor="white", lw=0.3, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(d["name"], fontsize=5.2)
    ax.set_xlim(0.25, 0.87); ax.set_ylim(-0.8, len(d) - 0.2)
    ax.set_xlabel("Trend Spearman r (normal to KOA to RA)")
    ns.soft_grid(ax, "x")
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=2.4, mfc=c_micro, mec="white", label="microarray"),
                       Line2D([], [], ls="", marker="D", ms=2.2, mfc="white", mec=c_rna, label="RNA-seq")],
              loc="lower left", bbox_to_anchor=(0.50, 1.002), ncol=2, fontsize=LR["legend"],
              handletextpad=0.2, columnspacing=1.1, borderpad=0.0, borderaxespad=0.0)
    ns.panel(ax, "C", "14 shared features", dx=-0.245, dy=1.075)

    # --- D KOA subtypes ----------------------------------------------------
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
            ns.half_violin(ax, i + off, zz, side=side, color=col, width=0.19, alpha=0.45)
            ax.boxplot([zz], positions=[i + off * 0.5], widths=0.06, patch_artist=True,
                       showfliers=False, medianprops=dict(color="white", lw=0.7),
                       boxprops=dict(facecolor=col, edgecolor="none", lw=0, alpha=0.95),
                       whiskerprops=dict(color=col, lw=0.5),
                       capprops=dict(color=col, lw=0.35), zorder=4)
            ax.scatter(i + off + rng.uniform(-0.05, 0.05, len(zz)), zz, s=1.0,
                       color="#2B2B2B", alpha=0.35, lw=0, zorder=5)
        _, pstore[i] = stats.mannwhitneyu(hi[k], lo[k], alternative="two-sided")
    zall = np.concatenate([np.r_[a, b] for a, b in zstore.values()])
    top = zall.max() + 0.22
    for i in range(len(names)):
        pv = pstore[i]
        ax.plot([i - 0.17, i - 0.17, i + 0.17, i + 0.17], [top - 0.09, top, top, top - 0.09],
                lw=0.5, color=C["mid"], clip_on=False)
        ax.text(i, top + 0.04, ns.p_text(pv).replace("P = ", "P="), ha="center", va="bottom",
                fontsize=4.8, color=C["ink"] if pv < 0.05 else C["mid"], clip_on=False)
    ax.axhline(0, color="#CDD2D6", lw=0.45, zorder=0)
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names, fontsize=5.2)
    ax.set_ylim(np.concatenate([np.r_[a, b] for a, b in zstore.values()]).min() - 0.35,
                np.concatenate([np.r_[a, b] for a, b in zstore.values()]).max() + 0.62)
    ax.set_ylabel("Within-KOA z-score")
    ax.set_xlim(-0.55, len(names) - 0.45)
    ns.soft_grid(ax, "y")
    h = [mpatches.Patch(facecolor=C["koa_low"], label="Low-inflam (10)"),
         mpatches.Patch(facecolor=C["koa_high"], label="High-inflam (12)")]
    ax.legend(handles=h, loc="lower right", ncol=2, fontsize=LR["legend"],
              handlelength=0.7, handletextpad=0.3, borderpad=0.1, labelspacing=0.25,
              columnspacing=1.1, frameon=True, facecolor="white", framealpha=0.9, edgecolor="none",
              bbox_to_anchor=(1.005, 1.005), borderaxespad=0.0)
    ns.panel(ax, "D", "Two KOA inflammatory states", dx=-0.245, dy=1.075)

    ns.save(fig, OUT, "Figure1_MultiCohort_Immune_Subtypes", art_dir=ART, tif_dir=TIF)

if __name__ == "__main__":
    make_figure1()
