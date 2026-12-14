
import os, sys, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.path as mpath
from matplotlib.patches import PathPatch
from matplotlib.lines import Line2D
import seaborn as sns

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "manuscript_figures")
ART = os.path.join(ROOT, "figures", "_artifact_mirror")
TIF = os.path.join(ROOT, "submission_package", "02_Figures")

import nature_style as ns
MM = ns.MM
W = 180 * MM
ns.apply_style()
C = ns.C
CT = {"FLS_Fibroblasts": ("FLS", "#5B8DB8"), "Macrophages_Monocytes": ("Macrophage", "#DFA23C"),
      "T_cells": ("T cell", "#5FA277"), "Endothelial": ("Endothelial", "#B8564C"),
      "B_Plasma_cells": ("B/plasma", "#8E7BB5"), "Mast_cells": ("Mast cell", "#B99A3A")}
RCV = {"KOA_Syn_FLS": "KOA FLS", "Damaged_Chondrocyte": "Damaged\nchondrocyte",
       "Intact_Chondrocyte": "Intact\nchondrocyte"}
SND = {"RA_Syn_FLS": "RA FLS", "RA_Syn_Tcell": "RA T cell", "RA_Syn_Macro": "RA macro",
       "RA_Syn_B_Plasma": "RA B/plasma", "KOA_Syn_Tcell": "KOA T cell", "KOA_Syn_Macro": "KOA macro",
       "KOA_Syn_FLS": "KOA FLS"}


def ax_at(fig, x, y, w, h):
    return fig.add_axes([x, y, w, h])


def make_figure3():
    cache = pd.read_csv(os.path.join(RES, "scrna/scrna_umap_and_dpt_cache.csv"), index_col=0)
    expr_ct = pd.read_csv(os.path.join(RES, "scrna/scrna_core_genes_by_celltype.csv"), index_col=0)
    pt_corr = pd.read_csv(os.path.join(RES, "scrna/scrna_pseudotime_correlations.csv"), index_col=0)

    fig = plt.figure(figsize=(W, 196 * MM))
    axA = ax_at(fig, 0.075, 0.715, 0.235, 0.240)
    axB = ax_at(fig, 0.470, 0.705, 0.315, 0.238)
    axCb = ax_at(fig, 0.470, 0.946, 0.315, 0.007)
    caxB = ax_at(fig, 0.803, 0.755, 0.007, 0.125)
    axC = ax_at(fig, 0.030, 0.392, 0.300, 0.258)
    axC2 = ax_at(fig, 0.395, 0.400, 0.345, 0.240)
    axD = ax_at(fig, 0.075, 0.055, 0.360, 0.240)
    axE = ax_at(fig, 0.545, 0.055, 0.360, 0.240)

    # ---------------- A UMAP ----------------
    ax = axA
    syn = cache[cache["tissue"] == "Synovium"]
    pos = {"FLS_Fibroblasts": (0.02, 0.66, "left"), "T_cells": (0.60, 0.99, "center"),
           "B_Plasma_cells": (0.86, 0.92, "center"),
           "Macrophages_Monocytes": (0.98, 0.62, "right"),
           "Endothelial": (0.86, 0.05, "center"), "Mast_cells": (0.24, 0.99, "center")}
    for ct, (lab, col) in CT.items():
        m = (syn["cell_type"] == ct).values
        if m.sum() == 0:
            continue
        xs = syn.loc[m, "UMAP_1"].values
        ys = syn.loc[m, "UMAP_2"].values
        ax.scatter(xs, ys, s=0.9, c=col, lw=0, alpha=0.55, rasterized=True, zorder=2)
        fx, fy, ha = pos.get(ct, (0.5, 1.0, "center"))
        ax.text(fx, fy, "%s (%d)" % (lab, m.sum()), transform=ax.transAxes,
                ha=ha, va="bottom" if fy > 0.5 else "top", fontsize=4.1, color=col,
                fontweight="bold", zorder=6,
                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.6))
    ax.set_xticks([]); ax.set_yticks([])
    for s in ("top", "right", "bottom", "left"):
        ax.spines[s].set_visible(False)
    ax.annotate("", xy=(0.10, -0.035), xytext=(-0.01, -0.035), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.5, color=C["mid"], mutation_scale=3.5),
                annotation_clip=False)
    ax.annotate("", xy=(-0.01, 0.09), xytext=(-0.01, -0.035), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.5, color=C["mid"], mutation_scale=3.5),
                annotation_clip=False)
    ax.text(0.112, -0.055, "UMAP1", fontsize=3.9, va="top", ha="left", color=C["mid"])
    ax.text(-0.028, 0.10, "UMAP2", fontsize=3.9, ha="right", va="bottom",
            color=C["mid"], rotation=90)
    ax.margins(0.05)
    ns.panel(ax, "A", "Synovial atlas (11,625 cells)", dx=-0.29, dy=1.045, tdx=0.11)

    # ---------------- B annotated localization heatmap ----------------
    ax = axB
    cat = {"NFIC": "TF", "TCF7L1": "TF", "BATF": "TF", "SLC39A8": "regulator",
           "MMP13": "effector", "CD44": "effector", "ITGB1": "effector", "TLR4": "effector",
           "S100A9": "marker", "CSF1": "marker", "TFRC": "marker", "SELL": "marker"}
    genes = [g for g in ["NFIC", "TCF7L1", "BATF", "SLC39A8",
                         "MMP13", "CD44", "ITGB1", "TLR4",
                         "S100A9", "CSF1", "TFRC", "SELL"]
             if g in expr_ct.index]
    order = [c for c in ["B_Plasma_cells", "T_cells", "Macrophages_Monocytes", "Mast_cells",
                         "FLS_Fibroblasts", "Chondrocytes", "Endothelial"]
             if c in expr_ct.columns]
    fam = {"B_Plasma_cells": "immune", "T_cells": "immune", "Macrophages_Monocytes": "immune",
           "Mast_cells": "immune", "FLS_Fibroblasts": "stromal", "Chondrocytes": "stromal",
           "Endothelial": "vascular"}
    hm = expr_ct.loc[genes, order].copy()
    hm.columns = [CT.get(c, ("Chondrocyte",))[0] for c in hm.columns]
    hz = (hm.sub(hm.mean(axis=1), axis=0)).div(hm.std(axis=1) + 1e-8, axis=0)
    sns.heatmap(hz, cmap="RdBu_r", center=0, annot=True, fmt=".1f", annot_kws={"size": 4.5},
                linewidths=0.35, linecolor="white", ax=ax, cbar=True,
                cbar_ax=caxB, vmin=-2, vmax=2, cbar_kws=dict(ticks=[-2, 0, 2]))
    caxB.tick_params(labelsize=3.9, length=1.1, width=0.3)
    caxB.set_ylabel("z-score", fontsize=4.2, labelpad=2)
    caxB.yaxis.set_label_position("right")
    caxB.yaxis.tick_right()
    try:
        ax.collections[0].colorbar.outline.set_linewidth(0.3)
    except Exception:
        pass
    ax.set_xticklabels(ax.get_xticklabels(), rotation=35, ha="right", fontsize=4.2)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=4.5)
    ax.tick_params(length=0)

    cat_col = {"TF": C["nfic"], "regulator": C["slc39a8"], "effector": "#6B5B95", "marker": "#C9A227"}
    fam_col = {"immune": "#5B8DB8", "stromal": "#C08A5A", "vascular": "#B8564C"}
    for tick, g in zip(ax.get_yticklabels(), genes):
        tick.set_color(cat_col[cat[g]])
        tick.set_fontweight("bold")
    for i, c in enumerate(order):
        axCb.add_patch(mpatches.Rectangle((i, 0), 1, 1, fc=fam_col[fam[c]], ec="white", lw=0.4))
    axCb.set_xlim(0, len(order)); axCb.set_ylim(0, 1); axCb.axis("off")
    leg = [mpatches.Patch(fc=cat_col[k], label=k) for k in ["TF", "regulator", "effector", "marker"]]
    leg2 = [mpatches.Patch(fc=fam_col[k], label=k) for k in ["immune", "stromal", "vascular"]]
    fig.legend(handles=leg, loc="upper left", bbox_to_anchor=(0.445, 0.672), ncol=4, fontsize=3.6,
               handlelength=0.55, columnspacing=0.6, handletextpad=0.2, frameon=False)
    fig.legend(handles=leg2, loc="upper left", bbox_to_anchor=(0.640, 0.672), ncol=3, fontsize=3.6,
               handlelength=0.55, columnspacing=0.6, handletextpad=0.2, frameon=False)
    ns.panel(ax, "B", "Cell-type localization", dx=-0.32, dy=1.055, tdx=0.075)

    # ---------------- C chord ----------------
    _panel_c(axC, axC2, fig)
    ns.panel(axC, "C", "Crosstalk network", dx=-0.10, dy=1.035, tdx=0.10)

    # ---------------- D / E pseudotime ----------------
    def _traj(ax, df, pt_col, genes_, letter, title):
        from statsmodels.nonparametric.smoothers_lowess import lowess
        x = df[pt_col].values.astype(float)
        x = (pd.Series(x).rank(method="average").values - 0.5) / len(x)
        edges = np.unique(np.quantile(x, np.linspace(0.0, 1.0, 17)))
        edges[0] -= 1e-9
        edges[-1] += 1e-9
        nb = len(edges) - 1
        centers = 0.5 * (edges[:-1] + edges[1:])
        rng = np.random.default_rng(11)
        for g, col in genes_:
            y = df[g].values.astype(float)
            ok = np.isfinite(x) & np.isfinite(y)
            xs, ys = x[ok], y[ok]
            mu = np.full(nb, np.nan); blo = np.full(nb, np.nan); bhi = np.full(nb, np.nan)
            for i in range(nb):
                m = (xs >= edges[i]) & (xs < edges[i + 1])
                if m.sum() >= 15:
                    v = ys[m]
                    mu[i] = v.mean()
                    bs = np.array([rng.choice(v, len(v), replace=True).mean() for _ in range(160)])
                    blo[i], bhi[i] = np.percentile(bs, [2.5, 97.5])
            good = np.isfinite(mu)
            m0, s0 = np.nanmean(mu), np.nanstd(mu) + 1e-8
            ax.fill_between(centers[good], (blo[good] - m0) / s0, (bhi[good] - m0) / s0,
                            color=col, alpha=0.13, lw=0, zorder=2)
            zz = (mu[good] - m0) / s0
            fo = lowess(zz, centers[good], frac=0.55, return_sorted=True)
            ax.plot(fo[:, 0], fo[:, 1], color=col, lw=1.5, zorder=4)
            ax.scatter(centers[good], zz, s=3.2, color=col, alpha=0.5, edgecolors="none", zorder=3)
            ax.text(1.02, zz[-1], g, color=col, fontsize=4.2, va="center", ha="left",
                    fontweight="bold" if g in ("NFIC", "SLC39A8") else "normal")
        ax.set_xlim(0, 1.0)
        ax.set_ylim(-2.5, 2.7)
        ax.set_xlabel("Normalized diffusion pseudotime")
        ax.set_ylabel("Expression (z of bin means)")
        ns.soft_grid(ax)
        ns.panel(ax, letter, title, dx=-0.20, dy=1.05, tdx=0.09)

    mac = cache[cache["cell_type"] == "Macrophages_Monocytes"].dropna(subset=["Macro_DPT"]).copy()
    _traj(axD, mac, "Macro_DPT",
          [("NFIC", C["nfic"]), ("SLC39A8", C["slc39a8"]), ("S100A9", C["s100a9"])],
          "D", "Macrophage maturation")
    chon = cache[cache["cell_type"] == "Chondrocytes"].dropna(subset=["Chon_DPT"]).copy()
    _traj(axE, chon, "Chon_DPT",
          [("SLC39A8", C["slc39a8"]), ("SOX9", C["sox9"]), ("NFIC", C["nfic"])],
          "E", "Chondrocyte dedifferentiation")

    ns.save(fig, OUT, "Figure3_SingleCell_Atlas_And_Trajectories", art_dir=ART, tif_dir=TIF)


def _arc(t0, t1, R, n=80):
    t = np.linspace(t0, t1, n)
    return np.c_[R * np.cos(t), R * np.sin(t)]


def _ribbon(ax, t0a, t1a, t0b, t1b, color, R=1.0, alpha=0.30):
    pa = _arc(t0a, t1a, R)
    pb = _arc(t0b, t1b, R)
    verts = [tuple(pa[0])]
    codes = [mpath.Path.MOVETO]
    for p in pa[1:]:
        verts.append(tuple(p)); codes.append(mpath.Path.LINETO)
    verts += [(0, 0), tuple(pb[0])]
    codes += [mpath.Path.CURVE3, mpath.Path.CURVE3]
    for p in pb[1:]:
        verts.append(tuple(p)); codes.append(mpath.Path.LINETO)
    verts += [(0, 0), tuple(pa[0])]
    codes += [mpath.Path.CURVE3, mpath.Path.CURVE3]
    verts.append(tuple(pa[0])); codes.append(mpath.Path.CLOSEPOLY)
    ax.add_patch(PathPatch(mpath.Path(verts, codes), facecolor=color, edgecolor="none",
                           alpha=alpha, lw=0, zorder=2))


def _panel_c(ax, ax2, fig):
    ccc = pd.read_csv(os.path.join(RES, "scrna/scrna_cell_cell_communication.csv"))
    senders = [s for s in ["RA_Syn_FLS", "RA_Syn_Tcell", "RA_Syn_Macro", "RA_Syn_B_Plasma",
                           "KOA_Syn_Tcell", "KOA_Syn_Macro", "KOA_Syn_FLS"] if s in set(ccc.Sender)]
    receivers = [r for r in ["KOA_Syn_FLS", "Damaged_Chondrocyte", "Intact_Chondrocyte"]
                 if r in set(ccc.Receiver)]
    mat = (ccc.pivot_table(index="Sender", columns="Receiver", values="Comm_Score", aggfunc="sum")
             .reindex(index=senders, columns=receivers).fillna(0.0))
    tot = mat.sum(axis=1).add(mat.sum(axis=0), fill_value=0)

    ax.set_xlim(-1.62, 1.62); ax.set_ylim(-1.62, 1.62); ax.axis("off")
    gap = 0.035
    span = 2 * np.pi - gap * (len(senders) + len(receivers))
    node_total = mat.values.sum()
    ang = {}
    cur = np.deg2rad(100)
    for s in senders:
        w = span * mat.loc[s].sum() / node_total
        ang[s] = (cur, cur + w); cur += w + gap
    for r in receivers:
        w = span * mat[r].sum() / node_total
        ang[r] = (cur, cur + w); cur += w + gap

    cur_s = {s: ang[s][0] for s in senders}
    cur_r = {r: ang[r][0] for r in receivers}
    for s in senders:
        col = C["ra"] if s.startswith("RA") else C["koa_low"]
        for r in receivers:
            v = mat.loc[s, r]
            if v <= 0:
                continue
            w_s = (ang[s][1] - ang[s][0]) * v / mat.loc[s].sum()
            w_r = (ang[r][1] - ang[r][0]) * v / mat[r].sum()
            _ribbon(ax, cur_s[s], cur_s[s] + w_s, cur_r[r], cur_r[r] + w_r, col)
            cur_s[s] += w_s; cur_r[r] += w_r
    for s in senders:
        col = C["ra"] if s.startswith("RA") else C["koa_low"]
        t = np.linspace(*ang[s], 60)
        ax.plot(np.cos(t) * 1.01, np.sin(t) * 1.01, color=col, lw=4.2, solid_capstyle="butt", zorder=4)
        mid = np.mean(ang[s]); r_t = 1.16
        ha = "right" if np.cos(mid) < -0.15 else ("left" if np.cos(mid) > 0.15 else "center")
        ax.text(np.cos(mid) * r_t, np.sin(mid) * r_t, SND.get(s, s), ha=ha, va="center",
                fontsize=3.7, color=col, fontweight="bold")
    for r in receivers:
        t = np.linspace(*ang[r], 60)
        ax.plot(np.cos(t) * 1.01, np.sin(t) * 1.01, color="#C9A227", lw=4.2,
                solid_capstyle="butt", zorder=4)
        mid = np.mean(ang[r]); r_t = 1.16
        ha = "left" if np.cos(mid) > 0.15 else ("right" if np.cos(mid) < -0.15 else "center")
        ax.text(np.cos(mid) * r_t, np.sin(mid) * r_t, RCV.get(r, r), ha=ha, va="center",
                fontsize=3.7, color="#8A6A2A", fontweight="bold")
    ax.legend(handles=[Line2D([], [], color=C["ra"], lw=2.2, label="RA sender"),
                       Line2D([], [], color=C["koa_low"], lw=2.2, label="KOA sender"),
                       Line2D([], [], color="#C9A227", lw=2.2, label="receiver")],
              loc="lower center", bbox_to_anchor=(0.5, -0.03), ncol=3, fontsize=3.5,
              handlelength=1.1, columnspacing=0.8, frameon=False)

    # right: prioritized pairs
    cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].copy()
    agg = (cc.groupby(["Ligand", "Receptor"])
             .agg(comm=("Comm_Score", "sum"), senders=("Sender", "nunique"),
                  recpct=("Rec_Pct", "mean")).reset_index()
             .sort_values("comm", ascending=False).head(6).reset_index(drop=True))
    agg["pair"] = agg["Ligand"] + "-" + agg["Receptor"]
    agg = agg.iloc[::-1]
    ax2.set_xlim(0, agg["comm"].max() * 1.35)
    ax2.set_ylim(-0.7, len(agg) - 0.3)
    for i, (_, r) in enumerate(agg.iterrows()):
        ax2.plot([0, r["comm"]], [i, i], color="#DDE2E6", lw=1.4, zorder=1)
        ax2.scatter([r["comm"]], [i], s=10 + 7 * r["senders"], color=C["ra"], alpha=0.9,
                    edgecolors="white", lw=0.4, zorder=4)
        ax2.text(r["comm"] + agg["comm"].max() * 0.04, i,
                 "%.0f%% receptor+" % (100 * r["recpct"]), va="center", fontsize=3.8, color=C["mid"])
    ax2.set_yticks(range(len(agg)))
    ax2.set_yticklabels(agg["pair"], fontsize=4.3)
    ax2.set_xlabel("communication score to damaged chondrocyte")
    ax2.tick_params(length=0)
    for s in ("top", "right"):
        ax2.spines[s].set_visible(False)
    ax2.text(0, len(agg) - 0.05, "dot size = number of sender states", fontsize=3.7,
             color=C["mid"], va="bottom")
    ns.soft_grid(ax2, "x")


if __name__ == "__main__":
    make_figure3()
