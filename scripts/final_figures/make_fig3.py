# -*- coding: utf-8 -*-
"""Upgraded Figure 3: Single-cell synovial atlas, cell-type localization,
3-column cross-tissue Sankey crosstalk, and heatstrip + smooth pseudotime trajectories.
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import make_interp_spline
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

CT = {
    "FLS_Fibroblasts": ("FLS", "#4F86B8"),
    "Macrophages_Monocytes": ("Macrophage", "#E09B2D"),
    "T_cells": ("T cell", "#3E9B6F"),
    "Endothelial": ("Endothelial", "#C04D42"),
    "B_Plasma_cells": ("B/plasma", "#856BB3"),
    "Mast_cells": ("Mast cell", "#B3922E"),
}
SND_LBL = {
    "RA_Syn_FLS": "RA FLS", "RA_Syn_Tcell": "RA T cell", "RA_Syn_Macro": "RA macro",
    "RA_Syn_B_Plasma": "RA B/plasma", "KOA_Syn_Tcell": "KOA T cell",
    "KOA_Syn_Macro": "KOA macro", "KOA_Syn_FLS": "KOA FLS",
}
RCV_LBL = {
    "Damaged_Chondrocyte": "Damaged\nchondrocyte",
    "Intact_Chondrocyte": "Intact\nchondrocyte",
    "KOA_Syn_FLS": "KOA FLS",
}


def _sankey_ribbon(ax, xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.38, zorder=2):
    t = np.linspace(0, 1, 64)
    dx = (xb - xa) * 0.44
    xs = (1 - t) ** 3 * xa + 3 * (1 - t) ** 2 * t * (xa + dx) + 3 * (1 - t) * t ** 2 * (xb - dx) + t ** 3 * xb
    y0 = (1 - t) ** 3 * ya0 + 3 * (1 - t) ** 2 * t * ya0 + 3 * (1 - t) * t ** 2 * yb0 + t ** 3 * yb0
    y1 = (1 - t) ** 3 * ya1 + 3 * (1 - t) ** 2 * t * ya1 + 3 * (1 - t) * t ** 2 * yb1 + t ** 3 * yb1
    ax.fill_between(xs, y0, y1, color=color, alpha=alpha, lw=0, zorder=zorder)


def make_figure3():
    cache = pd.read_csv(os.path.join(P["RES"], "scrna/scrna_umap_and_dpt_cache.csv"), index_col=0)
    expr_ct = pd.read_csv(os.path.join(P["RES"], "scrna/scrna_core_genes_by_celltype.csv"), index_col=0)
    ccc = pd.read_csv(os.path.join(P["RES"], "scrna/scrna_cell_cell_communication.csv"))

    fig = plt.figure(figsize=(W, 198.0 * MM))

    # Row 1: UMAP (A) + Heatmap (B)
    axA = fig.add_axes([0.045, 0.755, 0.305, 0.188])
    axA_bar = fig.add_axes([0.068, 0.700, 0.162, 0.042])
    axA_leg = fig.add_axes([0.238, 0.696, 0.096, 0.050])
    axCb = fig.add_axes([0.485, 0.935, 0.380, 0.011])
    axB = fig.add_axes([0.485, 0.720, 0.380, 0.210])
    caxB = fig.add_axes([0.880, 0.750, 0.009, 0.140])

    # Row 2: 3-column Sankey (C left) + Receptor bubble strip (C right)
    axC = fig.add_axes([0.035, 0.370, 0.535, 0.245])
    axC2 = fig.add_axes([0.650, 0.378, 0.310, 0.225])

    # Row 3: Macrophage (D) + Chondrocyte (E) with top expression heatstrips
    axD_top = fig.add_axes([0.080, 0.268, 0.365, 0.032])
    axD = fig.add_axes([0.080, 0.050, 0.365, 0.212])
    axE_top = fig.add_axes([0.560, 0.268, 0.365, 0.032])
    axE = fig.add_axes([0.560, 0.050, 0.365, 0.212])

    # ---------------- A: Synovial UMAP + Composition Inset ----------------
    ax = axA
    syn = cache[cache["tissue"] == "Synovium"].copy()
    pos = {
        "FLS_Fibroblasts": (-0.02, 0.78, "left"),
        "Mast_cells": (0.28, 0.99, "center"),
        "T_cells": (0.64, 0.99, "center"),
        "B_Plasma_cells": (0.94, 0.90, "center"),
        "Macrophages_Monocytes": (0.99, 0.56, "right"),
        "Endothelial": (0.95, 0.05, "right"),
    }
    for ct, (lab, col) in CT.items():
        m = (syn["cell_type"] == ct).values
        if m.sum() == 0:
            continue
        xs = syn.loc[m, "UMAP_1"].values
        ys = syn.loc[m, "UMAP_2"].values
        ax.scatter(xs, ys, s=1.1, c=col, lw=0, alpha=0.58, rasterized=True, zorder=2)
        fx, fy, ha = pos[ct]
        ax.text(fx, fy, f"{lab} ({m.sum():,})", transform=ax.transAxes,
                ha=ha, va="bottom" if fy > 0.5 else "top", fontsize=4.4, color=col,
                fontweight="bold", zorder=6,
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=col, lw=0.45, alpha=0.88))

    ns.hide_axes(ax)
    ax.margins(0.08)
    # Clean UMAP arrows well clear of point clouds and composition inset
    ax.annotate("", xy=(0.24, -0.030), xytext=(-0.020, -0.030), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.65, color=C["mid"], mutation_scale=4.5),
                annotation_clip=False)
    ax.annotate("", xy=(-0.020, 0.16), xytext=(-0.020, -0.030), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=0.65, color=C["mid"], mutation_scale=4.5),
                annotation_clip=False)
    ax.text(0.255, -0.033, "UMAP1", fontsize=4.3, va="center", ha="left", color=C["mid"], transform=ax.transAxes)
    ax.text(-0.042, 0.175, "UMAP2", fontsize=4.3, va="bottom", ha="center", color=C["mid"], rotation=90, transform=ax.transAxes)
    ns.panel(ax, "A", "Synovial atlas (11,625 cells)", dx=-0.05, dy=1.08, tdx=0.075)

    # Cell-type proportion strip placed BELOW the UMAP: keeps the point cloud and the
    # UMAP1 axis annotation fully visible, and carries its own colour key.
    comp_ct = pd.crosstab(syn["disease"], syn["cell_type"], normalize="index") * 100.0
    dis_order = [d for d in ["KOA", "RA"] if d in comp_ct.index]
    keep_ct = [ct for ct, (_l, _c) in CT.items()
               if ct in comp_ct.columns and float(comp_ct[ct].max()) >= 2.0]
    drop_ct = [ct for ct in comp_ct.columns if ct not in keep_ct]
    if drop_ct:
        comp_ct["Other"] = comp_ct[drop_ct].sum(axis=1)
    series = [(CT.get(ct, ("Other", "#CBD5E1"))[0], CT.get(ct, ("Other", "#CBD5E1"))[1], ct,
               float(comp_ct[ct].max())) for ct in keep_ct]
    if drop_ct:
        series.append(("Other", "#CBD5E1", "Other", float(comp_ct["Other"].max())))
    series = [s for s in series if s[3] > 0]
    for yi, dis in enumerate(dis_order):
        left = 0.0
        for _lab, col, ct, _mx in series:
            val = float(comp_ct.loc[dis, ct]) if ct in comp_ct.columns else 0.0
            axA_bar.barh([yi], [val], left=left, height=0.64, color=col, edgecolor="white", lw=0.3)
            left += val
    axA_bar.set_yticks(range(len(dis_order)))
    axA_bar.set_yticklabels(dis_order, fontsize=4.2, fontweight="bold")
    axA_bar.set_xlim(0, 100); axA_bar.set_xticks([0, 50, 100])
    axA_bar.set_xticklabels(["0", "50", "100%"], fontsize=3.9)
    axA_bar.tick_params(length=1.2, pad=1)
    # (title moved into the colour-key column to keep the UMAP1 axis label clear)
    for sp in ("top", "right"):
        axA_bar.spines[sp].set_visible(False)

    # Colour key for the composition strip
    axA_leg.set_xlim(0, 1); axA_leg.set_ylim(0, 1)
    ns.hide_axes(axA_leg)
    axA_leg.text(0.02, 1.00, "Cell composition (%)", fontsize=3.8, fontweight="bold",
                 va="bottom", ha="left", color=C["mid"])
    _n = max(len(series), 1)
    _step = 0.82 / _n
    for i, (lab, col, _ct, _mx) in enumerate(series):
        cy = 0.86 - (i + 0.5) * _step
        axA_leg.add_patch(mpatches.Rectangle((0.02, cy - 0.055), 0.10, 0.11, fc=col, ec="none"))
        axA_leg.text(0.16, cy, lab, fontsize=3.7, va="center", ha="left", color=C["ink"])

    # ---------------- B: Annotated Localization Heatmap -------------------
    ax = axB
    cat = {
        "NFIC": "TF", "TCF7L1": "TF", "BATF": "TF", "SLC39A8": "regulator",
        "MMP13": "effector", "CD44": "effector", "ITGB1": "effector", "TLR4": "effector",
        "S100A9": "marker", "CSF1": "marker", "TFRC": "marker", "SELL": "marker",
    }
    genes = [g for g in ["NFIC", "TCF7L1", "BATF", "SLC39A8", "MMP13", "CD44",
                         "ITGB1", "TLR4", "S100A9", "CSF1", "TFRC", "SELL"]
             if g in expr_ct.index]
    order = [c for c in ["B_Plasma_cells", "T_cells", "Macrophages_Monocytes", "Mast_cells",
                         "FLS_Fibroblasts", "Chondrocytes", "Endothelial"]
             if c in expr_ct.columns]
    hm = expr_ct.loc[genes, order].copy()
    hm.columns = [CT.get(c, ("Chondrocyte",))[0] for c in hm.columns]
    hz = (hm.sub(hm.mean(axis=1), axis=0)).div(hm.std(axis=1) + 1e-8, axis=0)

    sns.heatmap(hz, cmap="RdBu_r", center=0, annot=True, fmt=".1f", annot_kws={"size": 4.6},
                linewidths=0.45, linecolor="white", ax=ax, cbar=True,
                cbar_ax=caxB, vmin=-2, vmax=2, cbar_kws=dict(ticks=[-2, 0, 2]))
    caxB.tick_params(labelsize=4.2, length=1.2, width=0.35)
    caxB.set_ylabel("z-score", fontsize=4.6, labelpad=1.5)
    if ax.collections and ax.collections[0].colorbar:
        ax.collections[0].colorbar.outline.set_linewidth(0.35)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=32, ha="right", fontsize=4.7)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=4.9)
    ax.tick_params(length=0)

    cat_col = {"TF": C["nfic"], "regulator": C["slc39a8"], "effector": "#6B5B95", "marker": "#C48712"}
    for tick, g in zip(ax.get_yticklabels(), genes):
        tick.set_color(cat_col[cat[g]])
        tick.set_fontweight("bold")

    # Top compartment strip with direct legible group titles
    axCb.set_xlim(0, len(order)); axCb.set_ylim(0, 1); ns.hide_axes(axCb)
    comps = [(0, 4, "#4F86B8", "Immune"), (4, 6, "#C08A5A", "Stromal"), (6, 7, "#C04D42", "Vasc.")]
    for x0, x1, fcol, flab in comps:
        axCb.add_patch(mpatches.Rectangle((x0 + 0.04, 0.0), (x1 - x0) - 0.08, 0.34, fc=fcol, ec="none"))
        axCb.text(0.5 * (x0 + x1), 0.45, flab, ha="center", va="bottom",
                  fontsize=4.5, fontweight="bold", color=fcol)

    # Clear readable functional class legend positioned cleanly below B without touching C2
    leg_cls = [mpatches.Patch(fc=cat_col[k], label=k) for k in ["TF", "regulator", "effector", "marker"]]
    ax.legend(handles=leg_cls, loc="upper center", bbox_to_anchor=(0.48, -0.18),
              ncol=4, fontsize=4.4, handlelength=0.75, columnspacing=0.9, frameon=False)
    ns.panel(ax, "B", "Cell-type expression z-score", dx=-0.20, dy=1.15, tdx=0.070)

    # ---------------- C: 3-Column Cross-Tissue Sankey + Bubble Strip ------
    ax = axC
    cand_ccc = ccc[ccc["Lig_In_CandSet1"]].copy()
    cand_ccc["Pair"] = cand_ccc["Ligand"] + "–" + cand_ccc["Receptor"]

    # Top 6 prioritized pairs to Damaged Chondrocyte
    dmg_agg = (cand_ccc[cand_ccc["Receiver"] == "Damaged_Chondrocyte"]
               .groupby(["Ligand", "Receptor", "Pair"])
               .agg(comm=("Comm_Score", "sum"), senders=("Sender", "nunique"), recpct=("Rec_Pct", "mean"))
               .reset_index().sort_values("comm", ascending=False).head(6).reset_index(drop=True))
    top6 = dmg_agg["Pair"].tolist()

    cand_ccc["AxisGrp"] = np.where(cand_ccc["Pair"].isin(top6), cand_ccc["Pair"], "Other cand. L–R")
    senders = [s for s in ["RA_Syn_FLS", "RA_Syn_Macro", "RA_Syn_Tcell", "RA_Syn_B_Plasma",
                           "KOA_Syn_Macro", "KOA_Syn_Tcell", "KOA_Syn_FLS"] if s in set(cand_ccc["Sender"])]
    axes_col = top6 + ["Other cand. L–R"]
    receivers = [r for r in ["Damaged_Chondrocyte", "Intact_Chondrocyte", "KOA_Syn_FLS"]
                 if r in set(cand_ccc["Receiver"])]

    s_tot = cand_ccc.groupby("Sender")["Comm_Score"].sum().reindex(senders).fillna(0)
    a_tot = cand_ccc.groupby("AxisGrp")["Comm_Score"].sum().reindex(axes_col).fillna(0)
    r_tot = cand_ccc.groupby("Receiver")["Comm_Score"].sum().reindex(receivers).fillna(0)

    def _stack(series, gap=0.016):
        vals = series.values
        tot = vals.sum()
        span = 1.0 - gap * (len(vals) - 1)
        pos, y = {}, 1.0
        for k, v in zip(series.index, vals):
            h = span * v / max(tot, 1e-9)
            pos[k] = (y - h, y)
            y -= h + gap
        return pos

    spos = _stack(s_tot, gap=0.014)
    apos = _stack(a_tot, gap=0.018)
    rpos = _stack(r_tot, gap=0.026)

    ax.set_xlim(0.0, 1.0); ax.set_ylim(-0.04, 1.03); ns.hide_axes(ax)
    x_s0, x_s1 = 0.145, 0.178
    x_a0, x_a1 = 0.455, 0.488
    x_r0, x_r1 = 0.775, 0.808

    # Column headers
    ax.text(0.5 * (x_s0 + x_s1), 1.015, "Synovial senders", ha="center", va="bottom",
            fontsize=4.8, fontweight="bold", color=C["ink"])
    ax.text(0.5 * (x_a0 + x_a1), 1.015, "Candidate L–R axes", ha="center", va="bottom",
            fontsize=4.8, fontweight="bold", color=C["ink"])
    ax.text(0.5 * (x_r0 + x_r1), 1.015, "Target receivers", ha="center", va="bottom",
            fontsize=4.8, fontweight="bold", color=C["ink"])

    # Ribbons: Sender -> AxisGrp (colored by RA/KOA sender if top6, pale grey if Other)
    sa_mat = cand_ccc.groupby(["Sender", "AxisGrp"])["Comm_Score"].sum().unstack(fill_value=0)
    ar_mat = cand_ccc.groupby(["AxisGrp", "Receiver"])["Comm_Score"].sum().unstack(fill_value=0)

    s_cur = {k: spos[k][1] for k in senders}
    a_in = {k: apos[k][1] for k in axes_col}
    for s in senders:
        scol = C["ra"] if s.startswith("RA") else C["koa_low"]
        for a in axes_col:
            v = float(sa_mat.loc[s, a]) if (s in sa_mat.index and a in sa_mat.columns) else 0.0
            if v <= 0:
                continue
            hs = (spos[s][1] - spos[s][0]) * v / s_tot[s]
            ha_ = (apos[a][1] - apos[a][0]) * v / a_tot[a]
            is_top = a in top6
            _sankey_ribbon(ax, x_s1, x_a0, s_cur[s] - hs, s_cur[s], a_in[a] - ha_, a_in[a],
                           scol if is_top else "#CBD5E1", alpha=0.40 if is_top else 0.22,
                           zorder=3 if is_top else 1)
            s_cur[s] -= hs
            a_in[a] -= ha_

    # Ribbons: AxisGrp -> Receiver (highlight flows into Damaged_Chondrocyte!)
    a_out = {k: apos[k][1] for k in axes_col}
    r_cur = {k: rpos[k][1] for k in receivers}
    pair_pal = ["#B83B35", "#D96B27", "#C48712", "#0F766E", "#234B8E", "#6B5B95"]
    acol_map = {p: pair_pal[i] for i, p in enumerate(top6)}
    acol_map["Other cand. L–R"] = "#94A3B8"

    for a in axes_col:
        for r in receivers:
            v = float(ar_mat.loc[a, r]) if (a in ar_mat.index and r in ar_mat.columns) else 0.0
            if v <= 0:
                continue
            ha_ = (apos[a][1] - apos[a][0]) * v / a_tot[a]
            hr = (rpos[r][1] - rpos[r][0]) * v / r_tot[r]
            is_dmg_top = (a in top6) and (r == "Damaged_Chondrocyte")
            col_r = acol_map[a] if is_dmg_top else ("#CBD5E1" if a not in top6 else acol_map[a])
            _sankey_ribbon(ax, x_a1, x_r0, a_out[a] - ha_, a_out[a], r_cur[r] - hr, r_cur[r],
                           col_r, alpha=0.50 if is_dmg_top else 0.16,
                           zorder=4 if is_dmg_top else 1)
            a_out[a] -= ha_
            r_cur[r] -= hr

    # Draw node blocks & labels
    for s in senders:
        lo, hi = spos[s]
        scol = C["ra"] if s.startswith("RA") else C["koa_low"]
        ax.add_patch(mpatches.FancyBboxPatch((x_s0, lo), x_s1 - x_s0, hi - lo,
                     boxstyle="round,pad=0.001,rounding_size=0.005", fc=scol, ec="none", zorder=5))
        ax.text(x_s0 - 0.012, 0.5 * (lo + hi), SND_LBL[s], ha="right", va="center",
                fontsize=4.5, fontweight="bold", color=scol)

    for a in axes_col:
        lo, hi = apos[a]
        fc = acol_map[a]
        ax.add_patch(mpatches.FancyBboxPatch((x_a0, lo), x_a1 - x_a0, hi - lo,
                     boxstyle="round,pad=0.001,rounding_size=0.005", fc=fc, ec="none", zorder=5))
        ax.text(x_a1 + 0.012, 0.5 * (lo + hi), a, ha="left", va="center",
                fontsize=4.4 if a in top6 else 4.1,
                fontweight="bold" if a in top6 else "normal",
                color=C["ink"] if a in top6 else C["mid"],
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.84),
                zorder=6)

    rcv_col = {"Damaged_Chondrocyte": "#C24D2C", "Intact_Chondrocyte": "#4F8A6B", "KOA_Syn_FLS": "#5C6F84"}
    for r in receivers:
        lo, hi = rpos[r]
        rc = rcv_col[r]
        ax.add_patch(mpatches.FancyBboxPatch((x_r0, lo), x_r1 - x_r0, hi - lo,
                     boxstyle="round,pad=0.001,rounding_size=0.005", fc=rc, ec="none", zorder=5))
        ax.text(x_r1 + 0.014, 0.5 * (lo + hi), RCV_LBL[r], ha="left", va="center",
                fontsize=4.6, fontweight="bold", color=rc)

    ns.panel(ax, "C", "Cross-tissue synovial-to-chondrocyte crosstalk", dx=-0.03, dy=1.06, tdx=0.042)

    # Right subpanel C2: Prioritized Damaged Chondrocyte L-R bubble rank
    ax = axC2
    dmg_plot = dmg_agg.iloc[::-1].reset_index(drop=True)
    for i, r in dmg_plot.iterrows():
        col_p = acol_map[r["Pair"]]
        ax.plot([0, r["comm"]], [i, i], color="#DCE3EA", lw=1.6, zorder=1)
        ax.scatter([r["comm"]], [i], s=18 + 26 * (r["senders"] ** 1.45),
                   color=col_p, edgecolors="white", lw=0.6, zorder=4)
        s_cnt = int(r['senders'])
        ax.text(r["comm"] + dmg_plot["comm"].max() * 0.085, i,
                f"{100*r['recpct']:.0f}% rec+ ({s_cnt} {'sender' if s_cnt == 1 else 'senders'})",
                va="center", ha="left", fontsize=4.3, color=C["ink"])
    ax.set_yticks(range(len(dmg_plot)))
    ax.set_yticklabels(dmg_plot["Pair"], fontsize=4.8, fontweight="bold")
    for t, p_nm in zip(ax.get_yticklabels(), dmg_plot["Pair"]):
        t.set_color(acol_map[p_nm])
    ax.set_xlim(0, dmg_plot["comm"].max() * 1.85)
    ax.set_ylim(-0.6, len(dmg_plot) - 0.4)
    ax.set_xlabel("Communication score to damaged chondrocyte", fontsize=5.4)
    ax.set_title("Prioritized axes to damaged chondrocyte", fontsize=5.6, fontweight="bold", loc="left", pad=4)
    ns.soft_grid(ax, "x")

    # ---------------- D & E: Pseudotime Heatstrip + Smooth Curves ---------
    def _traj_block(ax_strip, ax_curve, df, pt_col, genes_, letter, title):
        from statsmodels.nonparametric.smoothers_lowess import lowess
        x = df[pt_col].values.astype(float)
        x = (pd.Series(x).rank(method="average").values - 0.5) / len(x)
        edges = np.unique(np.quantile(x, np.linspace(0.0, 1.0, 17)))
        edges[0] -= 1e-9; edges[-1] += 1e-9
        nb = len(edges) - 1
        centers = 0.5 * (edges[:-1] + edges[1:])
        rng = np.random.default_rng(11)

        strip_mat = []
        end_pts = []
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
                    bs = np.array([rng.choice(v, len(v), replace=True).mean() for _ in range(180)])
                    blo[i], bhi[i] = np.percentile(bs, [2.5, 97.5])
            good = np.isfinite(mu)
            cg = centers[good]
            m0, s0 = np.nanmean(mu), np.nanstd(mu) + 1e-8
            zz = (mu[good] - m0) / s0
            zlo = (blo[good] - m0) / s0
            zhi = (bhi[good] - m0) / s0

            strip_mat.append(zz)
            # Smooth curve + smooth CI ribbon via cubic spline over dense grid
            fo = lowess(zz, cg, frac=0.58, return_sorted=True)
            xd = np.linspace(cg.min(), cg.max(), 120)
            sp_mu = make_interp_spline(fo[:, 0], fo[:, 1], k=min(3, len(fo) - 1))(xd)
            sp_lo = make_interp_spline(cg, lowess(zlo, cg, frac=0.65, return_sorted=True)[:, 1], k=3)(xd)
            sp_hi = make_interp_spline(cg, lowess(zhi, cg, frac=0.65, return_sorted=True)[:, 1], k=3)(xd)

            ax_curve.fill_between(xd, sp_lo, sp_hi, color=col, alpha=0.14, lw=0, zorder=2)
            ax_curve.plot(xd, sp_mu, color=col, lw=1.65, zorder=4)
            ax_curve.scatter(cg, zz, s=5.0, color=col, alpha=0.45, edgecolors="none", zorder=3)
            end_pts.append([float(sp_mu[-1]), g, col])

        # De-conflict endpoint gene labels anchored strictly to smoothed curve end
        end_pts.sort(key=lambda t: t[0])
        min_gap = 0.42
        for i in range(1, len(end_pts)):
            if end_pts[i][0] - end_pts[i - 1][0] < min_gap:
                end_pts[i][0] = end_pts[i - 1][0] + min_gap
        for y_lab, g, col in end_pts:
            ax_curve.text(1.015, y_lab, g, color=col, fontsize=4.9, va="center", ha="left",
                          fontweight="bold" if g in ("NFIC", "SLC39A8", "S100A9", "SOX9") else "normal",
                          transform=ax_curve.get_yaxis_transform())

        ax_curve.axhline(0, color="#CBD5E1", lw=0.5, ls=(0, (2, 2)), zorder=1)
        ax_curve.set_xlim(0.0, 1.0)
        ax_curve.set_ylim(-2.5, 2.75)
        ax_curve.set_xlabel("Normalized diffusion pseudotime")
        ax_curve.set_ylabel("Expression (z of bin means)")
        ns.soft_grid(ax_curve)

        # Top pseudotime heatstrip
        sm = np.array(strip_mat)
        ax_strip.imshow(sm, aspect="auto", cmap="RdBu_r", vmin=-2.0, vmax=2.0, interpolation="bilinear")
        ax_strip.set_xticks([])
        ax_strip.set_yticks(range(len(genes_)))
        ax_strip.set_yticklabels([g for g, _ in genes_], fontsize=4.3, fontweight="bold")
        for t, (_, col) in zip(ax_strip.get_yticklabels(), genes_):
            t.set_color(col)
        ax_strip.tick_params(length=0)
        for sp in ("top", "right", "bottom", "left"):
            ax_strip.spines[sp].set_linewidth(0.4)
            ax_strip.spines[sp].set_color("#CBD5E1")
        ns.panel(ax_strip, letter, title, dx=-0.18, dy=1.22, tdx=0.070)

    mac = cache[cache["cell_type"] == "Macrophages_Monocytes"].dropna(subset=["Macro_DPT"]).copy()
    _traj_block(axD_top, axD, mac, "Macro_DPT",
                [("NFIC", C["nfic"]), ("SLC39A8", C["slc39a8"]), ("S100A9", C["s100a9"])],
                "D", "Macrophage maturation trajectory")

    chon = cache[cache["cell_type"] == "Chondrocytes"].dropna(subset=["Chon_DPT"]).copy()
    _traj_block(axE_top, axE, chon, "Chon_DPT",
                [("SLC39A8", C["slc39a8"]), ("SOX9", C["sox9"]), ("NFIC", C["nfic"])],
                "E", "Chondrocyte dedifferentiation trajectory")

    ns.save_main(fig, "Figure3_SingleCell_Atlas_And_Trajectories")


if __name__ == "__main__":
    make_figure3()
