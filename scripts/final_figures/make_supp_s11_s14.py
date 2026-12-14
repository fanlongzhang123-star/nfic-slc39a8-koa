# -*- coding: utf-8 -*-
"""Upgraded Supplementary Figures S11, S12, S13, S14 with unified publication styling."""
import os
import sys
import json
import textwrap
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

MM = ns.MM
ns.apply_style()
C = ns.C
P = ns.get_paths()


def make_s11():
    pairs = pd.read_csv(os.path.join(P["RES"], "hardening/protein_pairs.csv"))
    prot = pd.read_csv(os.path.join(P["RES"], "hardening/protein_spatial_PXD062696.csv"))

    fig, axes = plt.subplots(1, 3, figsize=(180 * MM, 68 * MM),
                             gridspec_kw={"width_ratios": [1.0, 1.0, 1.32], "wspace": 0.34})
    for ax, gene, title, pcol in [
        (axes[0], "NFIC", "NFIC protein: lining vs sublining", C["nfic"]),
        (axes[1], "S100A9", "S100A9 protein: lining vs sublining", C["s100a9"]),
    ]:
        d = pairs[pairs.gene == gene]
        wide = d.pivot_table(index="patient", columns="layer", values="log2", aggfunc="mean").dropna()
        for _, r in wide.iterrows():
            ax.plot([0, 1], [r["S"], r["L"]], color="#CBD5E1", lw=1.15, zorder=1)
        ax.scatter(np.zeros(len(wide)), wide["S"], s=24, color="#3B82F6", edgecolors="white", lw=0.4, zorder=3, label="Sublining")
        ax.scatter(np.ones(len(wide)), wide["L"], s=24, color=pcol, edgecolors="white", lw=0.4, zorder=3, label="Lining")
        # Group mean trend line
        ax.plot([0, 1], [wide["S"].mean(), wide["L"].mean()], color=C["ink"], lw=1.8, ls="--", zorder=4)
        t, p = stats.ttest_rel(wide["L"], wide["S"])
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Sublining", "Lining"], fontsize=5.8)
        ax.set_xlim(-0.35, 1.35)
        ax.set_ylabel("log$_2$ DIA intensity", fontsize=6.0)
        if gene == "NFIC":
            ax.text(0.96, 0.96,
                    f"n = {len(wide)} paired sections\nΔ = {wide['L'].sub(wide['S']).mean():+.2f} | t = {t:+.2f}, P = {p:.4f}",
                    transform=ax.transAxes, fontsize=4.7, va="top", ha="right", color=C["ink"],
                    bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#CBD5E1", lw=0.6, alpha=0.92))
        else:
            ax.text(0.96, 0.04,
                    f"n = {len(wide)} paired sections\nΔ = {wide['L'].sub(wide['S']).mean():+.2f} | t = {t:+.2f}, P = {p:.4f}",
                    transform=ax.transAxes, fontsize=4.7, va="bottom", ha="right", color=C["ink"],
                    bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#CBD5E1", lw=0.6, alpha=0.92))
        ax.legend(loc="upper left", fontsize=4.9, frameon=False)
        ns.soft_grid(ax, "y")
        ns.panel(ax, "A" if gene == "NFIC" else "B", title, dx=-0.22, dy=1.06, tdx=0.075)

    ax = axes[2]
    order = ["COL2A1", "NFIC", "S100A9", "MMP3", "TFRC", "MMP1", "ADAMTS5", "SLC39A8"]
    vals = []
    for g in order:
        row = prot[prot.gene == g]
        vals.append(int(row.n_quant.iloc[0]) if len(row) else 0)
    colors = [C["s100a9"] if g == "SLC39A8" else (C["nfic"] if g == "NFIC" else "#334155") for g in order]
    y = np.arange(len(order))[::-1]
    ax.barh(y, vals, color=colors, height=0.60, edgecolor="white", lw=0.4)
    for yp, g, v in zip(y, order, vals):
        if v == 0:
            ax.text(0.5, yp, "not detected (8-TM membrane carrier)", va="center", fontsize=4.8,
                    fontweight="bold", color=C["s100a9"])
        else:
            ax.text(v + 0.45, yp, f"{v}/24", va="center", fontsize=4.9, color=C["ink"])
    ax.set_yticks(y); ax.set_yticklabels(order, fontsize=5.6, fontweight="bold")
    ax.set_xlim(0, 28)
    ax.set_xlabel("Sections with quantified protein (of 24)", fontsize=5.8)
    ns.soft_grid(ax, "x")
    ns.panel(ax, "C", "Protein detection in RA synovium (PXD062696)", dx=-0.18, dy=1.06, tdx=0.065)

    fig.text(0.02, 1.03, "S11", fontsize=9.0, fontweight="bold", color=C["ink"])
    fig.text(0.065, 1.03, "Protein-level spatial validation of the NFIC–S100A9 axis in human RA synovium",
             fontsize=7.6, fontweight="bold", color=C["ink"])
    ns.save_png_only(fig, "FigureS11_Protein_Spatial_Validation")


def make_s12():
    null = json.load(open(os.path.join(P["RES"], "hardening/null_calibration.json")))
    arr = np.load(os.path.join(P["RES"], "hardening/rand_pair_auc.npy"), allow_pickle=True).item()
    perm_store = np.load(os.path.join(P["RES"], "hardening/label_perm_auc.npy"), allow_pickle=True).item()
    labels = {
        "GSE89408_OA_internal": "GSE89408 OA\n(internal)",
        "GSE77298_RA": "GSE77298 RA",
        "GSE82107_KOA": "GSE82107 KOA",
        "GSE114007_cartilage": "GSE114007\ncartilage",
    }

    fig, axes = plt.subplots(1, 2, figsize=(175 * MM, 74 * MM), gridspec_kw={"wspace": 0.22})
    rng = np.random.default_rng(11)
    for idx, (ax, key, letter, title) in enumerate([
        (axes[0], "random_pair", "A", "Random 2-gene pairs (n = 500)"),
        (axes[1], "label_perm", "B", "Label permutation (n = 200)"),
    ]):
        for i, k in enumerate(labels):
            v = np.array(arr[k]) if key == "random_pair" else np.array(perm_store[k])
            p = null[key][k]["p_emp"]
            obs = null[key][k]["obs"]
            if len(v) < 5:
                v = np.array([null[key][k]["mean"]])
            else:
                ns.half_violin(ax, i - 0.04, v, side="left", color="#64748B", width=0.28, alpha=0.35)
                ax.boxplot([v], positions=[i + 0.04], widths=0.09, patch_artist=True, showfliers=False,
                           medianprops=dict(color="white", lw=0.8),
                           boxprops=dict(facecolor="#64748B", edgecolor="none", alpha=0.75),
                           whiskerprops=dict(color="#64748B", lw=0.6),
                           capprops=dict(color="#64748B", lw=0.5), zorder=3)
            ax.scatter(i + 0.14 + rng.uniform(-0.04, 0.04, len(v)), v, s=2.0,
                       color="#94A3B8", alpha=0.40, lw=0, rasterized=True, zorder=2)
            ax.scatter([i], [obs], marker="*", s=72, color=C["s100a9"], edgecolors="white", lw=0.5, zorder=6)
            ax.text(i, 1.02, f"P = {p:.2f}", ha="center", va="bottom", fontsize=5.4,
                    fontweight="bold" if p < 0.10 else "normal", color="#7F1D1D")
        ax.axhline(0.5, ls=(0, (2, 2)), color="#94A3B8", lw=0.55, zorder=1)
        ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels.values(), fontsize=5.3)
        ax.set_xlim(-0.55, len(labels) - 0.45); ax.set_ylim(0.0, 1.12)
        ax.set_ylabel("External AUC", fontsize=6.0)
        ns.soft_grid(ax, "y")
        ns.panel(ax, letter, title, dx=-0.15, dy=1.05, tdx=0.058)

    fig.text(0.02, 1.03, "S12", fontsize=9.0, fontweight="bold", color=C["ink"])
    fig.text(0.065, 1.03, "Null calibration of the exploratory 2-gene classifier (red stars: observed AUC)",
             fontsize=7.6, fontweight="bold", color=C["ink"])
    ns.save_png_only(fig, "FigureS12_Classifier_Null_Calibration")


def make_s13():
    ccc = pd.read_csv(os.path.join(P["RES"], "scrna/scrna_cell_cell_communication.csv"))
    cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].sort_values("Comm_Score", ascending=False).head(9)
    genes = sorted(set(cc["Ligand"]) | set(cc["Receptor"]))
    go = json.load(open(os.path.join(P["DATA"], "references/GO_Biological_Process_2023.json"), encoding="utf-8"))
    bg = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_gse89408_expr.csv.gz"), index_col=0, usecols=[0]).index.tolist()

    import gseapy as gp
    enr = gp.enrich(gene_list=genes, gene_sets=go, background=bg, outdir=None, verbose=False, no_plot=True).results
    enr[["k", "n"]] = enr["Overlap"].str.split("/", expand=True).astype(int)
    enr["Short"] = enr["Term"].str.split(" (GO:", regex=False).str[0]
    keep = [
        "Positive Regulation Of MAPK Cascade", "Inflammatory Response",
        "Positive Regulation Of Intracellular Signal Transduction",
        "Positive Regulation Of Protein Kinase B Signaling",
        "Positive Regulation Of Peptidyl-Tyrosine Phosphorylation",
        "Receptor Internalization", "Receptor-Mediated Endocytosis",
    ]
    enr = enr[enr["Short"].isin(keep)].copy()
    enr["ratio"] = enr["k"] / len(genes)
    enr = enr.sort_values("P-value", ascending=False).reset_index(drop=True)
    term_genes = {r["Short"]: [g for g in str(r["Genes"]).split(";") if g in genes] for _, r in enr.iterrows()}
    terms = enr["Short"].tolist()
    genes_connected = [g for g in genes if any(g in term_genes[t] for t in terms)]

    cmap = LinearSegmentedColormap.from_list("pval", ["#C23B33", "#E88B4D", "#9B8AC4", "#4A3A8A"])
    pl = np.log10(enr["P-value"].values)
    norm = Normalize(vmin=pl.min(), vmax=pl.max())
    gpal = ["#2B5C8F", "#87B5DF", "#D97724", "#F4B47B", "#2D8A68", "#7CC69E",
            "#C23B33", "#EB938E", "#7B5EA7", "#B8A5D4", "#8C564B"]
    gene_col = {g: gpal[i % len(gpal)] for i, g in enumerate(genes)}

    fig = plt.figure(figsize=(180 * MM, 76 * MM))
    axs = fig.add_axes([0.075, 0.11, 0.500, 0.74])
    axd = fig.add_axes([0.590, 0.11, 0.255, 0.74])
    axl = fig.add_axes([0.865, 0.11, 0.115, 0.74])

    axs.set_xlim(0, 1); axs.set_ylim(0, 1); ns.hide_axes(axs)
    axd.set_ylim(0, 1)

    gap = 0.014
    def _stack(w):
        span = 1.0 - gap * (len(w) - 1); pos, y = {}, 1.0
        for k, v in w.items():
            h = span * v / sum(w.values()); pos[k] = (y - h, y); y -= h + gap
        return pos

    g_w = {g: 2.8 + sum(1 for t in terms if g in term_genes[t]) for g in genes_connected}
    t_w = {t: 1.0 + len(term_genes[t]) for t in terms}
    gpos, tpos = _stack(g_w), _stack(t_w)
    xg0, xg1, xt0, xt1 = 0.02, 0.055, 0.56, 0.595
    g_cur = {g: gpos[g][1] for g in genes_connected}; t_in = {t: tpos[t][1] for t in terms}

    def _ribbon(xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.40):
        t = np.linspace(0, 1, 70); dx = (xb - xa) / 3.0
        xs = (1 - t) ** 3 * xa + 3 * (1 - t) ** 2 * t * (xa + dx) + 3 * (1 - t) * t ** 2 * (xb - dx) + t ** 3 * xb
        y0 = (1 - t) ** 3 * ya0 + 3 * (1 - t) ** 2 * t * ya0 + 3 * (1 - t) * t ** 2 * yb0 + t ** 3 * yb0
        y1 = (1 - t) ** 3 * ya1 + 3 * (1 - t) ** 2 * t * ya1 + 3 * (1 - t) * t ** 2 * yb1 + t ** 3 * yb1
        axs.fill_between(xs, y0, y1, color=color, alpha=alpha, lw=0, zorder=2)

    for t in reversed(terms):
        for g in term_genes[t]:
            hg = (gpos[g][1] - gpos[g][0]) / max(g_w[g], 1e-9)
            ht = (tpos[t][1] - tpos[t][0]) / max(t_w[t], 1e-9)
            _ribbon(xg1, xt0, g_cur[g] - hg, g_cur[g], t_in[t] - ht, t_in[t], gene_col[g])
            g_cur[g] -= hg; t_in[t] -= ht

    for g, (lo, hi) in gpos.items():
        axs.add_patch(mpatches.FancyBboxPatch((xg0, lo), xg1 - xg0, hi - lo,
                      boxstyle="round,pad=0.0006,rounding_size=0.005", fc=gene_col[g], ec="none", zorder=4))
        axs.text(xg0 - 0.015, 0.5 * (lo + hi), g, ha="right", va="center",
                 fontsize=5.2, fontweight="bold", color=C["ink"])

    for t, (lo, hi) in tpos.items():
        yc = 0.5 * (lo + hi)
        axs.add_patch(mpatches.FancyBboxPatch((xt0, lo), xt1 - xt0, hi - lo,
                      boxstyle="round,pad=0.0006,rounding_size=0.005", fc="#526071", ec="none", zorder=4))
        axs.text(xt1 + 0.015, yc, "\n".join(textwrap.wrap(t, 28)),
                 ha="left", va="center", fontsize=4.9, color=C["ink"], linespacing=1.12)
        # Subtle dashed guide across to bubble plot
        axs.plot([0.97, 1.00], [yc, yc], color="#CBD5E1", lw=0.65, ls="--", clip_on=False)

    for _, r in enr.iterrows():
        lo, hi = tpos[r["Short"]]
        yc = 0.5 * (lo + hi)
        axd.axhline(yc, color="#E2E8F0", lw=0.65, ls="--", zorder=0)
        axd.scatter(r["ratio"], yc, s=26 + 32 * (r["k"] - 2),
                    color=cmap(norm(np.log10(r["P-value"]))), edgecolors="white", lw=0.7, zorder=5)
    axd.set_xlim(0.20, 0.54); axd.set_yticks([])
    axd.set_xlabel("Gene ratio (of 11 unique L–R genes)", fontsize=5.6)
    axd.tick_params(axis="x", labelsize=5.2)
    ns.soft_grid(axd, "x")
    axd.spines["left"].set_visible(False)

    ns.panel(axs, "A", "Ligand–receptor genes to GO Biological Process", dx=-0.09, dy=1.05, tdx=0.055)
    ns.panel(axd, "B", "Enrichment ratio & P", dx=-0.02, dy=1.05, tdx=0.085)

    sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cax = axl.inset_axes([0.06, 0.55, 0.24, 0.34])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("P value", fontsize=5.2)
    ticks = [t for t in [np.log10(1e-7), np.log10(1e-6), np.log10(1e-5)] if norm.vmin <= t <= norm.vmax]
    cb.set_ticks(ticks); cb.set_ticklabels([f"{10**t:.0e}" for t in ticks])
    cb.ax.tick_params(labelsize=4.6)
    cb.outline.set_linewidth(0.35)
    axl.text(0.06, 0.43, "Gene count", fontsize=5.2, fontweight="bold", transform=axl.transAxes)
    for j, k in enumerate([3, 4, 5]):
        axl.scatter([0.16], [0.33 - j * 0.085], s=26 + 32 * (k - 2), color=C["ink"], transform=axl.transAxes, clip_on=False)
        axl.text(0.38, 0.33 - j * 0.085, str(k), fontsize=5.0, va="center", transform=axl.transAxes)
    axl.axis("off")

    fig.text(0.015, 0.965, "S13", fontsize=9.0, fontweight="bold", color=C["ink"])
    fig.text(0.058, 0.965, "GO enrichment of prioritized synovial-to-damaged-chondrocyte crosstalk genes",
             fontsize=7.6, fontweight="bold", color=C["ink"])
    fig.text(0.015, 0.018,
             "Six unique ligand–receptor axes from the top nine interactions; 8 of 11 unique genes annotate to the seven enriched GO terms (SDC1, SDC4, MMP1 not annotated).",
             fontsize=4.2, color=C["mid"])
    ns.save_png_only(fig, "FigureS13_GO_Enrichment_Crosstalk")


def make_s14():
    shap = pd.read_csv(os.path.join(P["RES"], "stage3/stage3_shap_lasso_ra_vs_normal.csv"), index_col=0)
    summ = pd.read_csv(os.path.join(P["RES"], "stage3/stage3_shap_summary.csv")).set_index("gene")
    expr = pd.read_csv(os.path.join(P["RES"], "stage1/discovery_gse89408_expr.csv.gz"), index_col=0)
    summ = summ[summ["coef"].abs() > 1e-8].sort_values("mean_abs_shap", ascending=False)
    genes = summ.index.tolist()
    X = expr.loc[genes, shap.index].T.values.astype(float)
    Z = (X - X.mean(0)) / (X.std(0) + 1e-8)
    rng = np.random.default_rng(7)
    order = genes[::-1]

    fig = plt.figure(figsize=(125 * MM, 86 * MM))
    ax = fig.add_axes([0.18, 0.16, 0.53, 0.70])
    axb = fig.add_axes([0.735, 0.16, 0.135, 0.70])
    cax = fig.add_axes([0.895, 0.25, 0.016, 0.45])
    norm = Normalize(vmin=-2.2, vmax=2.2)

    for k, g in enumerate(order):
        ax.scatter(shap[g].values, k + rng.uniform(-0.26, 0.26, len(shap)),
                   c=Z[:, genes.index(g)], cmap="coolwarm", norm=norm,
                   s=3.4, lw=0, alpha=0.88, rasterized=True, zorder=3)
    ax.axvline(0, color="#64748B", lw=0.6, zorder=1)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=5.4)
    for t in ax.get_yticklabels():
        if t.get_text() == "S100A9":
            t.set_fontweight("bold"); t.set_color(C["s100a9"])
        elif t.get_text() == "SLC39A8":
            t.set_fontweight("bold"); t.set_color(C["slc39a8"])
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("SHAP value (RA-like vs normal)", fontsize=6.2)
    ns.soft_grid(ax, "x")

    axb.barh(range(len(order)), summ.loc[order, "mean_abs_shap"].values, height=0.60,
             color="#4C6E8A", alpha=0.88, lw=0)
    axb.set_yticks([]); axb.set_ylim(-0.7, len(order) - 0.3)
    axb.set_xlabel("mean |SHAP|", fontsize=5.2, labelpad=1.5)
    axb.tick_params(labelsize=4.6, length=1.3, width=0.4)
    for s in ("top", "right", "left"):
        axb.spines[s].set_visible(False)

    cb = fig.colorbar(ScalarMappable(norm=norm, cmap="coolwarm"), cax=cax)
    cb.set_label("Standardised expr. (z)", fontsize=5.0, labelpad=1.5)
    cb.ax.tick_params(labelsize=4.4, length=1.2)
    cb.outline.set_linewidth(0.35)

    fig.text(0.02, 0.935, "S14", fontsize=8.8, fontweight="bold", color=C["ink"])
    fig.text(0.095, 0.935, "Model attribution of the L1-regularised core-hub classifier",
             fontsize=7.2, fontweight="bold", color=C["ink"])
    fig.text(0.02, 0.015,
             "L1 logistic model, 289 candidate genes, 192 samples (164 RA-like / 28 normal), discovery-level 10-fold CV, 14 non-zero features; ranking only, not external validation",
             fontsize=4.6, color=C["mid"])
    ns.save_png_only(fig, "FigureS14_SHAP_LASSO")


if __name__ == "__main__":
    make_s11()
    make_s12()
    make_s13()
    make_s14()
