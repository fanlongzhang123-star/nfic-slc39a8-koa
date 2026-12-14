
# -*- coding: utf-8 -*-
"""Draft of the restyled Figure 3C: ligand/receptor genes -> enriched GO terms (Sankey) + gene-ratio bubble panel."""
import json, textwrap
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
import gseapy as gp

RES = "ra_koa_study/results/"
REF = "ra_koa_study/data/references/"

ccc = pd.read_csv(RES + "scrna/scrna_cell_cell_communication.csv")
cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].sort_values("Comm_Score", ascending=False).head(9)
genes = sorted(set(cc["Ligand"]) | set(cc["Receptor"]))
go = json.load(open(REF + "GO_Biological_Process_2023.json", encoding="utf-8"))
bg = pd.read_csv(RES + "stage1/discovery_gse89408_expr.csv.gz", index_col=0, usecols=[0]).index.tolist()
enr = gp.enrich(gene_list=genes, gene_sets=go, background=bg, outdir=None, verbose=False, no_plot=True).results
enr[["k", "n"]] = enr["Overlap"].str.split("/", expand=True).astype(int)
enr = enr[enr["k"] >= 3].sort_values("P-value")
# keep 7 non-redundant terms
KEEP = ["Positive Regulation Of MAPK Cascade", "Inflammatory Response", "Positive Regulation Of Intracellular Signal Transduction",
        "Positive Regulation Of Protein Kinase B Signaling", "Positive Regulation Of Peptidyl-Tyrosine Phosphorylation",
        "Receptor Internalization", "Receptor-Mediated Endocytosis"]
enr = enr[enr["Term"].str.split(" (GO:", regex=False).str[0].isin(KEEP)].copy()
enr["Short"] = enr["Term"].str.split(" (GO:", regex=False).str[0]
enr["ratio"] = enr["k"] / len(genes)
enr = enr.sort_values("P-value", ascending=False).reset_index(drop=True)   # bottom = most significant? keep p asc top
print(enr[["Short", "k", "n", "ratio", "P-value", "Adjusted P-value"]].to_string(index=False))

term_genes = {r["Short"]: str(r["Genes"]).split(";") for _, r in enr.iterrows()}
term_genes = {t: [g for g in gs if g in genes] for t, gs in term_genes.items()}
colors = plt.cm.tab20(np.linspace(0, 1, len(genes)))
gene_col = dict(zip(genes, colors))

fig = plt.figure(figsize=(15.6, 4.9))
gs = fig.add_gridspec(1, 3, width_ratios=[3.15, 1.35, 0.42], wspace=0.05,
                      left=0.055, right=0.965, top=0.86, bottom=0.12)
axs = fig.add_subplot(gs[0, 0]); axd = fig.add_subplot(gs[0, 1]); axl = fig.add_subplot(gs[0, 2])
axs.set_xlim(0, 1); axs.set_ylim(0, 1); axs.axis("off")
axd.set_ylim(0, 1)

terms = enr["Short"].tolist()
ng, nt = len(genes), len(terms)
gap = 0.012
def stack(weights):
    span = 1 - gap * (len(weights) - 1)
    pos, y = {}, 1.0
    for k, w in weights.items():
        h = span * w / sum(weights.values())
        pos[k] = (y - h, y); y -= h + gap
    return pos

g_w = {g: sum(1 for t in terms if g in term_genes[t]) for g in genes}
t_w = {t: len(term_genes[t]) for t in terms}
gp_ = stack(g_w); tp = stack(t_w)
xg0, xg1 = 0.02, 0.055
xt0, xt1 = 0.60, 0.645
g_cur = {g: gp_[g][1] for g in genes}
t_in = {t: tp[t][1] for t in terms}

def ribbon(xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.42):
    t = np.linspace(0, 1, 80); dx = (xb - xa) / 3.0
    xs = (1-t)**3*xa + 3*(1-t)**2*t*(xa+dx) + 3*(1-t)*t**2*(xb-dx) + t**3*xb
    def ys(a, b): return (1-t)**3*a + 3*(1-t)**2*t*a + 3*(1-t)*t**2*b + t**3*b
    axs.fill_between(xs, ys(ya0, yb0), ys(ya1, yb1), color=color, alpha=alpha, lw=0, zorder=2)

for t in reversed(terms):
    for g in term_genes[t]:
        hg = (gp_[g][1] - gp_[g][0]) / max(g_w[g], 1)
        ht = (tp[t][1] - tp[t][0]) / max(t_w[t], 1)
        ribbon(xg1, xt0, g_cur[g]-hg, g_cur[g], t_in[t]-ht, t_in[t], gene_col[g])
        g_cur[g] -= hg; t_in[t] -= ht

for g, (lo, hi) in gp_.items():
    axs.add_patch(mpatches.FancyBboxPatch((xg0, lo), xg1-xg0, hi-lo, boxstyle="round,pad=0.0006,rounding_size=0.006",
                  fc=gene_col[g], ec="none", alpha=0.95, zorder=4))
    axs.text(xg0-0.008, (lo+hi)/2, g, ha="right", va="center", fontsize=9.2, fontweight="bold", color="#1F2937")
for t, (lo, hi) in tp.items():
    axs.add_patch(mpatches.FancyBboxPatch((xt0, lo), xt1-xt0, hi-lo, boxstyle="round,pad=0.0006,rounding_size=0.006",
                  fc="#475569", ec="none", alpha=0.92, zorder=4))
    axs.text(xt1+0.008, (lo+hi)/2, "\n".join(textwrap.wrap(t, 26)), ha="left", va="center", fontsize=8.6, color="#0F172A")

cmap = LinearSegmentedColormap.from_list("pval", ["#5E3C99", "#B2ABD2", "#FDAE61", "#D7191C"])
pvals = enr["P-value"].values
norm = Normalize(vmin=np.log10(pvals).min(), vmax=np.log10(pvals).max())
for i, r in enr.iterrows():
    lo, hi = tp[r["Short"]]
    axd.scatter(r["ratio"], (lo+hi)/2, s=60 + 190*(r["k"]-3), color=cmap(norm(np.log10(r["P-value"]))),
                edgecolors="white", lw=0.9, zorder=5)
axd.set_xlim(0, max(enr["ratio"]) * 1.28)
axd.set_yticks([]); axd.set_xlabel("Gene ratio", fontsize=9)
axd.set_title("", loc="left")
axd.grid(axis="x", alpha=0.25)
for sp in ("top", "right", "left"):
    axd.spines[sp].set_visible(False)

sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
cax = axl.inset_axes([0.05, 0.52, 0.42, 0.40])
cb = fig.colorbar(sm, cax=cax)
cb.set_label("P value", fontsize=8.6)
ticks_log = np.log10([pvals.min(), 1e-5, 1e-4])
cb.set_ticks([t for t in ticks_log if norm.vmin <= t <= norm.vmax])
cb.set_ticklabels([f"{10**t:.0e}" for t in ticks_log if norm.vmin <= t <= norm.vmax])
cb.ax.tick_params(labelsize=7.6)
axl.text(0.02, 0.42, "Size", fontsize=8.6, fontweight="bold", transform=axl.transAxes)
for j, k in enumerate([3, 4, 5]):
    axl.scatter([0.14], [0.34 - j*0.075], s=60 + 190*(k-3), color="#111827", transform=axl.transAxes, clip_on=False)
    axl.text(0.28, 0.34 - j*0.075, str(k), fontsize=7.8, va="center", transform=axl.transAxes)
axl.axis("off")

axs.set_title("C. Ligand-receptor genes of the nine prioritized axes map onto inflammatory and endocytic GO programmes",
              loc="left", pad=8, fontsize=11, fontweight="bold")
fig.savefig("ra_koa_study/results/_fig3c_draft.png", dpi=200, bbox_inches="tight", facecolor="white")
print("saved draft")
