
# -*- coding: utf-8 -*-
import re
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
src = open(P, encoding="utf-8").read()

HELPER = '''
def _panel_c_go_sankey(fig, slot):
    """Figure 3C: ligand/receptor genes of the prioritized axes -> enriched GO BP terms (Sankey) + gene-ratio bubble panel."""
    import json as _json
    import textwrap
    import gseapy as gp
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.cm import ScalarMappable

    ccc = pd.read_csv(os.path.join(RES, "scrna/scrna_cell_cell_communication.csv"))
    cc = ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].sort_values("Comm_Score", ascending=False).head(9)
    genes = sorted(set(cc["Ligand"]) | set(cc["Receptor"]))
    go = _json.load(open(os.path.join(DATA, "references/GO_Biological_Process_2023.json"), encoding="utf-8"))
    bg = pd.read_csv(os.path.join(RES, "stage1/discovery_gse89408_expr.csv.gz"), index_col=0, usecols=[0]).index.tolist()
    enr_path = os.path.join(RES, "stage3/stage3_lr_go_enrichment.csv")
    if os.path.exists(enr_path):
        enr = pd.read_csv(enr_path)
    else:
        enr = gp.enrich(gene_list=genes, gene_sets=go, background=bg, outdir=None, verbose=False, no_plot=True).results
        enr.to_csv(enr_path, index=False)
    enr[["k", "n"]] = enr["Overlap"].str.split("/", expand=True).astype(int)
    enr["Short"] = enr["Term"].str.split(" (GO:", regex=False).str[0]
    keep = ["Positive Regulation Of MAPK Cascade", "Inflammatory Response",
            "Positive Regulation Of Intracellular Signal Transduction",
            "Positive Regulation Of Protein Kinase B Signaling",
            "Positive Regulation Of Peptidyl-Tyrosine Phosphorylation",
            "Receptor Internalization", "Receptor-Mediated Endocytosis"]
    enr = enr[enr["Short"].isin(keep)].copy()
    enr["ratio"] = enr["k"] / len(genes)
    enr = enr.sort_values("P-value", ascending=False).reset_index(drop=True)
    term_genes = {r["Short"]: [g for g in str(r["Genes"]).split(";") if g in genes] for _, r in enr.iterrows()}
    terms = enr["Short"].tolist()

    cmap = LinearSegmentedColormap.from_list("pval", ["#D7191C", "#FDAE61", "#B2ABD2", "#5E3C99"])
    pl = np.log10(enr["P-value"].values)
    norm = Normalize(vmin=pl.min(), vmax=pl.max())
    gene_col = {g: plt.cm.tab20(i % 20) for i, g in enumerate(genes)}

    sub = slot.subgridspec(1, 3, width_ratios=[2.30, 1.00, 0.30], wspace=0.30)
    axs = fig.add_subplot(sub[0, 0]); axd = fig.add_subplot(sub[0, 1]); axl = fig.add_subplot(sub[0, 2])
    axs.set_xlim(0, 1); axs.set_ylim(0, 1); axs.axis("off"); axd.set_ylim(0, 1)

    gap = 0.008
    def _stack(w):
        span = 1 - gap * (len(w) - 1)
        pos, y = {}, 1.0
        for k, v in w.items():
            h = span * v / sum(w.values()); pos[k] = (y - h, y); y -= h + gap
        return pos
    g_w = {g: 2.2 + sum(1 for t in terms if g in term_genes[t]) for g in genes}
    t_w = {t: 0.8 + len(term_genes[t]) for t in terms}
    gpos, tpos = _stack(g_w), _stack(t_w)
    xg0, xg1, xt0, xt1 = 0.02, 0.05, 0.62, 0.655
    g_cur = {g: gpos[g][1] for g in genes}; t_in = {t: tpos[t][1] for t in terms}

    def _ribbon(xa, xb, ya0, ya1, yb0, yb1, color, alpha=0.40):
        t = np.linspace(0, 1, 90); dx = (xb - xa) / 3.0
        xs = (1-t)**3*xa + 3*(1-t)**2*t*(xa+dx) + 3*(1-t)*t**2*(xb-dx) + t**3*xb
        def ys(a, b):
            return (1-t)**3*a + 3*(1-t)**2*t*a + 3*(1-t)*t**2*b + t**3*b
        axs.fill_between(xs, ys(ya0, yb0), ys(ya1, yb1), color=color, alpha=alpha, lw=0, zorder=2)

    for t in reversed(terms):
        for g in term_genes[t]:
            hg = (gpos[g][1] - gpos[g][0]) / max(g_w[g], 1e-9)
            ht = (tpos[t][1] - tpos[t][0]) / max(t_w[t], 1e-9)
            _ribbon(xg1, xt0, g_cur[g]-hg, g_cur[g], t_in[t]-ht, t_in[t], gene_col[g])
            g_cur[g] -= hg; t_in[t] -= ht

    for g, (lo, hi) in gpos.items():
        axs.add_patch(mpatches.FancyBboxPatch((xg0, lo), xg1-xg0, hi-lo,
                      boxstyle="round,pad=0.0006,rounding_size=0.004", fc=gene_col[g], ec="none", zorder=4))
        axs.text(xg0-0.010, (lo+hi)/2, g, ha="right", va="center", fontsize=8.6, fontweight="bold", color="#111827")
    for t, (lo, hi) in tpos.items():
        axs.add_patch(mpatches.FancyBboxPatch((xt0, lo), xt1-xt0, hi-lo,
                      boxstyle="round,pad=0.0006,rounding_size=0.004", fc="#64748B", ec="none", zorder=4))
        axs.text(xt1+0.012, (lo+hi)/2, "\n".join(textwrap.wrap(t, 30)), ha="left", va="center", fontsize=8.0, color="#0F172A")

    for _, r in enr.iterrows():
        lo, hi = tpos[r["Short"]]
        axd.scatter(r["ratio"], (lo+hi)/2, s=45 + 55*(r["k"]-2), color=cmap(norm(np.log10(r["P-value"]))),
                    edgecolors="white", lw=1.0, zorder=5)
    axd.set_xlim(0.18, 0.56); axd.set_yticks([])
    axd.set_xlabel("Gene ratio", fontsize=8.6)
    axd.grid(axis="x", alpha=0.25)
    for sp in ("top", "right", "left"):
        axd.spines[sp].set_visible(False)

    sm = ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
    cax = axl.inset_axes([0.02, 0.55, 0.40, 0.34])
    cb = fig.colorbar(sm, cax=cax); cb.set_label("P value", fontsize=8.2)
    ticks = [np.log10(1e-7), np.log10(1e-6), np.log10(1e-5)]
    ticks = [t for t in ticks if norm.vmin <= t <= norm.vmax]
    cb.set_ticks(ticks); cb.set_ticklabels([f"{10**t:.0e}" for t in ticks]); cb.ax.tick_params(labelsize=7.0)
    axl.text(0.02, 0.46, "Size", fontsize=8.2, fontweight="bold", transform=axl.transAxes)
    for j, k in enumerate([3, 4, 5]):
        axl.scatter([0.10], [0.36 - j*0.075], s=45 + 55*(k-2), color="#111827", transform=axl.transAxes, clip_on=False)
        axl.text(0.22, 0.36 - j*0.075, str(k), fontsize=7.4, va="center", transform=axl.transAxes)
    axl.axis("off")
    axs.set_title("C. Ligand-receptor genes of the prioritized axes map onto inflammatory and endocytic GO programmes",
                  loc="left", pad=6, fontsize=10.6, fontweight="bold")


'''

if "_panel_c_go_sankey" not in src:
    src = src.replace("def make_figure3():", HELPER + "def make_figure3():", 1)

start = src.index("    # Panel C: Sankey-bubble crosstalk from synovium to damaged chondrocyte")
end_marker = 'loc="left", pad=6)\n'
end = src.index(end_marker, start) + len(end_marker)
old = src[start:end]
print("old block lines:", old.count("\n"))
new = '    # Panel C: GO enrichment Sankey-bubble of the prioritized ligand-receptor genes\n    _panel_c_go_sankey(fig, gs[1, :])\n'
src = src[:start] + new + src[end:]
open(P, "w", encoding="utf-8").write(src)
print("patched, helper present:", "_panel_c_go_sankey" in src)
