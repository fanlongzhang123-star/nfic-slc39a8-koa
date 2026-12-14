path = "generate_manuscript_figures.py"
src = open(path, encoding="utf-8").read()
start = src.index("    # Panel C: Composition-adjusted effect sizes")
end_marker = 'ax4.grid(alpha=0.22, axis="x")'
end = src.index(end_marker, start) + len(end_marker)
NL = chr(34) + chr(92) + "n" + chr(34)
new = r'''    # Panel C: Composition-adjusted effect sizes (immune deconvolution covariates)
    ax3 = fig.add_subplot(gs[1, 0])
    comp = pd.read_csv(os.path.join(RES, "hardening/composition_sensitivity.csv"))
    order = [("High_Inflam_vs_Low_Inflam_KOA", "NFIC"),
             ("High_Inflam_vs_Low_Inflam_KOA", "SLC39A8"),
             ("RA_vs_Normal", "NFIC"),
             ("RA_vs_Normal", "SLC39A8")]
    ylab = ["High vs low KOA" + @@NL@@ + "NFIC", "High vs low KOA" + @@NL@@ + "SLC39A8",
            "RA vs normal" + @@NL@@ + "NFIC", "RA vs normal" + @@NL@@ + "SLC39A8"]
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
        ax3.text(x_hi + 0.12, yp, "P = " + format(r.p_adj4, ".3g"), va="center", fontsize=7.6, color="#7F1D1D")
    ax3.axvline(0, color="black", lw=1.0, ls=":")
    ax3.set_yticks(ypos)
    ax3.set_yticklabels(ylab, fontsize=7.8)
    ax3.set_xlim(x_lo - 0.35, x_hi + 0.95)
    ax3.set_xlabel("Regression coefficient on group (log$_2$ expression units, 95% CI)")
    ax3.set_title("C. Association Survives Immune-Composition Adjustment", loc="left", pad=8)
    ax3.legend(loc="lower right", frameon=True, fontsize=7.4)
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
    ax4.grid(alpha=0.22, axis="x")'''.replace("@@NL@@", NL)
open(path, "w", encoding="utf-8").write(src[:start] + new + src[end:])
print("ok", start, end, NL)
