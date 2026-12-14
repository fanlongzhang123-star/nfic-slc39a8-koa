
import os, sys, json
import numpy as np
import pandas as pd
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
MM = ns.MM
W = 180 * MM
ns.apply_style()
C = ns.C
import stage4_smr_coloc_cis_mr as s4
from stage4_smr_coloc_cis_mr import load_eqtl_locus, load_outcome_locus, match_and_harmonize_locus
s4.LOCI_DIR = os.path.join(DATA, "gwas", "loci")


def ax_at(fig, x, y, w, h):
    return fig.add_axes([x, y, w, h])


def ivw(bx, by, sy):
    w = bx ** 2 / sy ** 2
    b = np.sum(bx * by / sy ** 2) / np.sum(w)
    se = np.sqrt(1.0 / np.sum(w))
    return b, se


def make_figure4():
    ra_fwd = pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_mr_results.csv")).iloc[0]
    koa_rev = pd.read_csv(os.path.join(RES, "option_a/koa_to_ra_reverse_mr.csv")).iloc[0]
    imm_mr = pd.read_csv(os.path.join(RES, "stage4/stage4_immune_to_disease_mr.csv"))
    rep = pd.read_csv(os.path.join(RES, "option_a/option_a_replication_and_steiger.csv"))
    ivs = pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_harmonized_ivs.csv"))

    fig = plt.figure(figsize=(W, 170 * MM))
    axF = ax_at(fig, 0.108, 0.700, 0.148, 0.255)
    axFt = ax_at(fig, 0.259, 0.700, 0.088, 0.255)
    axS = ax_at(fig, 0.420, 0.700, 0.130, 0.255)
    axU = ax_at(fig, 0.580, 0.700, 0.130, 0.255)
    axL = ax_at(fig, 0.740, 0.700, 0.130, 0.255)
    axB = ax_at(fig, 0.235, 0.390, 0.290, 0.215)
    caxB = ax_at(fig, 0.535, 0.420, 0.007, 0.155)
    axC = ax_at(fig, 0.075, 0.065, 0.330, 0.250)
    axD = ax_at(fig, 0.550, 0.065, 0.330, 0.250)
    caxD = ax_at(fig, 0.890, 0.100, 0.006, 0.160)

    # --- A1 forest --------------------------------------------------------
    ax = axF
    rows = [
        ("RA to KOA, IVW (%d)" % int(ra_fwd["n_snps"]), ra_fwd["ivw_or"], ra_fwd["ivw_or_l95"],
         ra_fwd["ivw_or_u95"], ra_fwd["ivw_p"], "#8C949B"),
        ("RA to KOA, WM", ra_fwd["wm_or"], np.exp(ra_fwd["wm_beta"] - 1.96 * ra_fwd["wm_se"]),
         np.exp(ra_fwd["wm_beta"] + 1.96 * ra_fwd["wm_se"]), ra_fwd["wm_p"], "#B4BAC0"),
        ("KOA to RA, IVW (%d)" % int(koa_rev["n_snps"]), koa_rev["ivw_or"], koa_rev["ivw_or_l95"],
         koa_rev["ivw_or_u95"], koa_rev["ivw_p"], C["ra"]),
        ("KOA to RA, WM", koa_rev["wm_or"], np.exp(koa_rev["wm_beta"] - 1.96 * koa_rev["wm_se"]),
         np.exp(koa_rev["wm_beta"] + 1.96 * koa_rev["wm_se"]), koa_rev["wm_p"], "#D08585"),
    ]
    for _, r in imm_mr.iterrows():
        l95 = np.exp(r["IVW_Beta"] - 1.96 * r["IVW_SE"])
        u95 = np.exp(r["IVW_Beta"] + 1.96 * r["IVW_SE"])
        tr = (r["Immune_Trait"].replace("ImmMono", "Monocyte").replace("ImmLymph", "Lymphocyte")
              .replace("ImmNeut", "Neutrophil"))
        rows.append(("%s to %s (%d)" % (tr, r["Outcome"], int(r["N_IVs"])),
                     r["IVW_OR"], l95, u95, r["IVW_P"], C["slc39a8"]))
    fdf = pd.DataFrame(rows, columns=["lab", "OR", "lo", "hi", "P", "col"]).iloc[::-1].reset_index(drop=True)
    ax.axvline(1.0, ls=(0, (2, 2)), color="#6E767D", lw=0.6, zorder=0)
    for i, r in fdf.iterrows():
        ax.plot([r["lo"], r["hi"]], [i, i], color=r["col"], lw=1.1, solid_capstyle="butt", zorder=3)
        ax.scatter([r["OR"]], [i], s=13, color=r["col"], edgecolors="white", lw=0.4, zorder=4)
    ax.set_yticks(range(len(fdf))); ax.set_yticklabels(fdf["lab"], fontsize=4.2)
    ax.set_xlim(0.55, 1.38); ax.set_ylim(-0.7, len(fdf) - 0.3)
    ax.set_xticks([0.6, 0.8, 1.0, 1.2])
    ax.set_xlabel("Odds ratio (95% CI)")
    ns.soft_grid(ax, "x")
    ns.panel(ax, "A", "Bidirectional MR and diagnostics", dx=-0.55, dy=1.045, tdx=0.135)
    ax.text(-0.03, 1.005, "i", transform=ax.transAxes, fontsize=5.2, ha="right", va="bottom",
            color=C["mid"])

    ax2 = axFt
    ax2.set_xlim(0, 1); ax2.set_ylim(-0.7, len(fdf) - 0.3); ax2.axis("off")
    for i, r in fdf.iterrows():
        ax2.text(0.0, i, "%.2f (%.2f-%.2f)" % (r["OR"], r["lo"], r["hi"]), va="center",
                 ha="left", fontsize=4.3, color=C["ink"])
        ax2.text(0.70, i, "%.3g" % r["P"], va="center", ha="left", fontsize=4.3,
                 color=C["ink"] if r["P"] < 0.05 else C["mid"])
    ax2.text(0.70, len(fdf) - 0.1, "P", fontsize=3.8, color=C["mid"])
    ax2.text(0.0, len(fdf) - 0.1, "OR (95% CI)", fontsize=3.8, color=C["mid"])

    # --- A2 scatter -------------------------------------------------------
    ax = axS
    bx = ivs["ra_beta"].values; by = ivs["koa_beta"].values
    sy = ivs["koa_se"].values
    b_ivw, se_ivw = ivw(bx, by, sy)
    fmax = np.nanmax(ivs["F_stat"].values)
    sz = 5 + 10 * np.clip(ivs["F_stat"].values / max(fmax, 1), 0, 1)
    ax.scatter(bx, by, s=sz, c=C["slc39a8"], alpha=0.65, lw=0, zorder=3)
    xs = np.linspace(bx.min() * 1.05, bx.max() * 1.05, 10)
    ax.plot(xs, b_ivw * xs, color=C["ra"], lw=1.0, zorder=2)
    ax.axhline(0, color="#DDE2E6", lw=0.5); ax.axvline(0, color="#DDE2E6", lw=0.5)
    ax.set_xlabel("SNP effect on RA (log OR)", labelpad=1)
    ax.set_ylabel("SNP effect on KOA", fontsize=4.4, labelpad=1)
    ax.yaxis.set_label_coords(-0.235, 0.5)
    ax.text(0.04, 0.96, "IVW slope %.3f" % b_ivw, transform=ax.transAxes, va="top",
            fontsize=4.2, color=C["ra"])
    ns.soft_grid(ax)
    ax.text(-0.03, 1.005, "ii", transform=ax.transAxes, fontsize=5.2, ha="right", va="bottom",
            color=C["mid"])

    # --- A3 funnel --------------------------------------------------------
    ax = axU
    ratio = by / bx
    se_ratio = sy / np.abs(bx)
    ax.scatter(ratio, 1.0 / se_ratio, s=5, c=C["slc39a8"], alpha=0.65, lw=0, zorder=3)
    ax.axvline(b_ivw, color=C["ra"], lw=1.0, zorder=2)
    ax.set_xlabel("Wald ratio (KOA per RA)", labelpad=1)
    ax.set_ylabel("1 / SE", fontsize=4.4, labelpad=1)
    ax.yaxis.set_label_coords(-0.235, 0.5)
    ax.text(0.04, 0.96, "IVW %.3f" % b_ivw, transform=ax.transAxes, va="top", fontsize=4.2,
            color=C["ra"])
    ns.soft_grid(ax)
    ax.text(-0.03, 1.005, "iii", transform=ax.transAxes, fontsize=5.2, ha="right", va="bottom",
            color=C["mid"])

    # --- A4 leave-one-out -------------------------------------------------
    ax = axL
    loo = []
    for k in range(len(ivs)):
        m = np.ones(len(ivs), bool); m[k] = False
        loo.append(ivw(bx[m], by[m], sy[m]))
    loo = np.array(loo)
    order = np.argsort(loo[:, 0])
    ax.axvline(b_ivw, color=C["ra"], lw=1.0, ls=(0, (3, 2)), zorder=1)
    for j, k in enumerate(order):
        ax.plot([loo[k, 0] - 1.96 * loo[k, 1], loo[k, 0] + 1.96 * loo[k, 1]], [j, j],
                color="#B4BAC0", lw=0.8, solid_capstyle="butt", zorder=2)
        ax.scatter([loo[k, 0]], [j], s=5, color="#4C6E8A", lw=0, zorder=3)
    ax.set_yticks([])
    ax.set_ylim(-1, len(loo))
    ax.set_xlabel("IVW estimate without SNP")
    ns.soft_grid(ax, "x")
    ax.text(-0.03, 1.005, "iv", transform=ax.transAxes, fontsize=5.2, ha="right", va="bottom",
            color=C["mid"])
    ax.set_ylabel("%d SNPs" % len(loo), fontsize=3.8)

    # --- B SMR matrix -----------------------------------------------------
    ax = axB
    sub = rep[rep["Gene"].isin(["NFIC", "SLC39A8"])].copy()
    sub["RowKey"] = sub["Gene"] + " | " + (sub["eQTL_Tissue"]
                                           .str.replace("_QTD000216", "").str.replace("_QTD000001", ""))
    cmap_col = {"KOA": "KOA", "OA_MVP_GCST90476383": "OA MVP", "OA_Eur_GCST90134290": "OA Eur",
                "RA": "RA Eur", "RA_Ishigaki_Multi": "RA multi"}
    sub["ColKey"] = sub["GWAS_Cohort"].map(cmap_col)
    row_order = ["NFIC | Blood", "NFIC | Mono", "NFIC | MacroIFNg", "NFIC | Fibroblast",
                 "SLC39A8 | Blood", "SLC39A8 | Mono", "SLC39A8 | MacroIFNg", "SLC39A8 | MacroNaive"]
    col_order = ["KOA", "OA MVP", "OA Eur", "RA Eur", "RA multi"]
    mat_or = sub.pivot_table(index="RowKey", columns="ColKey", values="SMR_OR").reindex(index=row_order, columns=col_order)
    mat_p = sub.pivot_table(index="RowKey", columns="ColKey", values="SMR_P").reindex(index=row_order, columns=col_order)
    mat_h4 = sub.pivot_table(index="RowKey", columns="ColKey", values="Cond_PP.H4").reindex(index=row_order, columns=col_order)
    mat_h3 = sub.pivot_table(index="RowKey", columns="ColKey", values="PP.H3").reindex(index=row_order, columns=col_order)
    annot = pd.DataFrame("", index=row_order, columns=col_order)
    for r in row_order:
        for c in col_order:
            ov = mat_or.loc[r, c]
            if pd.isna(ov):
                annot.loc[r, c] = "-"
                continue
            st = "**" if mat_p.loc[r, c] < 0.005 else ("*" if mat_p.loc[r, c] < 0.05 else "")
            annot.loc[r, c] = "%.2f%s" % (ov, st)
    sns.heatmap(np.log(mat_or.fillna(1.0)), cmap="RdBu_r", center=0, vmin=-0.12, vmax=0.12,
                annot=annot, fmt="", annot_kws={"size": 4.2}, linewidths=0.5, linecolor="white",
                ax=ax, cbar=True, cbar_ax=caxB, cbar_kws=dict(ticks=[-0.1, 0, 0.1]))
    for ri, r in enumerate(row_order):
        for ci, c in enumerate(col_order):
            if pd.notna(mat_h4.loc[r, c]) and mat_h4.loc[r, c] >= 0.75:
                ax.scatter(ci + 0.12, ri + 0.17, s=3.2, color="black", lw=0, zorder=6)
            elif pd.notna(mat_h3.loc[r, c]) and mat_h3.loc[r, c] >= 0.50:
                ax.scatter(ci + 0.12, ri + 0.17, s=3.2, facecolor="white", edgecolor="black",
                           lw=0.35, zorder=6)
    ax.axhline(4, color="black", lw=1.0)
    ax.set_xticklabels(col_order, rotation=0, fontsize=3.9)
    ax.set_yticklabels([r.replace("MacroIFNg", "Macro IFN-g").replace("MacroNaive", "Macro naive")
                        for r in row_order], rotation=0, fontsize=3.8)
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.tick_params(length=0)
    caxB.tick_params(labelsize=3.5, length=1.0, width=0.3)
    caxB.set_ylabel("log OR", fontsize=3.7, labelpad=1)
    caxB.yaxis.set_label_position("right")
    caxB.yaxis.tick_right()
    try:
        ax.collections[0].colorbar.outline.set_linewidth(0.3)
    except Exception:
        pass
    ns.panel(ax, "B", "eQTL x GWAS colocalization", dx=-0.20, dy=1.075, tdx=0.075)

    # --- C / D locuscompare ----------------------------------------------
    def load_ld(lead):
        p = os.path.join(DATA, "gwas/ld", "%s_EUR_ld.json" % lead)
        m = {lead: 1.0}
        if os.path.exists(p):
            with open(p, "r", encoding="utf-8") as f:
                for item in json.load(f):
                    v2 = item.get("variation2")
                    if v2:
                        m[v2] = max(m.get(v2, 0.0), float(item.get("r2", 0.0)))
        return m

    def locus(ax, sym, lead, letter, title):
        eq = load_eqtl_locus(sym, "Blood")
        gw = load_outcome_locus(sym, "KOA")
        m = match_and_harmonize_locus(eq, gw)
        rsc = "rsid_eq" if "rsid_eq" in m.columns else "rsid"
        m["rs"] = m[rsc]
        m["x"] = -np.log10(m["p_eq"].clip(lower=1e-300))
        m["y"] = -np.log10(m["p_gw"].clip(lower=1e-300))
        m = m.assign(r2=m["rs"].map(load_ld(lead)).fillna(0.0)).sort_values("r2")
        sc = ax.scatter(m["x"], m["y"], c=m["r2"], cmap="YlOrRd", vmin=0, vmax=1,
                        s=2.6, alpha=0.85, lw=0, rasterized=True, zorder=3)
        lr = m[m["rs"] == lead]
        if not lr.empty:
            lx, ly = lr["x"].values[0], lr["y"].values[0]
            ax.scatter([lx], [ly], marker="D", s=14, facecolor="none", edgecolor="#5B3E86",
                       lw=0.8, zorder=6)
        row = rep[(rep["Gene"] == sym) & (rep["eQTL_Tissue"] == "Blood") & (rep["GWAS_Cohort"] == "KOA")].iloc[0]
        if pd.notna(row["Cond_PP.H4"]):
            col = "H3 %.2f | cond. H4 %.2f" % (row["PP.H3"], row["Cond_PP.H4"])
        else:
            col = "H3 %.2f | H4 %.2f" % (row["PP.H3"], row["PP.H4"])
        txt = ("%s SNPs | SMR OR %.2f, P %.2g\n%s | Steiger P %.0e"
               % (format(len(m), ","), row["SMR_OR"], row["SMR_P"], col, row["Steiger_P"]))
        ax.text(0.97, 0.035, txt, transform=ax.transAxes, va="bottom", ha="right", fontsize=4.1,
                color=C["mid"], linespacing=1.45,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.82))
        ax.set_xlabel("%s eQTL -log$_{10}$P" % sym)
        ax.set_ylabel("Knee OA GWAS -log$_{10}$P")
        ns.soft_grid(ax)
        ns.panel(ax, letter, title, dx=-0.155, dy=1.075, tdx=0.075)
        return sc

    locus(axC, "NFIC", "rs75107868", "C", "NFIC locus")
    sc = locus(axD, "SLC39A8", "rs35651507", "D", "SLC39A8 locus")
    axc = fig.colorbar(sc, cax=caxD)
    axc.set_label("LD r$^2$", fontsize=3.7, labelpad=1)
    axc.ax.tick_params(labelsize=3.4, length=1.0, width=0.3)
    axc.outline.set_linewidth(0.3)

    ns.save(fig, OUT, "Figure4_Genetic_Causality_MR_SMR_Coloc", art_dir=ART, tif_dir=TIF)


if __name__ == "__main__":
    make_figure4()
