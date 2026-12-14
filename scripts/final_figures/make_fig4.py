# -*- coding: utf-8 -*-
"""Upgraded Figure 4: Bidirectional Mendelian randomization diagnostics,
eQTL x GWAS SMR/colocalization dot-matrix, and LocusCompare + positional context.
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nature_style as ns

MM = ns.MM
W = 180.0 * MM
ns.apply_style()
C = ns.C
P = ns.get_paths()

# Import locus loaders from existing study scripts
sys.path.insert(0, os.path.join(P["STUDY_ROOT"], "scripts"))
import stage4_smr_coloc_cis_mr as s4
s4.LOCI_DIR = os.path.join(P["DATA"], "gwas", "loci")


def ivw(bx, by, sy):
    w = bx ** 2 / sy ** 2
    b = np.sum(bx * by / sy ** 2) / np.sum(w)
    se = np.sqrt(1.0 / np.sum(w))
    return b, se


def make_figure4():
    ra_fwd = pd.read_csv(os.path.join(P["RES"], "stage4/ra_to_koa_mr_results.csv")).iloc[0]
    koa_rev = pd.read_csv(os.path.join(P["RES"], "option_a/koa_to_ra_reverse_mr.csv")).iloc[0]
    imm_mr = pd.read_csv(os.path.join(P["RES"], "stage4/stage4_immune_to_disease_mr.csv"))
    rep = pd.read_csv(os.path.join(P["RES"], "option_a/option_a_replication_and_steiger.csv"))
    ivs_fwd = pd.read_csv(os.path.join(P["RES"], "stage4/ra_to_koa_harmonized_ivs.csv"))
    ivs_rev = pd.read_csv(os.path.join(P["RES"], "option_a/koa_to_ra_harmonized_ivs.csv"))

    fig = plt.figure(figsize=(W, 178.0 * MM))

    # Row 1: Panel A (Forest + OR table + Bidirectional Scatters + Funnel + LOO)
    axF = fig.add_axes([0.115, 0.705, 0.145, 0.235])
    axFt = fig.add_axes([0.264, 0.705, 0.098, 0.235])
    # Top-right summary banner above diagnostics
    axA_sum = fig.add_axes([0.425, 0.912, 0.540, 0.035])
    axS_fwd = fig.add_axes([0.425, 0.705, 0.125, 0.185])
    axS_rev = fig.add_axes([0.595, 0.705, 0.125, 0.185])
    axU = fig.add_axes([0.768, 0.705, 0.095, 0.185])
    axL = fig.add_axes([0.885, 0.705, 0.088, 0.185])

    # Row 2: Panel B (SMR & Colocalization Dot-Matrix)
    axB = fig.add_axes([0.175, 0.405, 0.510, 0.215])
    caxB = fig.add_axes([0.705, 0.435, 0.008, 0.155])
    axB_leg = fig.add_axes([0.755, 0.405, 0.220, 0.215])

    # Row 3: Panel C & D (LocusCompare + genomic coordinate distribution strip)
    axC_pos = fig.add_axes([0.075, 0.295, 0.365, 0.034])
    axC = fig.add_axes([0.075, 0.060, 0.365, 0.225])
    axD_pos = fig.add_axes([0.545, 0.295, 0.365, 0.034])
    axD = fig.add_axes([0.545, 0.060, 0.365, 0.225])
    caxD = fig.add_axes([0.922, 0.095, 0.008, 0.160])

    # ---------------- A1: Forest + OR/P Table -----------------------------
    rows = [
        ("RA → KOA, IVW (%d)" % int(ra_fwd["n_snps"]), ra_fwd["ivw_or"], ra_fwd["ivw_or_l95"],
         ra_fwd["ivw_or_u95"], ra_fwd["ivw_p"], "#7F8894", False),
        ("RA → KOA, WM", ra_fwd["wm_or"], np.exp(ra_fwd["wm_beta"] - 1.96 * ra_fwd["wm_se"]),
         np.exp(ra_fwd["wm_beta"] + 1.96 * ra_fwd["wm_se"]), ra_fwd["wm_p"], "#A5AEB8", False),
        ("KOA → RA, IVW (%d)" % int(koa_rev["n_snps"]), koa_rev["ivw_or"], koa_rev["ivw_or_l95"],
         koa_rev["ivw_or_u95"], koa_rev["ivw_p"], C["ra"], True),
        ("KOA → RA, WM", koa_rev["wm_or"], np.exp(koa_rev["wm_beta"] - 1.96 * koa_rev["wm_se"]),
         np.exp(koa_rev["wm_beta"] + 1.96 * koa_rev["wm_se"]), koa_rev["wm_p"], "#CF6F6A", True),
    ]
    for _, r in imm_mr.iterrows():
        l95 = np.exp(r["IVW_Beta"] - 1.96 * r["IVW_SE"])
        u95 = np.exp(r["IVW_Beta"] + 1.96 * r["IVW_SE"])
        tr = (r["Immune_Trait"].replace("ImmMono", "Mono").replace("ImmLymph", "Lymph")
              .replace("ImmNeut", "Neut"))
        rows.append(("%s → %s (%d)" % (tr, r["Outcome"], int(r["N_IVs"])),
                     r["IVW_OR"], l95, u95, r["IVW_P"], C["slc39a8"], False))
    fdf = pd.DataFrame(rows, columns=["lab", "OR", "lo", "hi", "P", "col", "hi_row"]).iloc[::-1].reset_index(drop=True)

    ax = axF
    ax.axvline(1.0, ls=(0, (2, 2)), color="#64748B", lw=0.65, zorder=1)
    for i, r in fdf.iterrows():
        if r["hi_row"]:
            ax.axhspan(i - 0.44, i + 0.44, color="#FEF2F2", lw=0, zorder=0)
        ax.plot([r["lo"], r["hi"]], [i, i], color=r["col"], lw=1.25, solid_capstyle="butt", zorder=3)
        ax.scatter([r["OR"]], [i], s=18 if r["hi_row"] else 13, color=r["col"],
                   edgecolors="white", lw=0.45, zorder=4)
    ax.set_yticks(range(len(fdf)))
    ax.set_yticklabels(fdf["lab"], fontsize=4.3)
    for t, hr in zip(ax.get_yticklabels(), fdf["hi_row"]):
        if hr:
            t.set_fontweight("bold"); t.set_color(C["ra"])
    ax.set_xlim(0.54, 1.50); ax.set_ylim(-0.7, len(fdf) - 0.3)
    ax.set_xticks([0.6, 0.8, 1.0, 1.2])
    ax.set_xlabel("Odds ratio (95% CI)", fontsize=5.6)
    ns.soft_grid(ax, "x")
    ns.panel(ax, "A", "Bidirectional Mendelian randomization & IV diagnostics", dx=-0.76, dy=1.10, tdx=0.145)
    ax.text(-0.02, 1.01, "i", transform=ax.transAxes, fontsize=5.2, fontweight="bold", ha="right", color=C["mid"])

    ax2 = axFt
    ax2.set_xlim(0, 1); ax2.set_ylim(-0.7, len(fdf) - 0.3); ax2.axis("off")
    for i, r in fdf.iterrows():
        if r["hi_row"]:
            ax2.axhspan(i - 0.44, i + 0.44, color="#FEF2F2", lw=0, zorder=0)
        ax2.text(0.0, i, f"{r['OR']:.2f} ({r['lo']:.2f}–{r['hi']:.2f})", va="center",
                 ha="left", fontsize=4.1, fontweight="bold" if r["hi_row"] else "normal",
                 color=C["ra"] if r["hi_row"] else C["ink"])
        ax2.text(0.72, i, f"{r['P']:.3g}", va="center", ha="left", fontsize=4.1,
                 fontweight="bold" if r["P"] < 0.05 else "normal",
                 color=C["ra"] if r["P"] < 0.05 else C["mid"])
    ax2.text(0.0, len(fdf) - 0.08, "OR (95% CI)", fontsize=4.2, color=C["mid"], fontweight="bold")
    ax2.text(0.72, len(fdf) - 0.08, "P", fontsize=4.2, color=C["mid"], fontweight="bold")

    # Summary asymmetric causality banner above scatter/diagnostics
    ax_s = axA_sum
    ax_s.set_xlim(0, 10); ax_s.set_ylim(0, 1); ns.hide_axes(ax_s)
    ax_s.add_patch(mpatches.FancyBboxPatch((0.1, 0.08), 4.6, 0.84,
                   boxstyle="round,pad=0.02,rounding_size=0.12", fc="#F1F5F9", ec="#CBD5E1", lw=0.6))
    ax_s.text(2.4, 0.50, "Forward RA → KOA:  Null (OR = 1.01, P = 0.50)",
              ha="center", va="center", fontsize=4.6, fontweight="bold", color=C["mid"])
    ax_s.add_patch(mpatches.FancyBboxPatch((5.1, 0.08), 4.8, 0.84,
                   boxstyle="round,pad=0.02,rounding_size=0.12", fc="#FEF2F2", ec=C["ra"], lw=0.75))
    ax_s.text(7.5, 0.50, "Reverse KOA → RA:  Causal (OR = 1.19, P = 0.0095)",
              ha="center", va="center", fontsize=4.6, fontweight="bold", color=C["ra"])

    # ii: Forward RA -> KOA scatter (38 IVs)
    bx_f, by_f, sy_f = ivs_fwd["ra_beta"].values, ivs_fwd["koa_beta"].values, ivs_fwd["koa_se"].values
    b_f, _ = ivw(bx_f, by_f, sy_f)
    ax = axS_fwd
    ax.axhline(0, color="#E2E8F0", lw=0.5); ax.axvline(0, color="#E2E8F0", lw=0.5)
    ax.scatter(bx_f, by_f, s=9, c=C["normal"], alpha=0.72, edgecolors="white", lw=0.25, zorder=3)
    xs = np.linspace(bx_f.min() * 1.05, bx_f.max() * 1.05, 10)
    ax.plot(xs, b_f * xs, color=C["ink"], lw=1.0, ls="--", zorder=4)
    ax.text(0.05, 0.95, f"RA → KOA (38 IVs)\nIVW β = {b_f:.3f}", transform=ax.transAxes,
            va="top", fontsize=4.1, color=C["mid"])
    ax.set_xlabel("SNP on RA (log OR)", fontsize=4.8, labelpad=1.2)
    ax.set_ylabel("SNP on KOA", fontsize=4.8, labelpad=1.0)
    ax.tick_params(labelsize=4.3)
    ns.soft_grid(ax)
    ax.text(-0.06, 1.02, "ii", transform=ax.transAxes, fontsize=5.2, fontweight="bold", ha="right", color=C["mid"])

    # iii: Reverse KOA -> RA scatter (68 IVs)
    bx_r, by_r, sy_r = ivs_rev["koa_beta"].values, ivs_rev["ra_beta_h"].values, ivs_rev["ra_se_h"].values
    b_r, _ = ivw(bx_r, by_r, sy_r)
    ax = axS_rev
    ax.axhline(0, color="#E2E8F0", lw=0.5); ax.axvline(0, color="#E2E8F0", lw=0.5)
    ax.scatter(bx_r, by_r, s=8.5, c=C["ra"], alpha=0.65, edgecolors="white", lw=0.25, zorder=3)
    xs_r = np.linspace(bx_r.min() * 1.05, bx_r.max() * 1.05, 10)
    ax.plot(xs_r, b_r * xs_r, color=C["ra"], lw=1.15, zorder=4)
    ax.text(0.05, 0.95, f"KOA → RA (68 IVs)\nIVW β = +{b_r:.3f}*", transform=ax.transAxes,
            va="top", fontsize=4.1, fontweight="bold", color=C["ra"])
    ax.set_xlabel("SNP on KOA (log OR)", fontsize=4.8, labelpad=1.2)
    ax.set_ylabel("SNP on RA", fontsize=4.8, labelpad=1.0)
    ax.tick_params(labelsize=4.3)
    ns.soft_grid(ax)
    ax.text(-0.06, 1.02, "iii", transform=ax.transAxes, fontsize=5.2, fontweight="bold", ha="right", color=C["mid"])

    # iv: Funnel plot (RA -> KOA) with ample spacing so 1/SE never touches iii
    ax = axU
    ratio = by_f / bx_f
    se_ratio = sy_f / np.abs(bx_f)
    ax.scatter(ratio, 1.0 / se_ratio, s=7, c=C["slc39a8"], alpha=0.68, lw=0, zorder=3)
    ax.axvline(b_f, color=C["ink"], lw=0.95, ls="--", zorder=4)
    ax.set_xlabel("Wald ratio", fontsize=4.8, labelpad=1.2)
    ax.set_ylabel("1 / SE", fontsize=4.6, labelpad=0.8)
    ax.tick_params(labelsize=4.2)
    ns.soft_grid(ax)
    ax.text(-0.08, 1.02, "iv", transform=ax.transAxes, fontsize=5.2, fontweight="bold", ha="right", color=C["mid"])

    # v: Leave-one-out (RA -> KOA)
    ax = axL
    loo = []
    for k in range(len(ivs_fwd)):
        m = np.ones(len(ivs_fwd), bool); m[k] = False
        loo.append(ivw(bx_f[m], by_f[m], sy_f[m]))
    loo = np.array(loo)
    order_loo = np.argsort(loo[:, 0])
    ax.axvline(b_f, color=C["ink"], lw=0.95, ls="--", zorder=2)
    for j, k in enumerate(order_loo):
        ax.plot([loo[k, 0] - 1.96 * loo[k, 1], loo[k, 0] + 1.96 * loo[k, 1]], [j, j],
                color="#B8C2CC", lw=0.75, zorder=1)
        ax.scatter([loo[k, 0]], [j], s=5, color=C["slc39a8"], lw=0, zorder=3)
    ax.set_yticks([])
    ax.set_ylim(-1, len(loo))
    ax.set_xlabel("LOO β", fontsize=4.8, labelpad=1.2)
    ax.set_ylabel("38 IVs", fontsize=4.3, labelpad=1.0)
    ax.tick_params(labelsize=4.2)
    ns.soft_grid(ax, "x")
    ax.text(-0.08, 1.02, "v", transform=ax.transAxes, fontsize=5.2, fontweight="bold", ha="right", color=C["mid"])

    # ---------------- B: SMR & Colocalization Dot-Matrix ------------------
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

    ax = axB
    cmap_smr = plt.get_cmap("RdBu_r")
    norm_smr = Normalize(vmin=-0.14, vmax=0.14)
    nrows, ncols = len(row_order), len(col_order)
    ax.axhline(3.5, color="#334155", lw=0.95, ls="-", zorder=2)

    for ri, rname in enumerate(row_order):
        y_pos = nrows - 1 - ri
        for ci, cname in enumerate(col_order):
            ov = mat_or.loc[rname, cname]
            pv = mat_p.loc[rname, cname]
            h4 = mat_h4.loc[rname, cname]
            h3 = mat_h3.loc[rname, cname]
            if pd.isna(ov):
                ax.text(ci, y_pos, "–", ha="center", va="center", fontsize=4.8, color=C["light"])
                continue
            lor = float(np.log(ov))
            sz = 38 + 260 * min(abs(lor) / 0.14, 1.0)
            fcol = cmap_smr(norm_smr(lor))

            # Colocalization outer halo
            if pd.notna(h4) and h4 >= 0.75:
                ax.scatter([ci], [y_pos], s=sz + 45, facecolor="none", edgecolor=C["ink"], lw=1.2, zorder=3)
            elif pd.notna(h3) and h3 >= 0.50:
                ax.scatter([ci], [y_pos], s=sz + 45, facecolor="none", edgecolor=C["ink"], lw=0.9, ls="--", zorder=3)

            ax.scatter([ci], [y_pos], s=sz, color=fcol, edgecolors="#475569", lw=0.4, zorder=4)
            star_s = "*" if pv < 0.05 else ""
            txt_col = "white" if abs(lor) > 0.075 else C["ink"]
            ax.text(ci + 0.23, y_pos, f"{ov:.2f}{star_s}", va="center", ha="left",
                    fontsize=4.2, fontweight="bold" if pv < 0.05 else "normal",
                    color=C["ra"] if pv < 0.05 else C["mid"], zorder=5)

    ax.set_xlim(-0.55, ncols - 0.15)
    ax.set_ylim(-0.6, nrows - 0.4)
    ax.set_xticks(range(ncols))
    ax.set_xticklabels(col_order, fontsize=5.1, fontweight="bold")
    ax.set_yticks(range(nrows))
    ax.set_yticklabels([r.replace("MacroIFNg", "Macro IFN-γ").replace("MacroNaive", "Macro naive")
                        for r in row_order][::-1], fontsize=4.8)
    for t in ax.get_yticklabels():
        if t.get_text().startswith("NFIC"):
            t.set_color(C["nfic"]); t.set_fontweight("bold")
        else:
            t.set_color(C["slc39a8"]); t.set_fontweight("bold")
    ax.tick_params(length=0)
    ns.soft_grid(ax, "both", color="#F1F5F9")

    sm_b = ScalarMappable(norm=norm_smr, cmap=cmap_smr)
    cb = fig.colorbar(sm_b, cax=caxB)
    cb.set_label("SMR log OR", fontsize=4.6, labelpad=1.5)
    cb.ax.tick_params(labelsize=4.1, length=1.2, width=0.35)
    cb.outline.set_linewidth(0.35)

    # Legend panel beside B
    ax = axB_leg
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ns.hide_axes(ax)
    ax.text(0.0, 0.90, "Colocalization & significance", fontsize=4.7, fontweight="bold", color=C["ink"])
    leg_b = [
        Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=C["ink"], mew=1.1, label="Cond. PP.H4 ≥ 0.75"),
        Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=C["ink"], mew=0.9, label="PP.H3 ≥ 0.50 (LD conf.)"),
        Line2D([], [], ls="", marker="$*$", ms=5.5, mfc=C["ra"], mec=C["ra"], label="Nominal SMR P < 0.05"),
    ]
    ax.legend(handles=leg_b, loc="upper left", bbox_to_anchor=(-0.05, 0.84),
              fontsize=4.4, handletextpad=0.4, labelspacing=0.45, frameon=False)
    ax.text(0.0, 0.30, "Dot area $\\propto$ |log(SMR OR)|\n40 eQTL × GWAS tests;\nall SMR FDR > 0.05",
            fontsize=4.2, color=C["mid"], linespacing=1.35)
    ns.panel(axB, "B", "eQTL × GWAS SMR & colocalization", dx=-0.28, dy=1.08, tdx=0.055)

    # ---------------- C & D: LocusCompare + Genomic Position Context ------
    def load_ld(lead):
        p = os.path.join(P["DATA"], "gwas/ld", f"{lead}_EUR_ld.json")
        m = {lead: 1.0}
        if os.path.exists(p):
            with open(p, "r", encoding="utf-8") as f:
                for item in json.load(f):
                    v2 = item.get("variation2")
                    if v2:
                        m[v2] = max(m.get(v2, 0.0), float(item.get("r2", 0.0)))
        return m

    def locus(ax_main, ax_pos, sym, lead, chr_label, letter, title):
        eq = s4.load_eqtl_locus(sym, "Blood")
        gw = s4.load_outcome_locus(sym, "KOA")
        m = s4.match_and_harmonize_locus(eq, gw)
        rsc = "rsid_eq" if "rsid_eq" in m.columns else "rsid"
        m["rs"] = m[rsc]
        m["x"] = -np.log10(m["p_eq"].clip(lower=1e-300))
        m["y"] = -np.log10(m["p_gw"].clip(lower=1e-300))
        m["r2"] = m["rs"].map(load_ld(lead)).fillna(0.0)
        m = m.sort_values("r2")

        # Main LocusCompare scatter with crisp edge outlines on faint yellow points
        sc = ax_main.scatter(
            m["x"], m["y"], c=m["r2"], cmap="YlOrRd", vmin=0, vmax=1,
            s=6.5, alpha=0.88, edgecolors="#64748B", linewidths=0.18, rasterized=True, zorder=3
        )
        lr = m[m["rs"] == lead]
        if not lr.empty:
            lx, ly = lr["x"].values[0], lr["y"].values[0]
            ax_main.scatter([lx], [ly], marker="D", s=26, facecolor="none", edgecolor="#5B3E86",
                            lw=1.1, zorder=6)
            ax_main.annotate(lead, xy=(lx, ly), xytext=(-8, 9), textcoords="offset points",
                             fontsize=4.3, fontweight="bold", color="#5B3E86", ha="right",
                             bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82))

        row = rep[(rep["Gene"] == sym) & (rep["eQTL_Tissue"] == "Blood") & (rep["GWAS_Cohort"] == "KOA")].iloc[0]
        col_txt = (f"H3 {row['PP.H3']:.2f} | cond. H4 {row['Cond_PP.H4']:.2f}"
                   if pd.notna(row["Cond_PP.H4"]) else f"H3 {row['PP.H3']:.2f} | H4 {row['PP.H4']:.2f}")
        txt = (f"{len(m):,} SNPs | SMR OR {row['SMR_OR']:.2f}, P {row['SMR_P']:.2g}\n"
               f"{col_txt} | Steiger P {row['Steiger_P']:.0e}")
        ax_main.text(0.03, 0.96, txt, transform=ax_main.transAxes, va="top", ha="left",
                     fontsize=4.1, color=C["ink"], linespacing=1.35,
                     bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E2E8F0", lw=0.5, alpha=0.90))
        ax_main.set_xlabel(f"{sym} Blood eQTL -log$_{{10}}$P")
        ax_main.set_ylabel("Knee OA GWAS -log$_{10}$P")
        ns.soft_grid(ax_main)

        # Top positional genomic strip (Mb coordinate + lead SNP peak vs GWAS peak)
        pos_mb = m["pos"].values / 1e6
        ax_pos.scatter(pos_mb, m["y"], c=m["r2"], cmap="YlOrRd", vmin=0, vmax=1,
                       s=3.5, alpha=0.80, lw=0, rasterized=True, zorder=2)
        if not lr.empty:
            ax_pos.axvline(lr["pos"].values[0] / 1e6, color="#5B3E86", lw=0.85, ls="--", zorder=4)
        ax_pos.set_xlim(pos_mb.min(), pos_mb.max())
        ax_pos.set_yticks([])
        ax_pos.xaxis.tick_top()
        ax_pos.xaxis.set_label_position("top")
        ax_pos.tick_params(axis="x", labelsize=4.1, length=1.5, pad=1)
        ax_pos.set_xlabel(f"{chr_label} (Mb)", fontsize=4.5, labelpad=1.5)
        for sp in ("left", "right", "bottom"):
            ax_pos.spines[sp].set_visible(False)
        ax_pos.spines["top"].set_visible(True)
        ax_pos.spines["top"].set_linewidth(0.5)
        ns.panel(ax_pos, letter, title, dx=-0.16, dy=1.95, tdx=0.068)
        return sc

    locus(axC, axC_pos, "NFIC", "rs75107868", "chr19p13.3", "C", "NFIC locus (low-power / non-confounded)")
    sc = locus(axD, axD_pos, "SLC39A8", "rs35651507", "chr4q24", "D", "SLC39A8 locus (LD-confounded H3 = 0.57)")
    axc = fig.colorbar(sc, cax=caxD)
    axc.set_label("LD r$^2$", fontsize=4.4, labelpad=1.5)
    axc.ax.tick_params(labelsize=4.0, length=1.2, width=0.35)
    axc.outline.set_linewidth(0.35)

    ns.save_main(fig, "Figure4_Genetic_Causality_MR_SMR_Coloc")


if __name__ == "__main__":
    make_figure4()
