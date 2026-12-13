import os
import sys
import json
import shutil
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

from stage1_preprocess import combat_batch_correct
from stage4_smr_coloc_cis_mr import load_eqtl_locus, load_outcome_locus, match_and_harmonize_locus

ROOT = r"d:\Antigravity-------01\ra_koa_study"
RES = os.path.join(ROOT, "results")
DATA = os.path.join(ROOT, "data")
SUPP_DIR = os.path.join(ROOT, "supplementary_materials")
ART_FIG = r"C:\Users\12137\.gemini\antigravity\brain\60b04d93-021f-48e1-b3c2-0763da6dd64a\figures"
os.makedirs(SUPP_DIR, exist_ok=True)
os.makedirs(ART_FIG, exist_ok=True)


def load_ld_r2(lead_snp):
    ld_path = os.path.join(DATA, "gwas/ld", f"{lead_snp}_EUR_ld.json")
    r2_map = {lead_snp: 1.0}
    if os.path.exists(ld_path):
        with open(ld_path, "r", encoding="utf-8") as f:
            for item in json.load(f):
                v2 = item.get("variation2")
                if v2:
                    r2_map[v2] = max(r2_map.get(v2, 0.0), float(item.get("r2", 0.0)))
    return r2_map

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def save_supp(fig, fname):
    p1 = os.path.join(SUPP_DIR, fname)
    p2 = os.path.join(ART_FIG, fname)
    fig.savefig(p1, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(p1, p2)
    print("Saved 300 DPI supplementary figure:", p1)


# ==============================================================================
# FIGURE S1: Stage 5 Priority, External Gene AUCs, Novelty Audit & OpenTargets
# ==============================================================================
def make_fig_s1():
    rk = pd.read_csv(os.path.join(RES, "stage5/stage5_composite_priority_ranking.csv"))
    ev = pd.read_csv(os.path.join(RES, "stage5/stage5_external_gene_validation.csv")).set_index("Gene")
    lit = pd.read_csv(os.path.join(RES, "stage5/stage5_literature_novelty_audit.csv"))
    drug = pd.read_csv(os.path.join(RES, "stage5/stage5_opentargets_druggability.csv"))

    fig = plt.figure(figsize=(16.5, 12.0))
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.44)

    # Panel A: Top 15 Stage 5 Composite Priority Stacked Barplot
    ax1 = fig.add_subplot(gs[0, 0])
    top15 = rk.head(15).iloc[::-1].copy()
    y1 = np.arange(len(top15))
    b1 = top15["Genetic_Score_35"] * 0.35
    b2 = top15["Regulatory_Score_25"] * 0.25
    b3 = top15["Consistency_Score_20"] * 0.20
    b4 = top15["Druggability_Score_20"] * 0.20
    ax1.barh(y1, b1, color="#DC2626", alpha=0.88, label="Genetic Causal (35%)")
    ax1.barh(y1, b2, left=b1, color="#7C3AED", alpha=0.88, label="Regulatory Centrality (25%)")
    ax1.barh(y1, b3, left=b1 + b2, color="#2563EB", alpha=0.88, label="Consistency & AUC (20%)")
    ax1.barh(y1, b4, left=b1 + b2 + b3, color="#059669", alpha=0.88, label="OpenTargets Druggability (20%)")
    lbls = [f"{r['Gene']} [{r['Role']}]" for _, r in top15.iterrows()]
    ax1.set_yticks(y1)
    ax1.set_yticklabels(lbls, fontsize=8.0)
    for i, (_, r) in enumerate(top15.iterrows()):
        if r["Gene"] in ("NFIC", "SLC39A8"):
            ax1.get_yticklabels()[i].set_fontweight("bold")
            ax1.get_yticklabels()[i].set_color("#B45309")
        ax1.text(r["Composite_Priority"] + 0.008, i, f"{r['Composite_Priority']:.3f}", va="center", fontsize=7.5)
    ax1.set_xlim(0, max(0.62, top15["Composite_Priority"].max() + 0.08))
    ax1.set_xlabel("Weighted Composite Priority Score (Zero External Leakage)")
    ax1.set_title("A. Stage 5 Composite Priority Ranking (Top 15 Regulators)", loc="left", pad=8)
    ax1.legend(loc="lower right", frameon=True, fontsize=7.6)
    ax1.grid(axis="x", alpha=0.2)

    # Panel B: Single-Gene External Validation ROC AUC Heatmap
    ax2 = fig.add_subplot(gs[0, 1])
    top_genes = [g for g in rk.head(15)["Gene"] if g in ev.index]
    hm_auc = ev.loc[top_genes, ["GSE77298_RA_Syn_AUC", "GSE82107_KOA_Syn_AUC", "GSE114007_KOA_Cart_AUC"]].copy()
    hm_auc.columns = ["GSE77298\n(RA Syn, n=23)", "GSE82107\n(KOA Syn, n=17)", "GSE114007\n(KOA Cart, n=38)"]
    sns.heatmap(hm_auc, cmap="YlGnBu", vmin=0.40, vmax=1.0, annot=True, fmt=".3f",
                annot_kws={"size": 7.8}, linewidths=0.5, linecolor="white", ax=ax2,
                cbar_kws={"label": "Direction-Aligned Single-Gene AUC"})
    ax2.set_title("B. Single-Gene External Transfer (Zero Leakage)", loc="left", pad=8)
    ax2.set_xticklabels(ax2.get_xticklabels(), rotation=0, fontsize=8.0)
    ax2.set_yticklabels(ax2.get_yticklabels(), rotation=0, fontsize=8.2)
    for tl in ax2.get_yticklabels():
        if tl.get_text() in ("NFIC", "SLC39A8"):
            tl.set_fontweight("bold")
            tl.set_color("#B45309")

    # Panel C: Literature Novelty Audit (PubMed RA & OA Co-occurrence vs Composite Priority)
    ax3 = fig.add_subplot(gs[1, 0])
    lit_sub = lit.copy()
    lit_sub["logPub"] = np.log10(lit_sub["PubMed_RA_and_OA_TIAB"].clip(lower=0) + 1.0)
    y_min_c = max(0.0, lit_sub["Composite_Priority"].min() - 0.04)
    y_max_c = min(1.0, lit_sub["Composite_Priority"].max() + 0.05)
    ax3.axvspan(-0.08, 0.12, ymin=0.45, ymax=1.0, color="#FEF3C7", alpha=0.80, label="High-Priority Zero-Overlap Zone")
    cols3 = ["#D97706" if g in ("NFIC", "SLC39A8") else ("#DC2626" if h > 5 else "#2563EB")
             for g, h in zip(lit_sub["Gene"], lit_sub["PubMed_RA_and_OA_TIAB"])]
    ax3.scatter(lit_sub["logPub"], lit_sub["Composite_Priority"], c=cols3, s=68, alpha=0.85, edgecolors="black", lw=0.6)

    ann_offsets = {
        "NFIC": (0.28, 0.015),
        "ITGB1": (0.28, -0.015),
        "SLC39A8": (0.28, 0.0),
        "CEBPB": (0.28, -0.025),
        "TFRC": (-0.18, 0.02),
        "SPP1": (-0.06, 0.045),
        "S100A9": (-0.15, 0.025),
        "S100A8": (-0.10, -0.042),
        "CD44": (-0.18, 0.032),
        "TLR4": (-0.25, 0.022),
        "MMP1": (-0.22, -0.02),
    }
    for g, (dx, dy) in ann_offsets.items():
        r = lit_sub[lit_sub["Gene"] == g]
        if not r.empty:
            r0 = r.iloc[0]
            px, py = r0["logPub"], r0["Composite_Priority"]
            tx, ty = px + dx, min(max(py + dy, y_min_c + 0.015), y_max_c - 0.015)
            is_oa = g in ("NFIC", "SLC39A8")
            lbl = f"{g} (0)" if r0["PubMed_RA_and_OA_TIAB"] == 0 else f"{g} ({int(r0['PubMed_RA_and_OA_TIAB'])})"
            ax3.annotate(lbl, xy=(px, py), xytext=(tx, ty), fontsize=7.6,
                         fontweight="bold" if is_oa else "normal",
                         color="#92400E" if is_oa else "#0F172A",
                         bbox=dict(boxstyle="round,pad=0.14", fc="#FEF3C7" if is_oa else "white", ec="#D97706" if is_oa else "#CBD5E1", lw=0.6, alpha=0.9),
                         arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.75))
    ax3.set_xlim(-0.12, max(2.35, lit_sub["logPub"].max() + 0.25))
    ax3.set_ylim(y_min_c, y_max_c)
    ax3.set_xlabel("log$_{10}$(PubMed RA $\\cap$ OA Title/Abstract Hits + 1)")
    ax3.set_ylabel("Stage 5 Composite Priority Score")
    ax3.set_title("C. Quantitative Literature Novelty vs Priority Audit", loc="left", pad=8)
    ax3.legend(loc="lower right", frameon=True, fontsize=7.8)
    ax3.grid(alpha=0.2)

    # Panel D: OpenTargets Known Drugs & Max Clinical Phase for Top 15 Candidates
    ax4 = fig.add_subplot(gs[1, 1])
    dr_top = rk[["Gene", "Composite_Priority"]].head(15).merge(drug, on="Gene", how="left").iloc[::-1]
    y4 = np.arange(len(dr_top))
    cols4 = ["#D97706" if g in ("NFIC", "SLC39A8") else ("#059669" if p >= 3 else "#64748B")
             for g, p in zip(dr_top["Gene"], dr_top["Max_Clinical_Phase"])]
    ax4.barh(y4, dr_top["Known_Drugs_Count"].clip(upper=20), color=cols4, alpha=0.85, height=0.65)
    for i, (_, r) in enumerate(dr_top.iterrows()):
        cnt = int(r["Known_Drugs_Count"])
        ph = int(r["Max_Clinical_Phase"])
        txt = f"{cnt} drugs (Phase {ph})" if cnt > 0 else "0 drugs (Unexplored in OT)"
        ax4.text(min(cnt, 20) + 0.35, i, txt, va="center", fontsize=7.4,
                 fontweight="bold" if r["Gene"] in ("NFIC", "SLC39A8") else "normal",
                 color="#B45309" if r["Gene"] in ("NFIC", "SLC39A8") else "#0F172A")
    ax4.set_yticks(y4)
    ax4.set_yticklabels(dr_top["Gene"], fontsize=8.2)
    ax4.set_xlim(0, 29.5)
    ax4.set_xlabel("OpenTargets Annotated Known Clinical Drugs (Capped at 20 for Scale)")
    ax4.set_title("D. OpenTargets Clinical Druggability Gap Justifying Pore Screening", loc="left", pad=8)
    ax4.grid(axis="x", alpha=0.2)

    save_supp(fig, "FigureS1_Stage5_Priority_And_NoveltyAudit.png")


# ==============================================================================
# FIGURE S2: Supplementary Multi-Tissue LocusCompare & Tissue-Directional ORs
# ==============================================================================
def make_fig_s2():
    rep = pd.read_csv(os.path.join(RES, "option_a/option_a_replication_and_steiger.csv"))

    fig = plt.figure(figsize=(17.6, 12.2))
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.64)

    def load_any_gwas_local(sym, gw_cohort):
        if gw_cohort == "KOA":
            return load_outcome_locus(sym, "KOA")
        p = os.path.join(RES, f"option_a/{sym}_{gw_cohort}.tsv.gz")
        df = pd.read_csv(p, sep="\t")
        df["pos"] = pd.to_numeric(df["base_pair_location"], errors="coerce")
        df["ea"] = df["effect_allele"].astype(str).str.upper()
        df["oa"] = df["other_allele"].astype(str).str.upper()
        df["p"] = pd.to_numeric(df["p_value"], errors="coerce")
        df["eaf"] = pd.to_numeric(df["effect_allele_frequency"], errors="coerce")
        df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
        df["se"] = pd.to_numeric(df["standard_error"], errors="coerce")
        df = df.dropna(subset=["pos", "beta", "se", "p"])
        df = df[(df["se"] > 0) & (df["ea"].str.len() == 1) & (df["oa"].str.len() == 1)]
        df["pos"] = df["pos"].astype(int)
        return df.sort_values("p").drop_duplicates(subset=["pos", "ea", "oa"])

    def plot_lc(ax, sym, eq_name, gw_cohort, lead_snp, title_s, xlabel_s, ylabel_s):
        eq_df = load_eqtl_locus(sym, eq_name)
        gw_df = load_any_gwas_local(sym, gw_cohort)
        m = match_and_harmonize_locus(eq_df, gw_df)
        rs_col = "rsid_eq" if "rsid_eq" in m.columns else ("rsid" if "rsid" in m.columns else None)
        m["rsid_clean"] = m[rs_col] if rs_col else ""
        m["logP_eq"] = -np.log10(m["p_eq"].clip(lower=1e-300))
        m["logP_gw"] = -np.log10(m["p_gw"].clip(lower=1e-300))
        r2_map = load_ld_r2(lead_snp)
        m["r2"] = m["rsid_clean"].map(r2_map).fillna(0.0)
        m = m.sort_values("r2", ascending=True).copy()
        sc = ax.scatter(m["logP_eq"], m["logP_gw"], c=m["r2"], vmin=0.0, vmax=1.0,
                        cmap="YlOrRd", s=24, alpha=0.82, edgecolors="#334155", lw=0.25)
        lead_row = m[m["rsid_clean"] == lead_snp]
        if not lead_row.empty:
            lx, ly = lead_row["logP_eq"].values[0], lead_row["logP_gw"].values[0]
            ax.scatter(lx, ly, marker="D", s=95, c="#7C3AED", edgecolors="black", lw=1.0, zorder=6)
            ax.annotate(lead_snp, xy=(lx, ly), xytext=(max(lx - 1.4, 0.35), ly + 0.65),
                        fontsize=8.2, fontweight="bold", color="#5B21B6",
                        arrowprops=dict(arrowstyle="->", color="#5B21B6", lw=1.0))
        cbar = fig.colorbar(sc, ax=ax, fraction=0.042, pad=0.02)
        cbar.set_label(f"1000G EUR LD $r^2$ ({lead_snp})", fontsize=7.6)

        rrow = rep[(rep["Gene"] == sym) & (rep["eQTL_Tissue"] == eq_name) & (rep["GWAS_Cohort"] == gw_cohort)].iloc[0]
        if pd.notna(rrow["Cond_PP.H4"]):
            coloc_s = f"PP.H3 = {rrow['PP.H3']:.3f} | Cond. PP.H4 = {rrow['Cond_PP.H4']:.3f}"
        else:
            coloc_s = f"PP.H3 = {rrow['PP.H3']:.3f} | PP.H4 = {rrow['PP.H4']:.3f} (Low Power)"
        box_s = (
            f"{len(m):,} harmonized shared SNPs\n"
            f"SMR OR = {rrow['SMR_OR']:.3f} (nominal P = {rrow['SMR_P']:.4f})\n"
            f"Min GWAS P = {rrow['Min_GWAS_P']:.2e} | {coloc_s}\n"
            f"Steiger P = {rrow['Steiger_P']:.2e}"
        )
        ax.text(0.03, 0.96, box_s, transform=ax.transAxes, va="top", ha="left", fontsize=7.5,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CBD5E1", alpha=0.92))
        ax.set_xlabel(xlabel_s)
        ax.set_ylabel(ylabel_s)
        ax.set_title(title_s, loc="left", pad=8)
        ax.grid(alpha=0.2)

    # Panel A: NFIC Monocyte vs Multi-Ancestry RA
    plot_lc(
        fig.add_subplot(gs[0, 0]),
        "NFIC", "Mono", "RA_Ishigaki_Multi", "rs111334206",
        "A. LocusCompare: NFIC Monocyte eQTL vs Multi-Ancestry RA",
        "BLUEPRINT Monocyte eQTL -log$_{10}$(P)",
        "Ishigaki Multi-RA GWAS -log$_{10}$(P)",
    )

    # Panel B: SLC39A8 Macro_IFNg vs Knee OA
    plot_lc(
        fig.add_subplot(gs[0, 1]),
        "SLC39A8", "MacroIFNg", "KOA", "rs11097779",
        "B. LocusCompare: SLC39A8 IFN-$\\gamma$ Macrophage eQTL vs KOA",
        "Alasoo Macro_IFNg eQTL -log$_{10}$(P)",
        "Knee OA GWAS -log$_{10}$(P)",
    )

    # Panel C: SLC39A8 Monocyte vs Knee OA
    plot_lc(
        fig.add_subplot(gs[1, 0]),
        "SLC39A8", "Mono", "KOA", "rs6856314",
        "C. LocusCompare: SLC39A8 Monocyte eQTL vs KOA",
        "BLUEPRINT Monocyte eQTL -log$_{10}$(P)",
        "Knee OA GWAS -log$_{10}$(P)",
    )

    # Panel D: Tissue-Dependent Allelic Directionality Forest Comparison
    ax4 = fig.add_subplot(gs[1, 1])
    picks = [
        ("NFIC", "Blood", "KOA", "#DC2626"),
        ("NFIC", "Fibroblast_QTD000216", "KOA", "#1D4ED8"),
        ("NFIC", "Mono", "KOA", "#2563EB"),
        ("NFIC", "Mono", "RA_Ishigaki_Multi", "#059669"),
        ("NFIC", "MacroIFNg", "OA_Eur_GCST90134290", "#059669"),
        ("SLC39A8", "Blood", "KOA", "#7C3AED"),
        ("SLC39A8", "Mono", "KOA", "#7C3AED"),
        ("SLC39A8", "MacroIFNg", "KOA", "#7C3AED"),
        ("SLC39A8", "Blood", "OA_MVP_GCST90476383", "#64748B"),
        ("SLC39A8", "Mono", "OA_MVP_GCST90476383", "#64748B"),
        ("SLC39A8", "MacroIFNg", "OA_MVP_GCST90476383", "#64748B"),
    ]
    f_rows = []
    for g, eq, gw, col in picks:
        sub = rep[(rep["Gene"] == g) & (rep["eQTL_Tissue"] == eq) & (rep["GWAS_Cohort"] == gw)]
        if not sub.empty:
            r = sub.iloc[0]
            or_v, p_v, se = r["SMR_OR"], r["SMR_P"], r["SMR_SE"]
            l95, u95 = np.exp(r["SMR_Beta"] - 1.96 * se), np.exp(r["SMR_Beta"] + 1.96 * se)
            lbl = f"{g} ({eq.replace('_QTD000216','').replace('MacroIFNg','M-IFNg')}) -> {gw.replace('_GCST90476383','').replace('_GCST90134290','').replace('_Ishigaki_Multi',' Multi')}"
            f_rows.append((lbl, or_v, l95, u95, p_v, col))
    fdf = pd.DataFrame(f_rows, columns=["Label", "OR", "L95", "U95", "P", "Color"]).iloc[::-1].reset_index(drop=True)
    y4 = np.arange(len(fdf))
    for i, r in fdf.iterrows():
        ax4.errorbar(r["OR"], i, xerr=[[r["OR"] - r["L95"]], [r["U95"] - r["OR"]]],
                     fmt="o", color=r["Color"], ecolor=r["Color"], elinewidth=1.6, capsize=3.5, ms=6)
        ax4.text(1.28, i, f"OR={r['OR']:.3f}, P={r['P']:.4f}" if r["P"] < 0.05 else f"OR={r['OR']:.3f}, P={r['P']:.2f}",
                 va="center", fontsize=7.5, fontweight="bold" if r["P"] < 0.05 else "normal",
                 color=r["Color"] if r["P"] < 0.05 else "#475569")
    ax4.axvline(1.0, ls="--", color="black", lw=1.0)
    ax4.set_yticks(y4)
    ax4.set_yticklabels(fdf["Label"], fontsize=7.9)
    ax4.set_xlim(0.55, 1.62)
    ax4.set_xlabel("Odds Ratio (95% CI, Single-SNP SMR)")
    ax4.set_title("D. Tissue-Specific Allelic Direction & Multi-GWAS Replication", loc="left", pad=8)
    ax4.grid(axis="x", alpha=0.2)

    save_supp(fig, "FigureS2_Supplementary_LocusCompare_And_TissueDir.png")


# ==============================================================================
# FIGURE S3: Cartilage ECM Scatter Regressions & Full 42-Compound Library ADMET
# ==============================================================================
def make_fig_s3():
    val_cart_raw = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_expr.csv.gz"), index_col=0)
    meta_cart = pd.read_csv(os.path.join(RES, "stage1/val_cart_gse114007_meta.csv")).set_index("GSM")
    val_cart = combat_batch_correct(val_cart_raw, meta_cart.loc[val_cart_raw.columns, "platform"].values, group=None)
    vina = pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))

    fig = plt.figure(figsize=(17.0, 11.8))
    gs_outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.08], hspace=0.38)
    gs_top = gs_outer[0].subgridspec(1, 4, wspace=0.36)
    gs_bot = gs_outer[1].subgridspec(1, 2, wspace=0.62)

    # 4 compact cartilage ECM scatter regressions across Top Row
    is_oa = (meta_cart.loc[val_cart.columns, "group"] == "OA").values
    cart_pairs = [
        ("NFIC", "SOX9", "A. GSE114007: NFIC vs SOX9", "#059669"),
        ("NFIC", "MMP13", "B. GSE114007: NFIC vs MMP13", "#2563EB"),
        ("SLC39A8", "MMP13", "C. GSE114007: SLC39A8 vs MMP13", "#DC2626"),
        ("SLC39A8", "SOX9", "D. GSE114007: SLC39A8 vs SOX9", "#7C3AED"),
    ]
    for idx, (gx, gy, ttl, lcol) in enumerate(cart_pairs):
        ax = fig.add_subplot(gs_top[0, idx])
        x = val_cart.loc[gx].values
        y = val_cart.loc[gy].values
        r, p = stats.pearsonr(x, y)
        ax.scatter(x[~is_oa], y[~is_oa], c="#059669", marker="o", s=38, alpha=0.85, edgecolors="white", lw=0.5, label="Normal (n=18)")
        ax.scatter(x[is_oa], y[is_oa], c="#DC2626", marker="^", s=46, alpha=0.85, edgecolors="white", lw=0.5, label="OA Cartilage (n=20)")
        sns.regplot(x=x, y=y, scatter=False, ax=ax, color=lcol, line_kws={"lw": 2.0})
        ax.text(0.04, 0.95, f"r = {r:+.3f}\nP = {p:.4f}", transform=ax.transAxes, va="top", fontsize=8.0, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=lcol, alpha=0.9))
        ax.set_xlabel(f"{gx} (log$_2$ expr)")
        ax.set_ylabel(f"{gy} (log$_2$ expr)")
        ax.set_title(ttl, loc="left", pad=8, fontsize=10.0)
        if idx == 0:
            ax.legend(loc="lower right", frameon=True, fontsize=7.2)
        ax.grid(alpha=0.2)

    # Bottom Left (Panel E): Physicochemical Space MW vs TPSA colored by Vina score (all 42 ligands)
    ax5 = fig.add_subplot(gs_bot[0, 0])
    ax5.axvspan(120, 500, ymin=0, ymax=(140.0 - 15.0) / (260.0 - 15.0), color="#EFF6FF", alpha=0.85, label="Oral Drug-Like Window (MW$\\leq$500, TPSA$\\leq$140)")
    ax5.axvline(500, ls="--", color="#2563EB", lw=1.0)
    ax5.axhline(140, ls="--", color="#2563EB", lw=1.0)
    sc5 = ax5.scatter(vina["MW"], vina["TPSA"], c=-vina["Vina_Affinity_kcal"], cmap="YlOrRd",
                      s=vina["Ligand_Efficiency"] * 220 + 25, edgecolors="black", lw=0.6, alpha=0.88)
    cbar5 = fig.colorbar(sc5, ax=ax5, fraction=0.042, pad=0.02)
    cbar5.set_label("|$-\\Delta G$| (kcal/mol)", fontsize=8.2)
    labels5 = {
        "Tasquinimod": (315, 34), "Celecoxib": (250, 94), "Meloxicam": (215, 134),
        "Paquinimod": (210, 54), "Upadacitinib": (365, 108), "Deferasirox": (445, 118),
        "Sulfasalazine": (335, 175), "Methotrexate": (475, 228), "EGCG": (520, 198),
        "Icariin": (560, 236), "Doxycycline": (515, 165),
    }
    for nm, (tx, ty) in labels5.items():
        row = vina[vina["Name"] == nm]
        if nm == "EGCG":
            row = vina[vina["Name"] == "Epigallocatechin gallate"]
        if not row.empty:
            r0 = row.iloc[0]
            px, py = r0["MW"], r0["TPSA"]
            is_top = nm in ("Tasquinimod", "Celecoxib", "Meloxicam", "Paquinimod", "Deferasirox", "Sulfasalazine")
            ax5.annotate(nm, xy=(px, py), xytext=(tx, ty), fontsize=7.4,
                         fontweight="bold" if is_top else "normal",
                         bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#CBD5E1", lw=0.5, alpha=0.88),
                         arrowprops=dict(arrowstyle="-", color="#475569", lw=0.75))
    ax5.set_xlim(115, 705)
    ax5.set_ylim(15, 260)
    ax5.set_xlabel("Molecular Weight (Da)")
    ax5.set_ylabel("Topological Polar Surface Area (TPSA, $\\mathrm{\\AA}^2$)")
    ax5.set_title("E. Physicochemical ADMET Space of 42 Screened Ligands", loc="left", pad=8)
    ax5.legend(loc="upper left", frameon=True, fontsize=7.6)
    ax5.grid(alpha=0.2)

    # Bottom Right (Panel F): Class-Stratified Vina Binding Score Distribution (All 42 Compounds)
    ax6 = fig.add_subplot(gs_bot[0, 1])
    def coarse_cat(c):
        if "S100A9" in c:
            return "S100A9 Inhib. (n=2)"
        if "NSAID" in c:
            return "NSAID / COX-2 (n=4)"
        if "DMARD" in c or "JAKi" in c:
            return "RA DMARD / JAKi (n=8)"
        if "Natural" in c or "Flavon" in c or "Metabolite" in c or "Polyphenol" in c or "Catechin" in c or "Diterpene" in c or "Triterpene" in c or "Alkaloid" in c:
            return "Natural Product (n=12)"
        if "Chelator" in c:
            return "Chelator / Ref. (n=8)"
        return "Other Repurposing (n=8)"
    v6 = vina.copy()
    v6["Group"] = v6["Category"].map(coarse_cat)
    grp_counts = v6["Group"].value_counts().to_dict()
    v6["GroupLabel"] = v6["Category"].apply(lambda c: coarse_cat(c).split(" (")[0])
    v6["GroupLabel"] = v6["GroupLabel"] + " (n=" + v6["GroupLabel"].map(v6.groupby("GroupLabel").size()).astype(str) + ")"
    v6["AbsAff"] = -v6["Vina_Affinity_kcal"]
    order6 = v6.groupby("GroupLabel")["AbsAff"].median().sort_values(ascending=True).index.tolist()
    sns.boxplot(data=v6, y="GroupLabel", x="AbsAff", hue="GroupLabel", order=order6, hue_order=order6,
                ax=ax6, palette="Set2", width=0.58, showfliers=False, boxprops=dict(alpha=0.82), legend=False)
    sns.stripplot(data=v6, y="GroupLabel", x="AbsAff", order=order6, ax=ax6, color="#0F172A", size=4.5, alpha=0.85, jitter=0.18)
    ax6.axvline(6.276, ls="--", color="#DC2626", lw=1.2, label="TPEN Reference (6.28 kcal/mol)")
    ax6.set_xlabel("AutoDock Vina v1.2.5 Binding Strength |$-\\Delta G$| (kcal/mol)")
    ax6.set_ylabel("")
    ax6.set_title("F. Pharmacological Class Binding Distribution Across All 42 Ligands", loc="left", pad=8)
    ax6.legend(loc="lower left", frameon=True, fontsize=7.8)
    ax6.grid(axis="x", alpha=0.2)

    save_supp(fig, "FigureS3_Cartilage_ECM_Regression_And_LibraryProfile.png")


if __name__ == "__main__":
    make_fig_s1()
    make_fig_s2()
    make_fig_s3()
    print("All 3 Supplementary Figures generated cleanly!")
