import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from stage4_part1_ra_koa_and_cs_mr import harmonize_snps, mr_suite
from stage4_smr_coloc_cis_mr import load_eqtl_locus, load_outcome_locus, match_and_harmonize_locus

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
LD_DIR = os.path.join(GWAS_DIR, "ld")
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage4"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"


def load_imm_locus(sym, imm_name):
    p = os.path.join(LOCI_DIR, f"{sym}_{imm_name}.tsv.gz")
    if not os.path.exists(p) or os.path.getsize(p) < 30:
        return pd.DataFrame()
    df = pd.read_csv(p, sep="\t")
    if df.empty:
        return df
    df["pos"] = pd.to_numeric(df["base_pair_location"], errors="coerce")
    df["ea"] = df["effect_allele"].astype(str).str.upper()
    df["oa"] = df["other_allele"].astype(str).str.upper()
    df["p"] = pd.to_numeric(df["p_value"], errors="coerce")
    df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
    df["se"] = pd.to_numeric(df["standard_error"], errors="coerce")
    df["eaf"] = pd.to_numeric(df["effect_allele_frequency"], errors="coerce")
    df = df.dropna(subset=["pos", "beta", "se", "p"])
    df = df[(df["se"] > 0) & (df["ea"].str.len() == 1) & (df["oa"].str.len() == 1)]
    df["pos"] = df["pos"].astype(int)
    df = df.sort_values("p").drop_duplicates(subset=["pos", "ea", "oa"])
    return df


# === 1. Summarize Top SMR / Coloc Loci (assessed via coloc.abf; custom approximate HEIDI removed per review standards) ===
print("=== 1. Top SMR / Colocalization Loci ===")
smr_df = pd.read_csv(os.path.join(OUT_DIR, "stage4_smr_coloc_all.csv"))
top_smr = smr_df[(smr_df["Top_eQTL_F"] > 10) & ((smr_df["SMR_P"] < 0.08) | (smr_df["PP.H4"] >= 0.5))].copy()
top_smr.to_csv(os.path.join(OUT_DIR, "stage4_smr_heidi_top.csv"), index=False)
print(top_smr[["Gene", "eQTL_Cell", "Outcome", "Top_eQTL_SNP", "SMR_OR", "SMR_P", "SMR_FDR", "PP.H3", "PP.H4", "Cond_PP.H4", "Coloc_Status"]].round(4).to_string(index=False))

# === 2. Two-Step Mediation MR: Immune Cell Trait -> KOA & RA (Step 2) ===
print("\n=== 2. Step 2 Mediation MR: Immune Cell Counts -> KOA & RA ===")
step2_rows = []
step2_lookup = {}
for iname in ["ImmMono", "ImmLymph", "ImmNeut"]:
    fpath = os.path.join(GWAS_DIR, f"imm_{iname}_matched.tsv.gz")
    if not os.path.exists(fpath):
        continue
    df_im = pd.read_csv(fpath, sep="\t")
    for col in ["imm_beta", "imm_se", "imm_p", "imm_eaf", "ra_beta", "ra_se", "ra_p", "ra_eaf", "koa_or", "koa_ci_l", "koa_ci_u", "koa_p", "koa_eaf"]:
        if col in df_im.columns:
            df_im[col] = pd.to_numeric(df_im[col], errors="coerce")
    df_im["F_stat"] = (df_im["imm_beta"] / df_im["imm_se"]) ** 2
    df_im = df_im[df_im["F_stat"] > 10]

    for outcome in ["KOA", "RA"]:
        if outcome == "KOA":
            sub = df_im.dropna(subset=["imm_beta", "imm_se", "koa_or", "koa_ci_l", "koa_ci_u"]).copy()
            sub["out_beta"] = np.log(sub["koa_or"])
            sub["out_se"] = (np.log(sub["koa_ci_u"]) - np.log(sub["koa_ci_l"])) / (2.0 * 1.959964)
            oea, ooa, oeaf = sub["koa_ea"].values, sub["koa_oa"].values, sub["koa_eaf"].values
        else:
            sub = df_im.dropna(subset=["imm_beta", "imm_se", "ra_beta", "ra_se"]).copy()
            sub["out_beta"] = sub["ra_beta"]
            sub["out_se"] = sub["ra_se"]
            oea, ooa, oeaf = sub["ra_ea"].values, sub["ra_oa"].values, sub["ra_eaf"].values
        ih, byh, syh = harmonize_snps(
            sub["imm_beta"].values, sub["imm_se"].values, sub["imm_ea"].values, sub["imm_oa"].values, sub["imm_eaf"].values,
            sub["out_beta"].values, sub["out_se"].values, oea, ooa, oeaf
        )
        sub_h = sub.iloc[ih]
        mr_res = mr_suite(sub_h["imm_beta"].values, sub_h["imm_se"].values, byh, syh)
        step2_lookup[(iname, outcome)] = mr_res
        step2_rows.append({
            "Immune_Trait": iname, "Outcome": outcome, "N_IVs": mr_res["n_snps"],
            "Mean_F": sub_h["F_stat"].mean(),
            "IVW_Beta": mr_res["ivw_beta"], "IVW_SE": mr_res["ivw_se"],
            "IVW_OR": mr_res["ivw_or"], "IVW_P": mr_res["ivw_p"],
            "WM_OR": mr_res["wm_or"], "WM_P": mr_res["wm_p"],
            "Egger_Int_P": mr_res["egger_intercept_p"], "Q_P": mr_res["cochran_Q_p"],
        })
step2_df = pd.DataFrame(step2_rows)
step2_df.to_csv(os.path.join(OUT_DIR, "stage4_immune_to_disease_mr.csv"), index=False)
print(step2_df.round(4).to_string(index=False))

# === 3. Step 1 Mediation MR: Gene cis-eQTL -> Immune Cell Trait, and Mediation Proportion ===
print("\n=== 3. Step 1 & Two-Step Mediation MR: Gene cis-eQTL -> Immune Trait -> KOA / RA ===")
top_genes = ["TLR4", "CEBPB", "SLC39A8", "NFIC", "NFIX", "SPP1", "S100A8", "S100A9", "PTPRS", "BATF", "CSF1", "SELL", "TFRC", "HPS5", "CD14"]
med_rows = []
for sym in top_genes:
    for eq_cell in ["Blood", "Mono", "MacroIFNg"]:
        eq_df = load_eqtl_locus(sym, eq_cell)
        if eq_df.empty:
            continue
        for iname in ["ImmMono", "ImmLymph", "ImmNeut"]:
            im_df = load_imm_locus(sym, iname)
            if im_df.empty or (iname, "KOA") not in step2_lookup:
                continue
            m = match_and_harmonize_locus(eq_df, im_df)
            if m.empty:
                continue
            m_s = m.sort_values("p_eq")
            top = m_s.iloc[0]
            f_eq = (top["beta_eq"] / top["se_eq"]) ** 2
            if f_eq < 10.0:
                continue
            b1 = top["beta_gw_h"] / top["beta_eq"]
            se1 = abs(top["se_gw"] / top["beta_eq"])
            p1 = 2 * stats.norm.sf(abs(b1 / se1))

            for outcome in ["KOA", "RA"]:
                if (iname, outcome) not in step2_lookup:
                    continue
                b2 = step2_lookup[(iname, outcome)]["ivw_beta"]
                se2 = step2_lookup[(iname, outcome)]["ivw_se"]
                p2 = step2_lookup[(iname, outcome)]["ivw_p"]

                # Look up total SMR beta for (sym, eq_cell, outcome)
                tot_row = smr_df[(smr_df["Gene"] == sym) & (smr_df["eQTL_Cell"] == eq_cell) & (smr_df["Outcome"] == outcome)]
                if tot_row.empty:
                    continue
                b_tot = float(tot_row.iloc[0]["SMR_Beta"])
                p_tot = float(tot_row.iloc[0]["SMR_P"])

                b_ind = b1 * b2
                se_ind = np.sqrt((b1 ** 2) * (se2 ** 2) + (b2 ** 2) * (se1 ** 2))
                p_ind = 2 * stats.norm.sf(abs(b_ind / se_ind))
                med_prop = (b_ind / b_tot) if abs(b_tot) > 1e-6 else np.nan
                med_rows.append({
                    "Gene": sym, "eQTL_Cell": eq_cell, "Mediator": iname, "Outcome": outcome,
                    "Top_SNP": top["rsid_eq"], "F_eQTL": f_eq,
                    "Beta1_Gene_Imm": b1, "P1": p1,
                    "Beta2_Imm_Dis": b2, "P2": p2,
                    "Beta_Indirect": b_ind, "SE_Indirect": se_ind, "P_Mediation": p_ind,
                    "Beta_Total": b_tot, "P_Total": p_tot,
                    "Mediation_Prop": med_prop,
                })

med_df = pd.DataFrame(med_rows).sort_values("P_Mediation")
med_df.to_csv(os.path.join(OUT_DIR, "stage4_mediation_mr.csv"), index=False)
print("Top Mediation Pathways (P1 < 0.05):")
print(med_df[med_df["P1"] < 0.05].head(20)[
    ["Gene", "eQTL_Cell", "Mediator", "Outcome", "Beta1_Gene_Imm", "P1", "Beta2_Imm_Dis", "P2", "Beta_Indirect", "P_Mediation", "Beta_Total", "Mediation_Prop"]
].round(4).to_string(index=False))

# === 4. Plot Stage 4 Comprehensive Genetic Causality Figure ===
fig = plt.figure(figsize=(16, 12))
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

# Panel A: Forest plot of RA->KOA & Immune Counts -> KOA/RA
ax1 = fig.add_subplot(gs[0, 0])
ra_koa_res = pd.read_csv(os.path.join(OUT_DIR, "ra_to_koa_mr_results.csv")).iloc[0]
forest_rows = [{
    "Label": "RA -> KOA (IVW, 38 IVs)", "OR": ra_koa_res["ivw_or"],
    "L95": ra_koa_res["ivw_or_l95"], "U95": ra_koa_res["ivw_or_u95"], "P": ra_koa_res["ivw_p"]
}]
for _, r in step2_df.iterrows():
    l95 = np.exp(r["IVW_Beta"] - 1.96 * r["IVW_SE"])
    u95 = np.exp(r["IVW_Beta"] + 1.96 * r["IVW_SE"])
    forest_rows.append({
        "Label": f"{r['Immune_Trait']} -> {r['Outcome']} ({r['N_IVs']} IVs)",
        "OR": r["IVW_OR"], "L95": l95, "U95": u95, "P": r["IVW_P"]
    })
fdf = pd.DataFrame(forest_rows).iloc[::-1]
yp = np.arange(len(fdf))
ax1.errorbar(fdf["OR"], yp, xerr=[fdf["OR"] - fdf["L95"], fdf["U95"] - fdf["OR"]],
             fmt="o", color="#1f77b4", ecolor="black", elinewidth=1.5, capsize=3)
ax1.axvline(1.0, ls="--", color="#d62728", lw=1)
ax1.set_yticks(yp)
ax1.set_yticklabels([f"{r['Label']} (P={r['P']:.3f})" for _, r in fdf.iterrows()], fontsize=8.5)
ax1.set_xlabel("Odds Ratio (95% CI)")
ax1.set_title("A. Two-Sample MR: RA & Immune Traits -> KOA / RA", fontweight="bold")
ax1.grid(axis="x", alpha=0.25)

# Panel B: SMR + Coloc Summary across 26 Candidate Genes (KOA & RA)
ax2 = fig.add_subplot(gs[0, 1])
strong_s = smr_df[smr_df["Top_eQTL_F"] > 10].copy()
strong_s["neglogP"] = -np.log10(strong_s["SMR_P"].clip(lower=1e-10))
for outc, marker in [("KOA", "o"), ("RA", "^")]:
    sub = strong_s[strong_s["Outcome"] == outc]
    sc = ax2.scatter(sub["SMR_OR"], sub["neglogP"], c=sub["PP.H4"], cmap="YlOrRd",
                     vmin=0, vmax=1, marker=marker, s=55, alpha=0.85, edgecolors="k", linewidths=0.5, label=outc)
ax2.axhline(-np.log10(0.05), ls="--", color="gray", lw=0.9)
ax2.axvline(1.0, ls="--", color="gray", lw=0.9)
for _, r in strong_s[(strong_s["SMR_P"] < 0.065) | (strong_s["PP.H4"] > 0.5)].iterrows():
    ax2.text(r["SMR_OR"] + 0.005, -np.log10(r["SMR_P"]) + 0.04, f"{r['Gene']}({r['eQTL_Cell'][:2]})", fontsize=7)
plt.colorbar(sc, ax=ax2, label="Marginal PP.H4")
ax2.set_xlabel("SMR Odds Ratio")
ax2.set_ylabel("-log10(SMR P-value)")
ax2.set_title("B. Cis-eQTL SMR & Coloc Across 26 Candidate Loci", fontweight="bold")
ax2.legend(fontsize=8)
ax2.grid(alpha=0.25)

# Panel C: LocusCompare Plot for CEBPB (Blood eQTL vs KOA GWAS, PP.H4 = 0.821)
ax3 = fig.add_subplot(gs[1, 0])
ceb_eq = load_eqtl_locus("CEBPB", "Blood")
ceb_gw = load_outcome_locus("CEBPB", "KOA")
ceb_m = match_and_harmonize_locus(ceb_eq, ceb_gw)
ax3.scatter(-np.log10(ceb_m["p_eq"]), -np.log10(ceb_m["p_gw"]), c="#4c72b0", s=22, alpha=0.7)
top_gwas_snp = ceb_m.sort_values("p_gw").iloc[0]
ax3.scatter(-np.log10(top_gwas_snp["p_eq"]), -np.log10(top_gwas_snp["p_gw"]), c="#d62728", s=90, marker="D", edgecolors="k", zorder=5)
ax3.text(-np.log10(top_gwas_snp["p_eq"]) - 0.5, -np.log10(top_gwas_snp["p_gw"]) - 0.4,
         f"{top_gwas_snp['rsid_eq']}\n(P_KOA={top_gwas_snp['p_gw']:.1e})", fontsize=8, fontweight="bold")
ax3.set_xlabel("-log10(CEBPB Blood cis-eQTL P)")
ax3.set_ylabel("-log10(KOA GWAS P)")
ax3.set_title("C. CEBPB LocusCompare (Whole Blood eQTL vs KOA, PP.H4=0.821)", fontweight="bold")
ax3.grid(alpha=0.25)

# Panel D: LocusCompare / Regional SMR for TLR4 (Blood eQTL vs KOA, SMR P=0.0065)
ax4 = fig.add_subplot(gs[1, 1])
tlr_eq = load_eqtl_locus("TLR4", "Blood")
tlr_gw = load_outcome_locus("TLR4", "KOA")
tlr_m = match_and_harmonize_locus(tlr_eq, tlr_gw)
ax4.scatter(-np.log10(tlr_m["p_eq"]), -np.log10(tlr_m["p_gw"]), c="#2ca02c", s=22, alpha=0.7)
top_tlr = tlr_m.sort_values("p_eq").iloc[0]
ax4.scatter(-np.log10(top_tlr["p_eq"]), -np.log10(top_tlr["p_gw"]), c="#d62728", s=90, marker="D", edgecolors="k", zorder=5)
ax4.text(-np.log10(top_tlr["p_eq"]) - 12, -np.log10(top_tlr["p_gw"]) + 0.15,
         f"{top_tlr['rsid_eq']}\n(SMR P=0.0065)", fontsize=8, fontweight="bold")
ax4.set_xlabel("-log10(TLR4 Blood cis-eQTL P)")
ax4.set_ylabel("-log10(KOA GWAS P)")
ax4.set_title("D. TLR4 LocusCompare (Whole Blood eQTL vs KOA)", fontweight="bold")
ax4.grid(alpha=0.25)

plt.savefig(os.path.join(FIG_DIR, "fig7_stage4_genetic_causality.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig7_stage4_genetic_causality.png successfully.")
