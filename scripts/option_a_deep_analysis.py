import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from stage1_preprocess import combat_batch_correct
from stage4_part1_ra_koa_and_cs_mr import clump_by_distance, harmonize_snps, mr_suite
from stage4_smr_coloc_cis_mr import coloc_abf, load_eqtl_locus, load_outcome_locus, match_and_harmonize_locus, classify_coloc

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"
S2_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage2"
S3_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage3"
S4_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage4"
SC_DIR = r"d:\Antigravity-------01\ra_koa_study\results\scrna"
REF_DIR = r"d:\Antigravity-------01\ra_koa_study\data\references"
OPT_A_DIR = r"d:\Antigravity-------01\ra_koa_study\results\option_a"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"


def steiger_test(z_exp, n_exp, z_out, n_out):
    """Hemani et al. (2017) Steiger directionality test."""
    r2_exp = (z_exp ** 2) / (z_exp ** 2 + max(n_exp - 2, 1))
    r2_out = (z_out ** 2) / (z_out ** 2 + max(n_out - 2, 1))
    r_exp = np.sqrt(r2_exp)
    r_out = np.sqrt(r2_out)
    # Fisher z transformation
    z1 = np.arctanh(min(r_exp, 0.9999))
    z2 = np.arctanh(min(r_out, 0.9999))
    se_diff = np.sqrt(1.0 / max(n_exp - 3, 1) + 1.0 / max(n_out - 3, 1))
    z_steiger = (z1 - z2) / se_diff
    p_steiger = 2.0 * stats.norm.sf(abs(z_steiger))
    return r2_exp, r2_out, r2_exp > r2_out, z_steiger, p_steiger


# === 1. Bidirectional Disease-Level MR (KOA -> RA Reverse MR vs RA -> KOA Forward MR) ===
print("=== 1. Bidirectional Disease-Level MR (KOA -> RA Reverse MR) ===", flush=True)
rev_df = pd.read_csv(os.path.join(OPT_A_DIR, "koa_to_ra_snps.tsv.gz"), sep="\t")
for col in ["koa_or", "koa_ci_l", "koa_ci_u", "koa_p", "koa_eaf", "ra_beta", "ra_se", "ra_p", "ra_eaf"]:
    rev_df[col] = pd.to_numeric(rev_df[col], errors="coerce")
rev_df["koa_beta"] = np.log(rev_df["koa_or"])
rev_df["koa_se"] = (np.log(rev_df["koa_ci_u"]) - np.log(rev_df["koa_ci_l"])) / (2.0 * 1.959964)
rev_df["F_stat"] = (rev_df["koa_beta"] / rev_df["koa_se"]) ** 2
rev_df = rev_df.dropna(subset=["koa_beta", "koa_se", "ra_beta", "ra_se"])
rev_df = rev_df[(rev_df["koa_p"] < 5e-8) & (rev_df["F_stat"] > 10.0)]
rev_non_mhc = rev_df[~((rev_df["chr"].astype(str) == "6") & (rev_df["pos"].between(25000000, 35000000)))]
rev_clump = clump_by_distance(rev_non_mhc, p_col="koa_p", kb=10000)

ih, byh, syh = harmonize_snps(
    rev_clump["koa_beta"].values, rev_clump["koa_se"].values, rev_clump["koa_ea"].values, rev_clump["koa_oa"].values, rev_clump["koa_eaf"].values,
    rev_clump["ra_beta"].values, rev_clump["ra_se"].values, rev_clump["ra_ea"].values, rev_clump["ra_oa"].values, rev_clump["ra_eaf"].values,
)
rev_h = rev_clump.iloc[ih].copy()
rev_h["ra_beta_h"] = byh
rev_h["ra_se_h"] = syh
rev_h.to_csv(os.path.join(OPT_A_DIR, "koa_to_ra_harmonized_ivs.csv"), index=False)
res_rev = mr_suite(rev_h["koa_beta"].values, rev_h["koa_se"].values, byh, syh)
print(f"KOA -> RA (non-MHC, clumped 10Mb, N={res_rev['n_snps']} IVs, mean F={rev_h['F_stat'].mean():.1f}):")
for k in ["ivw_or", "ivw_or_l95", "ivw_or_u95", "ivw_p", "wm_or", "wm_p", "egger_beta", "egger_p", "egger_intercept_p", "cochran_Q_p"]:
    print(f"  {k}: {res_rev[k]:.4f}" if isinstance(res_rev[k], float) else f"  {k}: {res_rev[k]}")
pd.DataFrame([{k: v for k, v in res_rev.items() if k not in ("loo_betas", "outlier_idx")}]).to_csv(
    os.path.join(OPT_A_DIR, "koa_to_ra_reverse_mr.csv"), index=False
)

# === 2. Multi-GWAS Replication + Multi-Tissue eQTL + Steiger Test for NFIC & SLC39A8 ===
print("\n=== 2. Independent GWAS Replication & Steiger Test for NFIC & SLC39A8 ===", flush=True)

def load_any_gwas(sym, gname):
    if gname in ("KOA", "RA"):
        return load_outcome_locus(sym, gname)
    p = os.path.join(OPT_A_DIR, f"{sym}_{gname}.tsv.gz")
    if not os.path.exists(p) or os.path.getsize(p) < 40:
        return pd.DataFrame()
    df = pd.read_csv(p, sep="\t")
    if df.empty:
        return df
    df["pos"] = pd.to_numeric(df["base_pair_location"], errors="coerce")
    df["ea"] = df["effect_allele"].astype(str).str.upper()
    df["oa"] = df["other_allele"].astype(str).str.upper()
    df["p"] = pd.to_numeric(df["p_value"], errors="coerce")
    df["eaf"] = pd.to_numeric(df["effect_allele_frequency"], errors="coerce")
    if "beta" in df.columns and pd.to_numeric(df["beta"], errors="coerce").notna().sum() > 10:
        df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
        df["se"] = pd.to_numeric(df["standard_error"], errors="coerce")
    else:
        or_v = pd.to_numeric(df["odds_ratio"], errors="coerce")
        ci_u = pd.to_numeric(df["ci_upper"], errors="coerce")
        ci_l = pd.to_numeric(df["ci_lower"], errors="coerce")
        df["beta"] = np.log(or_v)
        df["se"] = (np.log(ci_u) - np.log(ci_l)) / (2.0 * 1.959964)
    df = df.dropna(subset=["pos", "beta", "se", "p"])
    df = df[(df["se"] > 0) & (df["ea"].str.len() == 1) & (df["oa"].str.len() == 1)]
    df["pos"] = df["pos"].astype(int)
    return df.sort_values("p").drop_duplicates(subset=["pos", "ea", "oa"])

def load_any_eqtl(sym, ename):
    if ename in ("Blood", "Mono", "MacroIFNg"):
        return load_eqtl_locus(sym, ename)
    p = os.path.join(OPT_A_DIR, f"{sym}_{ename}.tsv.gz")
    if not os.path.exists(p) or os.path.getsize(p) < 40:
        return pd.DataFrame()
    df = pd.read_csv(p, sep="\t")
    if df.empty:
        return df
    df["pos"] = pd.to_numeric(df["position"], errors="coerce")
    df["ea"] = df["alt"].astype(str).str.upper()
    df["oa"] = df["ref"].astype(str).str.upper()
    df["p"] = pd.to_numeric(df["pvalue"], errors="coerce")
    df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
    df["se"] = pd.to_numeric(df["se"], errors="coerce")
    df["maf"] = pd.to_numeric(df["maf"], errors="coerce")
    if "ac" in df.columns and "an" in df.columns:
        ac = pd.to_numeric(df["ac"], errors="coerce")
        an = pd.to_numeric(df["an"], errors="coerce")
        df["af"] = np.where(an > 0, ac / an, np.nan)
    elif "af" in df.columns:
        df["af"] = pd.to_numeric(df["af"], errors="coerce")
    else:
        df["af"] = np.nan
    df = df.dropna(subset=["pos", "beta", "se", "p"])
    df = df[(df["se"] > 0) & (df["ea"].str.len() == 1) & (df["oa"].str.len() == 1)]
    df["pos"] = df["pos"].astype(int)
    return df.sort_values("p").drop_duplicates(subset=["pos", "ea", "oa"])

eq_sample_sizes = {
    "Blood": 670, "Mono": 191, "MacroIFNg": 84,
    "eQTL_Fibroblast_QTD000216": 483, "eQTL_MacroNaive_QTD000001": 84
}
gw_eff_n = {
    "KOA": 550000, "OA_MVP_GCST90476383": 168000, "OA_Eur_GCST90134290": 398000,
    "RA": 69000, "RA_Ishigaki_Multi": 115000
}

rep_rows = []
for sym in ["NFIC", "SLC39A8"]:
    for eq_nm, n_eq in eq_sample_sizes.items():
        eq_df = load_any_eqtl(sym, eq_nm)
        if eq_df.empty:
            continue
        for gw_nm, n_gw in gw_eff_n.items():
            gw_df = load_any_gwas(sym, gw_nm)
            if gw_df.empty:
                continue
            m = match_and_harmonize_locus(eq_df, gw_df)
            if len(m) < 20:
                continue
            m_s = m.sort_values("p_eq")
            top = m_s.iloc[0]
            z_eq = top["beta_eq"] / top["se_eq"]
            z_gw = top["beta_gw_h"] / top["se_gw"]
            f_stat = z_eq ** 2
            if f_stat < 10.0:
                continue
            t_smr = (z_eq ** 2 * z_gw ** 2) / (z_eq ** 2 + z_gw ** 2)
            p_smr = stats.chi2.sf(t_smr, df=1)
            b_smr = top["beta_gw_h"] / top["beta_eq"]
            se_smr = abs(b_smr) / np.sqrt(max(t_smr, 1e-12))

            r2_e, r2_o, dir_ok, z_st, p_st = steiger_test(z_eq, n_eq, z_gw, n_gw)
            coloc_res = coloc_abf(m["beta_eq"].values, m["se_eq"].values, m["beta_gw_h"].values, m["se_gw"].values)
            pph3, pph4 = coloc_res["PP.H3"], coloc_res["PP.H4"]
            cond_h4 = (pph4 / (pph3 + pph4)) if (pph3 + pph4) >= 0.50 else np.nan

            rep_rows.append({
                "Gene": sym, "eQTL_Tissue": eq_nm.replace("eQTL_", ""), "GWAS_Cohort": gw_nm,
                "N_Shared_SNPs": len(m),
                "Top_SNP": top["rsid_eq"], "Top_eQTL_P": top["p_eq"], "F_stat": f_stat,
                "SMR_Beta": b_smr, "SMR_SE": se_smr, "SMR_OR": np.exp(b_smr), "SMR_P": p_smr,
                "Steiger_Correct_Dir": dir_ok, "Steiger_P": p_st,
                "PP.H3": pph3, "PP.H4": pph4, "Cond_PP.H4": cond_h4,
                "Coloc_Status": classify_coloc(pph3, pph4),
                "Min_GWAS_P": m["p_gw"].min(),
            })

rep_df = pd.DataFrame(rep_rows)
rep_df["Rep_SMR_FDR"] = multipletests(rep_df["SMR_P"], method="fdr_bh")[1]
rep_df = rep_df.sort_values(["Gene", "SMR_P"])
rep_df.to_csv(os.path.join(OPT_A_DIR, "option_a_replication_and_steiger.csv"), index=False)
print(rep_df[rep_df["SMR_P"] < 0.15][
    ["Gene", "eQTL_Tissue", "GWAS_Cohort", "Top_SNP", "F_stat", "SMR_OR", "SMR_P", "Rep_SMR_FDR", "Steiger_Correct_Dir", "Steiger_P", "PP.H3", "PP.H4", "Cond_PP.H4"]
].round(4).to_string(index=False))

# Check rs13107325 (SLC39A8 Ala391Thr) specifically across all KOA/RA cohorts
print("\n=== Checking Functional Missense Variant rs13107325 (SLC39A8 Ala391Thr) ===")
for gw_nm in ["KOA", "OA_MVP_GCST90476383", "OA_Eur_GCST90134290", "RA", "RA_Ishigaki_Multi"]:
    gdf = load_any_gwas("SLC39A8", gw_nm)
    if not gdf.empty and "rsid" in gdf.columns:
        hit = gdf[gdf["rsid"] == "rs13107325"]
        if not hit.empty:
            h0 = hit.iloc[0]
            print(f"  {gw_nm:22s}: OR={np.exp(h0['beta']):.4f}, P={h0['p']:.4g}, EAF={h0['eaf']:.3f}")

# === 3. Multi-Omic & Single-Cell Deep Profiling of NFIC & SLC39A8 ===
print("\n=== 3. Multi-Omic & Cartilage/Immune Correlation Profiling ===", flush=True)
expr_rna = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta_rna = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_meta.csv")).set_index("GSM")
oa_sub = pd.read_csv(os.path.join(S2_DIR, "GSE89408_oa_subtypes.csv")).set_index("GSM")
ssg_rna = pd.read_csv(os.path.join(S2_DIR, "GSE89408_ssgsea.csv"), index_col=0)
conc = pd.read_csv(os.path.join(S2_DIR, "stage2_concordant_immune_cells.csv"))
shared_cells = conc[(conc["Algorithm"] == "ssGSEA") & (conc["Shared_Core"]) & (conc["Micro_Rho"] > 0)]["CellType"].tolist()

# Stage-wise progression in GSE89408
stage_lbl = meta_rna["group_detail"].copy()
for gsm, r in oa_sub.iterrows():
    stage_lbl.loc[gsm] = r["KOA_Subtype"]
stages = ["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "Arthralgia", "UA", "RA_early", "RA_established"]
prog_df = pd.DataFrame({g: expr_rna.loc[g] for g in ["NFIC", "SLC39A8"] if g in expr_rna.index})
prog_df["Stage"] = stage_lbl
prog_means = prog_df[prog_df["Stage"].isin(stages)].groupby("Stage").mean().loc[stages]
prog_means.to_csv(os.path.join(OPT_A_DIR, "option_a_gse89408_progression.csv"))
print("GSE89408 Progression Means:")
print(prog_means.round(3).to_string())

# Correlations with 11 shared immune traits in GSE89408
imm_corr = pd.DataFrame(index=shared_cells, columns=["NFIC_r", "NFIC_P", "SLC39A8_r", "SLC39A8_P"], dtype=float)
for ct in shared_cells:
    for g in ["NFIC", "SLC39A8"]:
        if g in expr_rna.index:
            r, p = stats.pearsonr(expr_rna.loc[g, ssg_rna.index], ssg_rna[ct])
            imm_corr.loc[ct, f"{g}_r"] = r
            imm_corr.loc[ct, f"{g}_P"] = p
imm_corr.to_csv(os.path.join(OPT_A_DIR, "option_a_immune_correlations.csv"))

# Correlations in Knee Cartilage (GSE114007) with ECM homeostasis & catabolism (unsupervised ComBat)
val_cart_raw = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_expr.csv.gz"), index_col=0)
meta_cart = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_meta.csv")).set_index("GSM")
val_cart = combat_batch_correct(val_cart_raw, batch=meta_cart.loc[val_cart_raw.columns, "platform"].values, group=None)
cart_markers = ["COL2A1", "ACAN", "SOX9", "MMP13", "MMP3", "ADAMTS5", "MTF1", "PTEN", "SENP8", "TCF7L1"]
cart_corr = pd.DataFrame(index=[m for m in cart_markers if m in val_cart.index])
for g in ["NFIC", "SLC39A8"]:
    if g in val_cart.index:
        rs, ps = [], []
        for m in cart_corr.index:
            r, p = stats.pearsonr(val_cart.loc[g], val_cart.loc[m])
            rs.append(r); ps.append(p)
        cart_corr[f"{g}_r"] = rs
        cart_corr[f"{g}_P"] = ps
cart_corr.to_csv(os.path.join(OPT_A_DIR, "option_a_cartilage_ecm_correlations.csv"))
print("\nGSE114007 Knee Cartilage ECM/Catabolism Correlations (Unsupervised ComBat):")
print(cart_corr.round(3).to_string())

# Focused 2-Gene (NFIC + SLC39A8) Option A Diagnostic Validation
val_ra = pd.read_csv(os.path.join(S1_DIR, "val_ra_gse77298_expr.csv.gz"), index_col=0)
meta_ra = pd.read_csv(os.path.join(S1_DIR, "val_ra_gse77298_meta.csv")).set_index("GSM")
val_oa = pd.read_csv(os.path.join(S1_DIR, "val_oa_gse82107_expr.csv.gz"), index_col=0)
meta_oa = pd.read_csv(os.path.join(S1_DIR, "val_oa_gse82107_meta.csv")).set_index("GSM")

opt_panel = ["NFIC", "SLC39A8"]
disc_sub = meta_rna[meta_rna["group"].isin(["Normal", "RA"])].index
X_tr2 = StandardScaler().fit_transform(expr_rna.loc[opt_panel, disc_sub].T.values)
y_tr2 = (meta_rna.loc[disc_sub, "group"] == "RA").astype(int).values
clf2 = LogisticRegression(C=0.1, random_state=42).fit(X_tr2, y_tr2)
print(f"\nFrozen 2-Gene Option A Model (NFIC={clf2.coef_[0][0]:.3f}, SLC39A8={clf2.coef_[0][1]:.3f}):")
for nm, edf, mdf, clbl in [
    ("GSE89408_OA", expr_rna.loc[:, meta_rna[meta_rna["group"].isin(["Normal", "OA"])].index], meta_rna.loc[meta_rna["group"].isin(["Normal", "OA"])], "OA"),
    ("GSE77298_RA_Syn", val_ra, meta_ra, "RA"),
    ("GSE82107_KOA_Syn", val_oa, meta_oa, "OA"),
    ("GSE114007_KOA_Cart", val_cart, meta_cart, "OA"),
]:
    X_te = StandardScaler().fit_transform(edf.loc[opt_panel].T.values)
    y_te = (mdf.loc[edf.columns, "group"] == clbl).astype(int).values
    auc = roc_auc_score(y_te, clf2.predict_proba(X_te)[:, 1])
    print(f"  {nm}: AUC = {auc:.4f}")

# === 4. AlphaFold 3D Structural Analysis of SLC39A8 (ZIP8) & NFIC ===
print("\n=== 4. AlphaFold 3D Structure & Functional Cavity Analysis ===", flush=True)
parser = PDBParser(QUIET=True)
sr = ShrakeRupley()

struct_summary = []
for sym, acc in [("SLC39A8", "Q9C0K1"), ("NFIC", "P08651")]:
    u_json = json.load(open(os.path.join(OPT_A_DIR, f"{sym}_{acc}_uniprot.json")))
    pdb_p = os.path.join(OPT_A_DIR, f"{sym}_{acc}_AF.pdb")
    structure = parser.get_structure(sym, pdb_p)
    sr.compute(structure, level="R")
    model = structure[0]
    chain = list(model.get_chains())[0]
    res_list = [r for r in chain.get_residues() if "CA" in r]
    plddts = np.array([r["CA"].get_bfactor() for r in res_list])
    sasas = np.array([r.sasa for r in res_list])

    feats = u_json.get("features", [])
    domains = []
    bind_sites = []
    for ft in feats:
        tp = ft.get("type")
        loc = ft.get("location", {})
        st = loc.get("start", {}).get("value")
        en = loc.get("end", {}).get("value")
        desc = ft.get("description", "")
        if tp in ("Domain", "Transmembrane", "DNA binding", "Region"):
            domains.append((tp, st, en, desc))
        elif tp in ("Binding site", "Active site"):
            bind_sites.append((st, en, desc))

    # Measure AlphaFold pLDDT on structured domain vs whole protein
    if sym == "SLC39A8":
        # Check ZIP transmembrane domain (TMs & Binuclear M1/M2 metal pore residues) + Ala391Thr (rs13107325)
        tm_res = [r for r in res_list if any(tp == "Transmembrane" and st <= r.id[1] <= en for tp, st, en, _ in domains)]
        tm_plddt = np.mean([r["CA"].get_bfactor() for r in tm_res]) if tm_res else np.nan
        # Metal binding residues in UniProt or conserved HEXXH / EEXXH (His314, Glu343, His344, Glu348, Asp318)
        bs_coords = []
        bs_names = []
        for st, en, desc in bind_sites:
            for r in res_list:
                if r.id[1] == st:
                    bs_coords.append(r["CA"].get_coord())
                    bs_names.append(f"{r.get_resname()}{st}({desc[:20]})")
        r391 = [r for r in res_list if r.id[1] == 391]
        sasa_391 = r391[0].sasa if r391 else np.nan
        plddt_391 = r391[0]["CA"].get_bfactor() if r391 else np.nan
        dist_391_pore = min([np.linalg.norm(r391[0]["CA"].get_coord() - c) for c in bs_coords]) if (r391 and bs_coords) else np.nan
        pore_span = max([np.linalg.norm(c1 - c2) for c1 in bs_coords for c2 in bs_coords]) if len(bs_coords) >= 2 else np.nan
        print(f"  SLC39A8 (460 aa): mean pLDDT={plddts.mean():.1f}, TM-domain pLDDT={tm_plddt:.1f}, binding sites={len(bs_coords)}")
        print(f"    Metal-binding pocket span={pore_span:.2f} A; Ala391(rs13107325) pLDDT={plddt_391:.1f}, SASA={sasa_391:.2f} A^2, min dist to pore={dist_391_pore:.2f} A")
        struct_summary.append({
            "Protein": sym, "UniProt": acc, "Length_aa": len(res_list),
            "Mean_pLDDT": plddts.mean(), "Core_Domain_pLDDT": tm_plddt,
            "N_Binding_Residues": len(bs_coords), "Pocket_Span_A": pore_span,
            "Key_Notes": f"Ala391 pLDDT={plddt_391:.1f}, min dist to M1/M2 site={dist_391_pore:.1f} A"
        })
    else:
        # NFIC NFI DNA-binding MH1 domain (~1-220 aa) vs disordered C-terminal transactivation domain
        mh1_res = [r for r in res_list if 1 <= r.id[1] <= 210]
        mh1_plddt = np.mean([r["CA"].get_bfactor() for r in mh1_res])
        cterm_plddt = np.mean([r["CA"].get_bfactor() for r in res_list if r.id[1] > 220])
        print(f"  NFIC ({len(res_list)} aa): mean pLDDT={plddts.mean():.1f}, N-term MH1 DNA-binding domain (1-210) pLDDT={mh1_plddt:.1f}, C-term TAD pLDDT={cterm_plddt:.1f}")
        struct_summary.append({
            "Protein": sym, "UniProt": acc, "Length_aa": len(res_list),
            "Mean_pLDDT": plddts.mean(), "Core_Domain_pLDDT": mh1_plddt,
            "N_Binding_Residues": len(bind_sites), "Pocket_Span_A": np.nan,
            "Key_Notes": f"Ordered N-term MH1 DNA-binding domain (pLDDT={mh1_plddt:.1f}) vs disordered C-term TAD ({cterm_plddt:.1f})"
        })

pd.DataFrame(struct_summary).to_csv(os.path.join(OPT_A_DIR, "option_a_structural_summary.csv"), index=False)

# === 5. Generate Option A Comprehensive Verification Figure ===
fig = plt.figure(figsize=(16, 12))
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

# Panel A: Bidirectional Disease MR + Tri-Tissue & Replication cis-MR Forest Plot
ax1 = fig.add_subplot(gs[0, 0])
ra_fwd = pd.read_csv(os.path.join(S4_DIR, "ra_to_koa_mr_results.csv")).iloc[0]
forest = [
    ("RA -> KOA (38 IVs)", ra_fwd["ivw_or"], ra_fwd["ivw_or_l95"], ra_fwd["ivw_or_u95"], ra_fwd["ivw_p"]),
    ("KOA -> RA Reverse (IVW)", res_rev["ivw_or"], res_rev["ivw_or_l95"], res_rev["ivw_or_u95"], res_rev["ivw_p"]),
]
for _, r in rep_df[(rep_df["Gene"].isin(["NFIC", "SLC39A8"])) & (rep_df["GWAS_Cohort"].isin(["KOA", "OA_MVP_GCST90476383", "OA_Eur_GCST90134290"])) & (rep_df["SMR_P"] < 0.10)].head(10).iterrows():
    or_v = r["SMR_OR"]
    p_v = r["SMR_P"]
    se = r["SMR_SE"]
    forest.append((f"{r['Gene']} ({r['eQTL_Tissue']}) -> {r['GWAS_Cohort'][:6]}", or_v, np.exp(np.log(or_v)-1.96*se), np.exp(np.log(or_v)+1.96*se), p_v))

fdf = pd.DataFrame(forest, columns=["Label", "OR", "L95", "U95", "P"]).iloc[::-1]
yp = np.arange(len(fdf))
cols_f = ["#d62728" if "->" in l and "KOA" in l and ("NFIC" in l or "SLC39A8" in l) else "#4c72b0" for l in fdf["Label"]]
ax1.errorbar(fdf["OR"], yp, xerr=[fdf["OR"]-fdf["L95"], fdf["U95"]-fdf["OR"]], fmt="o", color="#1f77b4", ecolor="black", elinewidth=1.4, capsize=3)
ax1.axvline(1.0, ls="--", color="#d62728", lw=1)
ax1.set_yticks(yp)
ax1.set_yticklabels([f"{r['Label']} (P={r['P']:.3f})" for _, r in fdf.iterrows()], fontsize=8)
ax1.set_xlabel("Odds Ratio (95% CI)")
ax1.set_title("A. Bidirectional Disease MR & Multi-Cohort cis-MR Replication", fontweight="bold")
ax1.grid(axis="x", alpha=0.25)

# Panel B: GSE89408 Progression Trajectory (NFIC & SLC39A8)
ax2 = fig.add_subplot(gs[0, 1])
st_short = ["Normal", "Low_KOA", "High_KOA", "Arthralgia", "UA", "RA_early", "RA_est"]
x_st = np.arange(len(stages))
for g, col, mk in [("NFIC", "#1f77b4", "o"), ("SLC39A8", "#d62728", "^")]:
    vals = prog_means[g].values
    vals_z = (vals - vals.mean()) / (vals.std() + 1e-8)
    ax2.plot(x_st, vals_z, marker=mk, lw=2.5, ms=7, color=col, label=f"{g} (Z-scaled)")
ax2.set_xticks(x_st)
ax2.set_xticklabels(st_short, rotation=20, fontsize=8.5)
ax2.set_ylabel("Mean Z-score Expression (GSE89408, n=218)")
ax2.set_title("B. Synovial Trajectory: Normal -> KOA Subtypes -> RA", fontweight="bold")
ax2.legend(fontsize=9)
ax2.grid(alpha=0.25)

# Panel C: Immune Infiltration & Cartilage ECM Correlation Profile
ax3 = fig.add_subplot(gs[1, 0])
comb_corr = pd.concat([
    imm_corr[["NFIC_r", "SLC39A8_r"]].iloc[:8],
    cart_corr[["NFIC_r", "SLC39A8_r"]].loc[[m for m in ["COL2A1", "ACAN", "SOX9", "MMP13", "ADAMTS5", "PTEN"] if m in cart_corr.index]]
])
comb_corr.columns = ["NFIC (r)", "SLC39A8 (r)"]
sns.heatmap(comb_corr, cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax3, cbar_kws={"label": "Pearson r"})
ax3.axhline(8, color="k", lw=2)
ax3.set_title("C. Dual Link: Synovial Immunity (Top) & Cartilage ECM (Bottom)", fontweight="bold")
ax3.tick_params(axis="y", labelsize=8)

# Panel D: AlphaFold pLDDT Structural Confidence & Domain Architecture
ax4 = fig.add_subplot(gs[1, 1])
for sym, acc, col in [("SLC39A8", "Q9C0K1", "#d62728"), ("NFIC", "P08651", "#1f77b4")]:
    st = parser.get_structure(sym, os.path.join(OPT_A_DIR, f"{sym}_{acc}_AF.pdb"))[0]
    ch = list(st.get_chains())[0]
    res_l = [r for r in ch.get_residues() if "CA" in r]
    pos = [r.id[1] for r in res_l]
    bf = [r["CA"].get_bfactor() for r in res_l]
    ax4.plot(pos, bf, lw=1.4, color=col, alpha=0.85, label=f"{sym} ({acc})")
ax4.axhline(70, ls="--", color="gray", lw=0.9, label="Confident Fold (pLDDT=70)")
ax4.axvspan(1, 210, color="#1f77b4", alpha=0.08, label="NFIC MH1 DNA-binding")
ax4.axvline(391, color="#d62728", ls=":", lw=1.5, label="SLC39A8 Ala391Thr (rs13107325)")
ax4.set_xlabel("Amino Acid Residue Position")
ax4.set_ylabel("AlphaFold pLDDT Confidence")
ax4.set_title("D. 3D AlphaFold Domain Architecture & Functional Sites", fontweight="bold")
ax4.legend(fontsize=7.5, loc="lower left")
ax4.grid(alpha=0.25)

plt.savefig(os.path.join(FIG_DIR, "fig9_option_a_deep_verification.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig9_option_a_deep_verification.png successfully.")
