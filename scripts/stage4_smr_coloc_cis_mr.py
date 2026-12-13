import os
import glob
import json
import numpy as np
import pandas as pd
from scipy import stats, special
from statsmodels.stats.multitest import multipletests

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage4"
os.makedirs(OUT_DIR, exist_ok=True)

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def logsumexp(arr):
    if len(arr) == 0:
        return -np.inf
    m = np.max(arr)
    return m + np.log(np.sum(np.exp(arr - m)))


def coloc_abf(b1, se1, b2, se2, W1=0.15**2, W2=0.20**2, p1=1e-4, p2=1e-4, p12=1e-5):
    """
    Giambartolomei et al. (2014) Bayesian Colocalization (coloc.abf).
    Trait 1: cis-eQTL (quantitative, W1 = 0.15^2)
    Trait 2: GWAS log-OR (case-control, W2 = 0.20^2)
    """
    v1 = se1 ** 2
    v2 = se2 ** 2
    z1 = b1 / se1
    z2 = b2 / se2

    r1 = W1 / (W1 + v1)
    r2 = W2 / (W2 + v2)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))
    lsum = l1 + l2

    lh0 = 0.0
    lh1 = np.log(p1) + logsumexp(l1)
    lh2 = np.log(p2) + logsumexp(l2)
    # H3: independent causal SNPs (sum_{i != j} exp(l1_i + l2_j))
    sum_l12 = logsumexp(l1) + logsumexp(l2)
    sum_diag = logsumexp(lsum)
    if sum_l12 > sum_diag:
        lh3 = np.log(p1) + np.log(p2) + sum_l12 + np.log1p(-np.exp(sum_diag - sum_l12))
    else:
        lh3 = -np.inf
    lh4 = np.log(p12) + sum_diag

    all_lh = np.array([lh0, lh1, lh2, lh3, lh4])
    denom = logsumexp(all_lh)
    pp = np.exp(all_lh - denom)
    return {"PP.H0": pp[0], "PP.H1": pp[1], "PP.H2": pp[2], "PP.H3": pp[3], "PP.H4": pp[4]}


def load_outcome_locus(sym, outcome):
    p = os.path.join(LOCI_DIR, f"{sym}_{outcome}.tsv.gz")
    if not os.path.exists(p) or os.path.getsize(p) < 30:
        return pd.DataFrame()
    df = pd.read_csv(p, sep="\t")
    if df.empty:
        return df
    df["pos"] = pd.to_numeric(df["base_pair_location"], errors="coerce")
    df["ea"] = df["effect_allele"].astype(str).str.upper()
    df["oa"] = df["other_allele"].astype(str).str.upper()
    df["p"] = pd.to_numeric(df["p_value"], errors="coerce")
    df["eaf"] = pd.to_numeric(df["effect_allele_frequency"], errors="coerce")
    if outcome == "KOA":
        or_v = pd.to_numeric(df["odds_ratio"], errors="coerce")
        ci_u = pd.to_numeric(df["ci_upper"], errors="coerce")
        ci_l = pd.to_numeric(df["ci_lower"], errors="coerce")
        df["beta"] = np.log(or_v)
        df["se"] = (np.log(ci_u) - np.log(ci_l)) / (2.0 * 1.959964)
    else:
        df["beta"] = pd.to_numeric(df["beta"], errors="coerce")
        df["se"] = pd.to_numeric(df["standard_error"], errors="coerce")
    df = df.dropna(subset=["pos", "beta", "se", "p"])
    df = df[(df["se"] > 0) & (df["ea"].str.len() == 1) & (df["oa"].str.len() == 1)]
    df["pos"] = df["pos"].astype(int)
    # Keep smallest p per position+alleles if duplicates exist
    df = df.sort_values("p").drop_duplicates(subset=["pos", "ea", "oa"])
    return df


def load_eqtl_locus(sym, eq_name):
    p = os.path.join(LOCI_DIR, f"{sym}_{eq_name}.tsv.gz")
    if not os.path.exists(p) or os.path.getsize(p) < 30:
        return pd.DataFrame()
    df = pd.read_csv(p, sep="\t")
    if df.empty:
        return df
    df["pos"] = pd.to_numeric(df["position"], errors="coerce")
    # In eQTL Catalogue, beta/se are relative to 'alt' allele (effect_allele = alt, other_allele = ref)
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
    df = df.sort_values("p").drop_duplicates(subset=["pos", "ea", "oa"])
    return df


def match_and_harmonize_locus(eq_df, gw_df):
    m = eq_df.merge(gw_df, on="pos", suffixes=("_eq", "_gw"))
    if m.empty:
        return m
    signs = []
    keep = []
    for i, r in m.iterrows():
        e1, o1 = r["ea_eq"], r["oa_eq"]
        e2, o2 = r["ea_gw"], r["oa_gw"]
        if COMP.get(e1) == o1:
            # Palindromic SNP: strictly require same allele pair and unambiguous true EAF (af = ac/an vs eaf)
            if {e1, o1} != {e2, o2}:
                keep.append(False)
                signs.append(1.0)
                continue
            af = r.get("af", np.nan)
            eaf = r.get("eaf", np.nan)
            if pd.isna(af) or pd.isna(eaf) or (0.42 <= af <= 0.58) or (0.42 <= eaf <= 0.58):
                keep.append(False)
                signs.append(1.0)
                continue
            signs.append(1.0 if ((af < 0.5) == (eaf < 0.5)) else -1.0)
            keep.append(True)
        else:
            if e1 == e2 and o1 == o2:
                signs.append(1.0); keep.append(True)
            elif e1 == o2 and o1 == e2:
                signs.append(-1.0); keep.append(True)
            elif COMP.get(e1) == e2 and COMP.get(o1) == o2:
                signs.append(1.0); keep.append(True)
            elif COMP.get(e1) == o2 and COMP.get(o1) == e2:
                signs.append(-1.0); keep.append(True)
            else:
                keep.append(False); signs.append(1.0)
    m = m[keep].copy()
    if m.empty:
        return m
    signs = np.array([s for k, s in zip(keep, signs) if k])
    m["beta_gw_h"] = m["beta_gw"] * signs
    m = m.drop_duplicates(subset=["pos"])
    return m


def classify_coloc(pph3, pph4):
    if pph4 >= 0.50:
        return "Colocalized (PP.H4>=0.50)"
    if pph3 >= 0.50:
        return "Linkage_Confounding (PP.H3>=0.50)"
    if (pph3 + pph4) >= 0.50:
        return "H3+H4>=0.50 (Indeterminate)"
    return "Low_Power (H0/H1/H2 dominant)"


def main():
    genes = [
        "S100A9", "S100A8", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "TCF7L2",
        "NFIC", "NFIX", "PTPRS", "ZFHX3", "NOL3", "HSPB6", "HPS5", "FANCI",
        "BATF", "STAT2", "CEBPB", "KLF4", "TLR4", "CD14", "SPP1", "CD44", "ITGB1", "MMP1"
    ]

    results = []
    for sym in genes:
        for eq_name in ["Blood", "Mono", "MacroIFNg"]:
            eq_df = load_eqtl_locus(sym, eq_name)
            if eq_df.empty:
                continue
            for outcome in ["KOA", "RA"]:
                gw_df = load_outcome_locus(sym, outcome)
                if gw_df.empty:
                    continue
                m = match_and_harmonize_locus(eq_df, gw_df)
                if len(m) < 20:
                    continue

                # Top cis-eQTL in matched locus (single-SNP SMR)
                m_sorted = m.sort_values("p_eq")
                top = m_sorted.iloc[0]
                z_eq = top["beta_eq"] / top["se_eq"]
                z_gw = top["beta_gw_h"] / top["se_gw"]
                f_stat = z_eq ** 2
                t_smr = (z_eq ** 2 * z_gw ** 2) / (z_eq ** 2 + z_gw ** 2)
                p_smr = stats.chi2.sf(t_smr, df=1)
                b_smr = top["beta_gw_h"] / top["beta_eq"]
                se_smr = abs(b_smr) / np.sqrt(max(t_smr, 1e-12))

                # Colocalization (coloc.abf) across all shared SNPs in +/-150kb locus
                coloc_res = coloc_abf(m["beta_eq"].values, m["se_eq"].values, m["beta_gw_h"].values, m["se_gw"].values)
                pph4 = coloc_res["PP.H4"]
                pph3 = coloc_res["PP.H3"]
                # Gate Cond_PP.H4 strictly on PP.H3 + PP.H4 >= 0.50
                cond_h4 = (pph4 / (pph3 + pph4)) if (pph3 + pph4) >= 0.50 else np.nan

                results.append({
                    "Gene": sym,
                    "eQTL_Cell": eq_name,
                    "Outcome": outcome,
                    "N_Shared_SNPs": len(m),
                    "Top_eQTL_SNP": top["rsid_eq"],
                    "Top_eQTL_P": top["p_eq"],
                    "Top_eQTL_F": f_stat,
                    "Top_GWAS_at_eQTL_P": top["p_gw"],
                    "Min_GWAS_Locus_P": m["p_gw"].min(),
                    "SMR_Beta": b_smr,
                    "SMR_SE": se_smr,
                    "SMR_OR": np.exp(b_smr),
                    "SMR_P": p_smr,
                    "PP.H0": coloc_res["PP.H0"],
                    "PP.H1": coloc_res["PP.H1"],
                    "PP.H2": coloc_res["PP.H2"],
                    "PP.H3": pph3,
                    "PP.H4": pph4,
                    "Cond_PP.H4": cond_h4,
                    "Coloc_Status": classify_coloc(pph3, pph4),
                })

    res_df = pd.DataFrame(results)
    res_df["SMR_FDR"] = multipletests(res_df["SMR_P"], method="fdr_bh")[1]
    res_df = res_df.sort_values(["SMR_P", "PP.H4"], ascending=[True, False])
    res_df.to_csv(os.path.join(OUT_DIR, "stage4_smr_coloc_all.csv"), index=False)

    print("=== Top SMR + Coloc Results (Filtered Top eQTL F > 10) ===")
    strong = res_df[res_df["Top_eQTL_F"] > 10].copy()
    print(strong.head(30)[
        ["Gene", "eQTL_Cell", "Outcome", "Top_eQTL_SNP", "Top_eQTL_P", "Top_eQTL_F", "SMR_OR", "SMR_P", "SMR_FDR", "Min_GWAS_Locus_P", "PP.H3", "PP.H4", "Cond_PP.H4", "Coloc_Status"]
    ].round(4).to_string(index=False))

    print("\n=== High-Confidence Colocalization (PP.H4 >= 0.50 or Cond_PP.H4 >= 0.75 with H3+H4 >= 0.50) ===")
    coloc_hits = res_df[(res_df["PP.H4"] >= 0.50) | (res_df["Cond_PP.H4"] >= 0.75)]
    print(coloc_hits[
        ["Gene", "eQTL_Cell", "Outcome", "Top_eQTL_SNP", "Top_eQTL_P", "SMR_OR", "SMR_P", "SMR_FDR", "Min_GWAS_Locus_P", "PP.H3", "PP.H4", "Cond_PP.H4", "Coloc_Status"]
    ].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
