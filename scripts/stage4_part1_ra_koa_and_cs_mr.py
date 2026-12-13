import os
import json
import glob
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage4"
os.makedirs(OUT_DIR, exist_ok=True)

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def is_palindromic(a1, a2):
    return COMP.get(a1) == a2


def clump_by_distance(df, chr_col="chr", pos_col="pos", p_col="ra_p", kb=10000):
    """Distance-based clumping (10 Mb window) on sorted p-values as proxy for r2 < 0.001."""
    df = df.sort_values(p_col).copy()
    kept = []
    for _, row in df.iterrows():
        c, p = str(row[chr_col]), int(row[pos_col])
        too_close = any((str(k[chr_col]) == c and abs(int(k[pos_col]) - p) < kb * 1000) for k in kept)
        if not too_close:
            kept.append(row)
    return pd.DataFrame(kept)


def harmonize_snps(bx, sx, eax, oax, eaf_x, by, sy, eay, oay, eaf_y):
    """Harmonize exposure and outcome alleles, handling strand flips and palindromic SNPs."""
    keep_idx = []
    by_h, sy_h = [], []
    for i in range(len(bx)):
        a1x, a2x = str(eax[i]).upper(), str(oax[i]).upper()
        a1y, a2y = str(eay[i]).upper(), str(oay[i]).upper()
        if len(a1x) != 1 or len(a2x) != 1 or len(a1y) != 1 or len(a2y) != 1:
            continue
        if is_palindromic(a1x, a2x):
            if {a1x, a2x} != {a1y, a2y}:
                continue
            fx, fy = eaf_x[i], eaf_y[i]
            if np.isnan(fx) or np.isnan(fy) or (0.42 <= fx <= 0.58) or (0.42 <= fy <= 0.58):
                continue
            sign = 1.0 if ((fx < 0.5) == (fy < 0.5)) else -1.0
        else:
            if a1x == a1y and a2x == a2y:
                sign = 1.0
            elif a1x == a2y and a2x == a1y:
                sign = -1.0
            elif COMP.get(a1x) == a1y and COMP.get(a2x) == a2y:
                sign = 1.0
            elif COMP.get(a1x) == a2y and COMP.get(a2x) == a1y:
                sign = -1.0
            else:
                continue
        keep_idx.append(i)
        by_h.append(sign * by[i])
        sy_h.append(sy[i])
    return np.array(keep_idx), np.array(by_h), np.array(sy_h)


def mr_suite(bx, sx, by, sy):
    """Run IVW (RE/FE), Weighted Median, MR-Egger, Cochran's Q, and LOO."""
    n = len(bx)
    if n == 0:
        return {}
    if n == 1:
        b = by[0] / bx[0]
        se = abs(sy[0] / bx[0])
        p = 2 * stats.norm.sf(abs(b / se))
        return {"n_snps": 1, "method": "Wald_ratio", "beta": b, "se": se, "p": p, "or": np.exp(b)}

    w = 1.0 / (sy ** 2)
    # 1. IVW (fixed & multiplicative random effects)
    b_ivw = np.sum(w * bx * by) / np.sum(w * (bx ** 2))
    se_fe = np.sqrt(1.0 / np.sum(w * (bx ** 2)))
    Q = np.sum(w * ((by - b_ivw * bx) ** 2))
    Q_df = n - 1
    Q_p = stats.chi2.sf(Q, Q_df)
    phi = max(1.0, Q / max(Q_df, 1))
    se_re = se_fe * np.sqrt(phi)
    se_ivw = se_re if n >= 3 else se_fe
    p_ivw = 2 * stats.norm.sf(abs(b_ivw / se_ivw))

    # 2. Weighted Median (Bowden et al. 2016)
    ratios = by / bx
    w_med = (bx ** 2) / (sy ** 2)
    w_med = w_med / w_med.sum()
    order = np.argsort(ratios)
    r_ord = ratios[order]
    w_ord = w_med[order]
    cum_w = np.cumsum(w_ord) - 0.5 * w_ord
    b_wm = np.interp(0.5, cum_w, r_ord)
    # Bootstrap SE for weighted median
    rng = np.random.default_rng(42)
    boot_wm = []
    for _ in range(1000):
        bx_b = rng.normal(bx, sx)
        by_b = rng.normal(by, sy)
        rb = by_b / bx_b
        wb = (bx_b ** 2) / (sy ** 2)
        wb /= wb.sum()
        ob = np.argsort(rb)
        cw = np.cumsum(wb[ob]) - 0.5 * wb[ob]
        boot_wm.append(np.interp(0.5, cw, rb[ob]))
    se_wm = np.std(boot_wm, ddof=1)
    p_wm = 2 * stats.norm.sf(abs(b_wm / se_wm))

    # 3. MR-Egger (orient exposure alleles positive)
    s_orient = np.where(bx < 0, -1.0, 1.0)
    bx_e, by_e = bx * s_orient, by * s_orient
    if n >= 3:
        # WLS with intercept: by_e = alpha + b_egger * bx_e, weights = 1/sy^2
        X_e = np.column_stack([np.ones(n), bx_e])
        W = np.diag(w)
        XtWX_inv = np.linalg.inv(X_e.T @ W @ X_e)
        theta = XtWX_inv @ (X_e.T @ W @ by_e)
        resid_e = by_e - X_e @ theta
        sigma2_e = max(1.0, np.sum(w * resid_e ** 2) / max(n - 2, 1))
        cov_e = XtWX_inv * sigma2_e
        b_egger, se_egger = theta[1], np.sqrt(cov_e[1, 1])
        p_egger = 2 * stats.t.sf(abs(b_egger / se_egger), df=n - 2)
        int_egger, se_int = theta[0], np.sqrt(cov_e[0, 0])
        p_int = 2 * stats.t.sf(abs(int_egger / se_int), df=n - 2)
    else:
        b_egger = se_egger = p_egger = int_egger = p_int = np.nan

    # 4. Outlier-robust IVW (iterative leave-one-out Q / MR-PRESSO-like residual pruning at P_out < 0.05/n)
    loo_betas = []
    outliers = []
    for i in range(n):
        m = np.ones(n, dtype=bool)
        m[i] = False
        b_loo = np.sum(w[m] * bx[m] * by[m]) / np.sum(w[m] * (bx[m] ** 2))
        loo_betas.append(b_loo)
        # Standardized residual against LOO fit
        res_var = (sy[i] ** 2) + (b_loo ** 2) * (sx[i] ** 2)
        chi_i = ((by[i] - b_loo * bx[i]) ** 2) / res_var
        if stats.chi2.sf(chi_i, 1) < 0.05 / n:
            outliers.append(i)

    res = {
        "n_snps": n,
        "ivw_beta": b_ivw, "ivw_se": se_ivw, "ivw_p": p_ivw,
        "ivw_or": np.exp(b_ivw),
        "ivw_or_l95": np.exp(b_ivw - 1.96 * se_ivw),
        "ivw_or_u95": np.exp(b_ivw + 1.96 * se_ivw),
        "wm_beta": b_wm, "wm_se": se_wm, "wm_p": p_wm, "wm_or": np.exp(b_wm),
        "egger_beta": b_egger, "egger_se": se_egger, "egger_p": p_egger,
        "egger_intercept": int_egger, "egger_intercept_p": p_int,
        "cochran_Q": Q, "cochran_Q_p": Q_p,
        "n_outliers": len(outliers),
        "loo_min_beta": np.min(loo_betas), "loo_max_beta": np.max(loo_betas),
        "loo_betas": loo_betas,
        "outlier_idx": outliers,
    }
    if outliers and (n - len(outliers)) >= 3:
        keep = np.ones(n, dtype=bool)
        keep[outliers] = False
        b_clean = np.sum(w[keep] * bx[keep] * by[keep]) / np.sum(w[keep] * (bx[keep] ** 2))
        se_fe_c = np.sqrt(1.0 / np.sum(w[keep] * (bx[keep] ** 2)))
        Q_c = np.sum(w[keep] * ((by[keep] - b_clean * bx[keep]) ** 2))
        se_c = se_fe_c * np.sqrt(max(1.0, Q_c / max(keep.sum() - 1, 1)))
        res["ivw_outlier_pruned_beta"] = b_clean
        res["ivw_outlier_pruned_se"] = se_c
        res["ivw_outlier_pruned_p"] = 2 * stats.norm.sf(abs(b_clean / se_c))
        res["ivw_outlier_pruned_or"] = np.exp(b_clean)
    return res


def run_part1():
    # === 1. Disease-to-Disease MR: RA (GCST90132223) -> Knee OA (GCST90566800) ===
    print("=== 1. Disease-Level Two-Sample MR: RA -> KOA ===")
    df_rk = pd.read_csv(os.path.join(GWAS_DIR, "ra_to_koa_snps.tsv.gz"), sep="\t")
    for col in ["ra_beta", "ra_se", "ra_p", "ra_eaf", "koa_or", "koa_ci_l", "koa_ci_u", "koa_p", "koa_eaf"]:
        df_rk[col] = pd.to_numeric(df_rk[col], errors="coerce")
    df_rk["koa_beta"] = np.log(df_rk["koa_or"])
    df_rk["koa_se"] = (np.log(df_rk["koa_ci_u"]) - np.log(df_rk["koa_ci_l"])) / (2.0 * 1.959964)
    df_rk["F_stat"] = (df_rk["ra_beta"] / df_rk["ra_se"]) ** 2
    df_rk = df_rk.dropna(subset=["ra_beta", "ra_se", "koa_beta", "koa_se"])
    df_rk = df_rk[df_rk["F_stat"] > 10.0]

    non_mhc = df_rk[~((df_rk["chr"].astype(str) == "6") & (df_rk["pos"].between(25000000, 35000000)))]
    clumped = clump_by_distance(non_mhc, kb=10000)

    idx_h, by_h, sy_h = harmonize_snps(
        clumped["ra_beta"].values, clumped["ra_se"].values, clumped["ra_ea"].values, clumped["ra_oa"].values, clumped["ra_eaf"].values,
        clumped["koa_beta"].values, clumped["koa_se"].values, clumped["koa_ea"].values, clumped["koa_oa"].values, clumped["koa_eaf"].values,
    )
    clumped_h = clumped.iloc[idx_h].copy()
    clumped_h["koa_beta_h"] = by_h
    clumped_h["koa_se_h"] = sy_h
    clumped_h.to_csv(os.path.join(OUT_DIR, "ra_to_koa_harmonized_ivs.csv"), index=False)

    res_rk = mr_suite(clumped_h["ra_beta"].values, clumped_h["ra_se"].values, by_h, sy_h)
    print(f"RA -> KOA (non-MHC, clumped 10Mb, N={res_rk['n_snps']} IVs, mean F={clumped_h['F_stat'].mean():.1f}):")
    for k, v in res_rk.items():
        if k not in ("loo_betas", "outlier_idx"):
            print(f"  {k}: {v}")
    if res_rk.get("outlier_idx"):
        print("  Outlier SNPs:", clumped_h.iloc[res_rk["outlier_idx"]][["rsid", "mapped_genes", "ra_beta", "koa_beta_h"]].to_dict("records"))

    pd.DataFrame([{k: v for k, v in res_rk.items() if k not in ("loo_betas", "outlier_idx")}]).to_csv(
        os.path.join(OUT_DIR, "ra_to_koa_mr_results.csv"), index=False
    )

    # === 2. SuSiE Fine-Mapped cis-eQTL -> KOA & RA MR ===
    print("\n=== 2. SuSiE Fine-Mapped cis-eQTL -> KOA & RA MR ===")
    gene_meta = json.load(open(os.path.join(GWAS_DIR, "candidate_genes_grch38.json")))
    ens_to_sym = {v["id"]: k for k, v in gene_meta.items()}

    cs_files = sorted(glob.glob(os.path.join(GWAS_DIR, "*_cs.tsv.gz")))
    cs_mr_rows = []
    for cf in cs_files:
        tissue_label = "_".join(os.path.basename(cf).replace("_cs.tsv.gz", "").split("_")[1:])
        cs_df = pd.read_csv(cf, sep="\t")
        cs_df = cs_df[cs_df["gene_id"].isin(ens_to_sym)].copy()
        if cs_df.empty:
            continue
        cs_df["symbol"] = cs_df["gene_id"].map(ens_to_sym)
        leads = cs_df.sort_values(["pip", "pvalue"], ascending=[False, True]).groupby(["symbol", "cs_id"], as_index=False).first()

        for sym, grp in leads.groupby("symbol"):
            for outcome_nm in ["KOA", "RA"]:
                gwas_path = os.path.join(LOCI_DIR, f"{sym}_{outcome_nm}.tsv.gz")
                if not os.path.exists(gwas_path):
                    continue
                gdf = pd.read_csv(gwas_path, sep="\t")
                if gdf.empty:
                    continue
                merged_ivs = []
                for _, iv in grp.iterrows():
                    parts = str(iv["variant"]).split("_")
                    if len(parts) < 4:
                        continue
                    pos_iv = int(parts[1])
                    oa_iv, ea_iv = parts[2].upper(), parts[3].upper()
                    hit = gdf[gdf["base_pair_location"].astype(str) == str(pos_iv)]
                    if hit.empty and pd.notna(iv.get("rsid")):
                        hit = gdf[gdf["rsid"].astype(str) == str(iv["rsid"])] if "rsid" in gdf.columns else gdf[gdf["variant_id"].astype(str) == str(iv["rsid"])]
                    if hit.empty:
                        continue
                    h0 = hit.iloc[0]
                    if outcome_nm == "KOA":
                        by_v = np.log(float(h0["odds_ratio"]))
                        sy_v = (np.log(float(h0["ci_upper"])) - np.log(float(h0["ci_lower"]))) / (2.0 * 1.959964)
                    else:
                        by_v = float(h0["beta"])
                        sy_v = float(h0["standard_error"])
                    merged_ivs.append({
                        "rsid": iv["rsid"], "pip": iv["pip"], "cs_id": iv["cs_id"],
                        "bx": float(iv["beta"]), "sx": float(iv["se"]), "px": float(iv["pvalue"]),
                        "eax": ea_iv, "oax": oa_iv,
                        "by": by_v, "sy": sy_v, "py": float(h0["p_value"]),
                        "eay": str(h0["effect_allele"]).upper(), "oay": str(h0["other_allele"]).upper(),
                        "eaf_y": float(h0["effect_allele_frequency"]) if pd.notna(h0["effect_allele_frequency"]) else np.nan,
                    })
                if not merged_ivs:
                    continue
                mdf = pd.DataFrame(merged_ivs)
                # Exclude palindromic SNPs without eQTL af in credible set export (pass NaN instead of hardcoded 0.25)
                ih, byh, syh = harmonize_snps(
                    mdf["bx"].values, mdf["sx"].values, mdf["eax"].values, mdf["oax"].values, np.full(len(mdf), np.nan),
                    mdf["by"].values, mdf["sy"].values, mdf["eay"].values, mdf["oay"].values, mdf["eaf_y"].values,
                )
                if len(ih) == 0:
                    continue
                mdf_h = mdf.iloc[ih]
                if len(mdf_h) == 1:
                    b_mr = byh[0] / mdf_h["bx"].values[0]
                    se_mr = abs(syh[0] / mdf_h["bx"].values[0])
                    p_mr = 2 * stats.norm.sf(abs(b_mr / se_mr))
                    meth = "Wald_ratio"
                else:
                    r_m = mr_suite(mdf_h["bx"].values, mdf_h["sx"].values, byh, syh)
                    b_mr, se_mr, p_mr = r_m["ivw_beta"], r_m["ivw_se"], r_m["ivw_p"]
                    meth = "IVW"
                cs_mr_rows.append({
                    "Gene": sym, "eQTL_Tissue": tissue_label, "Outcome": outcome_nm,
                    "N_CS_IVs": len(mdf_h), "Method": meth,
                    "Lead_SNP": ";".join(mdf_h["rsid"].astype(str)),
                    "Max_PIP": mdf_h["pip"].max(),
                    "eQTL_MinP": mdf_h["px"].min(),
                    "GWAS_MinP": mdf_h["py"].min(),
                    "F_stat": np.mean((mdf_h["bx"] / mdf_h["sx"]) ** 2),
                    "MR_Beta": b_mr, "MR_SE": se_mr, "MR_OR": np.exp(b_mr), "MR_P": p_mr,
                })

    cs_mr_df = pd.DataFrame(cs_mr_rows).sort_values("MR_P")
    cs_mr_df.to_csv(os.path.join(OUT_DIR, "susie_cs_eqtl_mr_results.csv"), index=False)
    print(cs_mr_df[["Gene", "eQTL_Tissue", "Outcome", "N_CS_IVs", "Lead_SNP", "Max_PIP", "MR_OR", "MR_P"]].head(25).round(4).to_string(index=False))


if __name__ == "__main__":
    run_part1()
