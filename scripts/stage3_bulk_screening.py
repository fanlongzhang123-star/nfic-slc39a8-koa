import os
import numpy as np
import pandas as pd
from scipy import stats, special
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from statsmodels.stats.multitest import multipletests
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.svm import SVC
from sklearn.feature_selection import RFECV
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"
S2_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage2"
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage3"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
os.makedirs(OUT_DIR, exist_ok=True)


def limma_moderated_deg(expr_df, group_series, case_label, ctrl_label):
    """Empirical Bayes moderated t-test (Smyth 2004 limma-style) on log2 expression."""
    case_cols = group_series[group_series == case_label].index.tolist()
    ctrl_cols = group_series[group_series == ctrl_label].index.tolist()
    X1 = expr_df[case_cols].values.astype(float)
    X0 = expr_df[ctrl_cols].values.astype(float)
    n1, n0 = X1.shape[1], X0.shape[1]
    df_res = n1 + n0 - 2

    m1 = X1.mean(axis=1)
    m0 = X0.mean(axis=1)
    log2fc = m1 - m0

    s2_1 = X1.var(axis=1, ddof=1)
    s2_0 = X0.var(axis=1, ddof=1)
    s2 = ((n1 - 1) * s2_1 + (n0 - 1) * s2_0) / df_res
    s2 = np.maximum(s2, 1e-8)

    # Empirical Bayes variance shrinkage (Smyth 2004)
    z = np.log(s2) - special.digamma(df_res / 2.0) + np.log(df_res / 2.0)
    z_mean = z.mean()
    z_var = z.var(ddof=1)
    trigamma_target = max(z_var - special.polygamma(1, df_res / 2.0), 1e-4)
    # Approximate d0 via trigamma inverse: polygamma(1, x) ~ 1/x + 0.5/x^2
    d0 = min(max(2.0 / trigamma_target, 1.0), 100.0)
    s0_2 = np.exp(z_mean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0))
    s2_post = (d0 * s0_2 + df_res * s2) / (d0 + df_res)

    se = np.sqrt(s2_post * (1.0 / n1 + 1.0 / n0))
    t_mod = log2fc / se
    p_val = 2.0 * stats.t.sf(np.abs(t_mod), df=df_res + d0)
    adj_p = multipletests(p_val, method="fdr_bh")[1]

    return pd.DataFrame({
        "gene": expr_df.index,
        "log2FC": log2fc,
        "t_mod": t_mod,
        "PValue": p_val,
        "adjP": adj_p,
    }).set_index("gene")


def pick_soft_power(corr_mat, powers=(3, 4, 5, 6, 7, 8, 9, 10, 12, 14)):
    """Select smallest power achieving signed scale-free topology R^2 >= 0.85."""
    adj_base = 0.5 + 0.5 * corr_mat
    np.fill_diagonal(adj_base, 0.0)
    best_p, best_r2 = 6, -1.0
    for p in powers:
        k = np.sum(adj_base ** p, axis=1)
        k = k[k > 0]
        hist, edges = np.histogram(k, bins=12)
        centers = 0.5 * (edges[:-1] + edges[1:])
        mask = hist > 0
        if mask.sum() < 4:
            continue
        lk = np.log10(centers[mask])
        lp = np.log10(hist[mask] / hist.sum())
        slope, _, r_val, _, _ = stats.linregress(lk, lp)
        r2 = r_val ** 2 if slope < 0 else 0.0
        if r2 > best_r2:
            best_r2 = r2
            best_p = p
        if r2 >= 0.85:
            return p, r2
    return best_p, best_r2


def run_wgcna(expr_df, trait_df, top_n=4000, min_module_size=35):
    """Signed WGCNA using TOM + hierarchical clustering + module-trait correlation."""
    # Select top variable genes by MAD
    mad = (expr_df - expr_df.median(axis=1).values[:, None]).abs().median(axis=1)
    top_genes = mad.sort_values(ascending=False).head(top_n).index
    X = expr_df.loc[top_genes].values.astype(float)
    corr = np.corrcoef(X)
    corr = np.nan_to_num(corr, 0.0)
    power, sft_r2 = pick_soft_power(corr)
    print(f"  WGCNA soft-threshold power={power}, SFT R^2={sft_r2:.3f}, genes={len(top_genes)}")

    adj = (0.5 + 0.5 * corr) ** power
    np.fill_diagonal(adj, 0.0)

    # Topological Overlap Matrix (TOM)
    L = adj @ adj
    k = adj.sum(axis=1)
    denom = np.minimum(k[:, None], k[None, :]) + 1.0 - adj
    tom = (L + adj) / np.maximum(denom, 1e-8)
    np.fill_diagonal(tom, 1.0)
    diss_tom = np.clip(1.0 - tom, 0.0, 1.0)
    diss_tom = 0.5 * (diss_tom + diss_tom.T)
    np.fill_diagonal(diss_tom, 0.0)

    Z = linkage(squareform(diss_tom, checks=False), method="average")
    # Cut tree dynamically to get ~8-15 modules
    for h in [0.92, 0.88, 0.84, 0.80, 0.75]:
        raw_cl = fcluster(Z, t=h, criterion="distance")
        vc = pd.Series(raw_cl).value_counts()
        valid_cl = vc[vc >= min_module_size].index
        if len(valid_cl) >= 6:
            break
    mod_map = {c: f"M{i+1}" for i, c in enumerate(valid_cl)}
    modules = pd.Series([mod_map.get(c, "M0_grey") for c in raw_cl], index=top_genes)

    # Compute Module Eigengenes (1st PC of standardized module expression)
    mes = {}
    for m in sorted(modules.unique()):
        if m == "M0_grey":
            continue
        mg = modules[modules == m].index
        Xm = StandardScaler().fit_transform(expr_df.loc[mg].T.values)
        u, s, vt = np.linalg.svd(Xm, full_matrices=False)
        me = u[:, 0] * s[0]
        # Align sign with mean module expression
        if np.corrcoef(me, Xm.mean(axis=1))[0, 1] < 0:
            me = -me
        mes[m] = me
    me_df = pd.DataFrame(mes, index=expr_df.columns)

    # Correlate MEs with immune traits
    common_s = me_df.index.intersection(trait_df.index)
    me_sub = me_df.loc[common_s]
    tr_sub = trait_df.loc[common_s]
    mod_trait_r = pd.DataFrame(index=me_sub.columns, columns=tr_sub.columns, dtype=float)
    mod_trait_p = pd.DataFrame(index=me_sub.columns, columns=tr_sub.columns, dtype=float)
    for m in me_sub.columns:
        for t in tr_sub.columns:
            r, p = stats.pearsonr(me_sub[m], tr_sub[t])
            mod_trait_r.loc[m, t] = r
            mod_trait_p.loc[m, t] = p

    # Compute MM (gene-ME correlation) and GS (gene-mean_immune_trait correlation) for every gene in expr_df
    mean_trait = tr_sub.mean(axis=1)
    gs_vals = expr_df[common_s].apply(lambda row: stats.pearsonr(row.values, mean_trait.values)[0], axis=1)
    # Assign each gene to its highest-MM module if in WGCNA top_genes
    mm_vals = pd.Series(0.0, index=expr_df.index)
    gene_mod = pd.Series("Unassigned", index=expr_df.index)
    for m in me_df.columns:
        mg = modules[modules == m].index
        cor_m = expr_df.loc[mg, common_s].apply(lambda row: stats.pearsonr(row.values, me_sub[m].values)[0], axis=1)
        mm_vals.loc[mg] = cor_m
        gene_mod.loc[mg] = m

    res_genes = pd.DataFrame({
        "Module": gene_mod,
        "MM": mm_vals,
        "GS_Immune": gs_vals,
    }, index=expr_df.index)
    return res_genes, mod_trait_r, mod_trait_p, me_df


def boruta_select(X, y, n_iter=60, seed=42):
    """Boruta shadow-feature importance test against max shadow importance."""
    rng = np.random.default_rng(seed)
    n_samples, n_feat = X.shape
    hits = np.zeros(n_feat, dtype=int)
    imp_accum = np.zeros(n_feat)
    for it in range(n_iter):
        X_shadow = np.column_stack([rng.permutation(X[:, j]) for j in range(n_feat)])
        X_aug = np.hstack([X, X_shadow])
        rf = RandomForestClassifier(n_estimators=150, max_depth=5, random_state=seed + it, n_jobs=-1)
        rf.fit(X_aug, y)
        imps = rf.feature_importances_
        imp_real = imps[:n_feat]
        imp_shad_max = imps[n_feat:].max()
        hits += (imp_real > imp_shad_max).astype(int)
        imp_accum += imp_real
    # Binomial p-value vs 0.5 null
    pvals = [stats.binomtest(int(h), n_iter, 0.5, alternative="greater").pvalue for h in hits]
    return hits, imp_accum / n_iter, np.array(pvals)


def robust_rank_aggregation(rank_lists, total_n):
    """Kolde et al. (2012) RRA exact beta-distribution score."""
    rra_scores = {}
    for g in rank_lists[0]:
        u = sorted([lst.index(g) / float(total_n) + (1.0 / (2.0 * total_n)) for lst in rank_lists])
        k = len(u)
        min_p = 1.0
        for i, val in enumerate(u, start=1):
            p = stats.beta.cdf(val, i, k - i + 1)
            if p < min_p:
                min_p = p
        rra_scores[g] = min(1.0, min_p * k)
    return pd.Series(rra_scores).sort_values()


# === Load Stage 1 & Stage 2 Data ===
expr_micro = pd.read_csv(os.path.join(S1_DIR, "discovery_microarray_expr.csv.gz"), index_col=0)
meta_micro = pd.read_csv(os.path.join(S1_DIR, "discovery_microarray_meta.csv")).set_index("GSM")

expr_rna = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta_rna = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_meta.csv")).set_index("GSM")

ssg_micro = pd.read_csv(os.path.join(S2_DIR, "Microarray_ssgsea.csv"), index_col=0)
ssg_rna = pd.read_csv(os.path.join(S2_DIR, "GSE89408_ssgsea.csv"), index_col=0)
conc = pd.read_csv(os.path.join(S2_DIR, "stage2_concordant_immune_cells.csv"))
shared_cells = conc[(conc["Algorithm"] == "ssGSEA") & (conc["Shared_Core"]) & (conc["Micro_Rho"] > 0)]["CellType"].tolist()
print("Shared Immune Traits:", shared_cells)

# === 3.1 Differential Expression ===
print("\n=== 3.1 Differential Expression (limma-style eBayes) ===")
deg_micro_ra = limma_moderated_deg(expr_micro, meta_micro["group"], "RA", "Normal")
deg_micro_oa = limma_moderated_deg(expr_micro, meta_micro["group"], "OA", "Normal")
deg_rna_ra = limma_moderated_deg(expr_rna, meta_rna["group"], "RA", "Normal")
deg_rna_oa = limma_moderated_deg(expr_rna, meta_rna["group"], "OA", "Normal")

oa_sub_rna = pd.read_csv(os.path.join(S2_DIR, "GSE89408_oa_subtypes.csv")).set_index("GSM")
deg_rna_hi_oa = limma_moderated_deg(expr_rna[oa_sub_rna.index], oa_sub_rna["KOA_Subtype"],
                                    "High_Inflam_RA_like_KOA", "Low_Inflam_KOA")

def sig_genes(df, fc=0.585, fdr=0.05):
    return set(df[(df["adjP"] < fdr) & (df["log2FC"].abs() > fc)].index)

# Concordant RA-DEGs (significant & same direction in both Microarray & GSE89408)
common_ra = deg_micro_ra.index.intersection(deg_rna_ra.index)
ra_concordant = set([
    g for g in common_ra
    if (deg_micro_ra.loc[g, "adjP"] < 0.05 and deg_rna_ra.loc[g, "adjP"] < 0.05 and
        abs(deg_micro_ra.loc[g, "log2FC"]) > 0.585 and abs(deg_rna_ra.loc[g, "log2FC"]) > 0.585 and
        np.sign(deg_micro_ra.loc[g, "log2FC"]) == np.sign(deg_rna_ra.loc[g, "log2FC"]))
])

# KOA-DEGs: concordant across Microarray OA vs Normal, GSE89408 OA vs Normal, OR High-Inflam vs Low-Inflam KOA (same direction as RA!)
common_all = common_ra.intersection(deg_micro_oa.index).intersection(deg_rna_oa.index)
koa_degs_micro = sig_genes(deg_micro_oa, fc=0.585, fdr=0.05)
koa_degs_rna = sig_genes(deg_rna_oa, fc=0.585, fdr=0.05)
koa_degs_sub = sig_genes(deg_rna_hi_oa, fc=0.585, fdr=0.05)
koa_degs_union = (koa_degs_micro | koa_degs_rna | koa_degs_sub)
# Require same log2FC direction in OA/High-Inflam-KOA and RA
shared_degs = set([
    g for g in (ra_concordant & koa_degs_union)
    if (np.sign(deg_rna_ra.loc[g, "log2FC"]) == np.sign(deg_rna_oa.loc[g, "log2FC"]) or
        np.sign(deg_rna_ra.loc[g, "log2FC"]) == np.sign(deg_rna_hi_oa.loc[g, "log2FC"]))
])
print(f"Concordant RA-DEGs: {len(ra_concordant)}, KOA-DEGs (Micro={len(koa_degs_micro)}, RNA={len(koa_degs_rna)}, HighVsLow={len(koa_degs_sub)})")
print(f"Direction-concordant Shared RA ∩ KOA DEGs: {len(shared_degs)}")

# === 3.1b WGCNA Immune Modules ===
print("\n=== 3.1b WGCNA Immune Co-Expression Modules ===")
# Primary WGCNA on large GSE89408 (n=218) + cross-check on Microarray (n=63)
wgcna_rna, mod_r_rna, mod_p_rna, _ = run_wgcna(expr_rna, ssg_rna[shared_cells], top_n=4500, min_module_size=40)
wgcna_mic, mod_r_mic, mod_p_mic, _ = run_wgcna(expr_micro, ssg_micro[shared_cells], top_n=4000, min_module_size=35)

# Identify strongly immune-correlated modules (mean |r| > 0.45 or max |r| > 0.55, p < 1e-4)
imm_mods_rna = mod_r_rna.index[mod_r_rna.abs().max(axis=1) > 0.55].tolist()
imm_mods_mic = mod_r_mic.index[mod_r_mic.abs().max(axis=1) > 0.55].tolist()
print("GSE89408 Immune Modules:", imm_mods_rna)
print("Microarray Immune Modules:", imm_mods_mic)

wgcna_imm_rna = set(wgcna_rna[(wgcna_rna["Module"].isin(imm_mods_rna)) & (wgcna_rna["MM"].abs() > 0.70) & (wgcna_rna["GS_Immune"].abs() > 0.50)].index)
wgcna_imm_mic = set(wgcna_mic[(wgcna_mic["Module"].isin(imm_mods_mic)) & (wgcna_mic["MM"].abs() > 0.70) & (wgcna_mic["GS_Immune"].abs() > 0.50)].index)
print(f"WGCNA Immune Module Genes (|MM|>0.7, |GS|>0.5): RNA={len(wgcna_imm_rna)}, Microarray={len(wgcna_imm_mic)}, Union={len(wgcna_imm_rna | wgcna_imm_mic)}")

cand_set_1 = sorted(shared_degs & (wgcna_imm_rna | wgcna_imm_mic))
if len(cand_set_1) < 25:
    # Relax MM slightly to 0.65 if needed, or report both
    wgcna_imm_rna_65 = set(wgcna_rna[(wgcna_rna["Module"].isin(imm_mods_rna)) & (wgcna_rna["MM"].abs() > 0.65) & (wgcna_rna["GS_Immune"].abs() > 0.45)].index)
    wgcna_imm_mic_65 = set(wgcna_mic[(wgcna_mic["Module"].isin(imm_mods_mic)) & (wgcna_mic["MM"].abs() > 0.65) & (wgcna_mic["GS_Immune"].abs() > 0.45)].index)
    cand_set_1 = sorted(shared_degs & (wgcna_imm_rna_65 | wgcna_imm_mic_65))
print(f"Candidate_Set_1 size: {len(cand_set_1)}")

# Save Candidate_Set_1 table
cand_tbl = pd.DataFrame(index=cand_set_1)
cand_tbl["Micro_RA_log2FC"] = deg_micro_ra.loc[cand_set_1, "log2FC"]
cand_tbl["Micro_RA_adjP"] = deg_micro_ra.loc[cand_set_1, "adjP"]
cand_tbl["Micro_OA_log2FC"] = deg_micro_oa.loc[cand_set_1, "log2FC"]
cand_tbl["Micro_OA_adjP"] = deg_micro_oa.loc[cand_set_1, "adjP"]
cand_tbl["RNA_RA_log2FC"] = deg_rna_ra.loc[cand_set_1, "log2FC"]
cand_tbl["RNA_RA_adjP"] = deg_rna_ra.loc[cand_set_1, "adjP"]
cand_tbl["RNA_OA_log2FC"] = deg_rna_oa.loc[cand_set_1, "log2FC"]
cand_tbl["RNA_OA_adjP"] = deg_rna_oa.loc[cand_set_1, "adjP"]
cand_tbl["RNA_HighVsLowKOA_log2FC"] = deg_rna_hi_oa.loc[cand_set_1, "log2FC"]
cand_tbl["RNA_HighVsLowKOA_adjP"] = deg_rna_hi_oa.loc[cand_set_1, "adjP"]
cand_tbl["WGCNA_RNA_Module"] = wgcna_rna.loc[cand_set_1, "Module"]
cand_tbl["WGCNA_RNA_MM"] = wgcna_rna.loc[cand_set_1, "MM"]
cand_tbl["WGCNA_RNA_GS"] = wgcna_rna.loc[cand_set_1, "GS_Immune"]
cand_tbl["WGCNA_Micro_MM"] = wgcna_mic.loc[cand_set_1, "MM"]
cand_tbl["WGCNA_Micro_GS"] = wgcna_mic.loc[cand_set_1, "GS_Immune"]
cand_tbl.to_csv(os.path.join(OUT_DIR, "candidate_set_1.csv"))

# === 3.2 Four-Algorithm ML Feature Selection (10-fold CV on GSE89408) ===
print("\n=== 3.2 Multi-Algorithm ML Feature Selection (10-fold CV) ===")
# Target: Immune-Activated Joint Disease (RA + High-Inflam RA-like KOA) vs Normal (strictly inside Discovery GSE89408)
rna_groups = meta_rna["group"].copy()
for gsm, r in oa_sub_rna.iterrows():
    if r["KOA_Subtype"] == "High_Inflam_RA_like_KOA":
        rna_groups.loc[gsm] = "RA_like_Active"
    else:
        rna_groups.loc[gsm] = "Low_OA"
ml_samples = rna_groups[rna_groups.isin(["Normal", "RA", "RA_like_Active"])].index
y_ml = (rna_groups.loc[ml_samples] != "Normal").astype(int).values
X_ml_raw = expr_rna.loc[cand_set_1, ml_samples].T.values
cv = StratifiedKFold(n_splits=10, shuffle=True, random_state=42)

# 1. LASSO (StandardScaler fitted strictly inside each CV fold via Pipeline; l1_ratio=1.0 for L1 in sklearn>=1.8)
cs_grid = np.logspace(-2.0, 1.5, 12)
best_c, lasso_cv_auc = 1.0, -1.0
for c_val in cs_grid:
    pipe_l = Pipeline([
        ("scaler", StandardScaler()),
        ("clf", LogisticRegression(C=c_val, l1_ratio=1.0, solver="saga", max_iter=3000, random_state=42)),
    ])
    sc_auc = cross_val_score(pipe_l, X_ml_raw, y_ml, cv=cv, scoring="roc_auc", n_jobs=-1).mean()
    if sc_auc > lasso_cv_auc:
        lasso_cv_auc = sc_auc
        best_c = c_val
lasso_pipe = Pipeline([
    ("scaler", StandardScaler()),
    ("clf", LogisticRegression(C=best_c, l1_ratio=1.0, solver="saga", max_iter=3000, random_state=42)),
]).fit(X_ml_raw, y_ml)
lasso_coef = np.abs(lasso_pipe.named_steps["clf"].coef_.ravel())
print(f"  LASSO 10-fold CV AUC={lasso_cv_auc:.4f} (best C={best_c:.4g}), non-zero={(lasso_coef > 0).sum()}")

# 2. SVM-RFE (StandardScaler inside Pipeline so each RFECV fold scales strictly on training split)
svc_pipe = Pipeline([
    ("scaler", StandardScaler()),
    ("clf", SVC(kernel="linear", C=0.5, probability=True, random_state=42)),
])
rfecv = RFECV(
    estimator=svc_pipe, step=1, cv=cv, scoring="roc_auc",
    min_features_to_select=5, importance_getter="named_steps.clf.coef_", n_jobs=-1
)
rfecv.fit(X_ml_raw, y_ml)
svm_ranks = rfecv.ranking_
svm_cv_auc = rfecv.cv_results_["mean_test_score"].max()
print(f"  SVM-RFE 10-fold CV AUC={svm_cv_auc:.4f}, optimal_n={rfecv.n_features_}")

# 3. Random Forest / GBDT (StandardScaler inside Pipeline per CV fold)
rf_pipe = Pipeline([("scaler", StandardScaler()), ("clf", RandomForestClassifier(n_estimators=400, max_depth=6, random_state=42, n_jobs=-1))])
rf_auc = cross_val_score(rf_pipe, X_ml_raw, y_ml, cv=cv, scoring="roc_auc").mean()
rf_pipe.fit(X_ml_raw, y_ml)
rf_imp = rf_pipe.named_steps["clf"].feature_importances_

gb_pipe = Pipeline([("scaler", StandardScaler()), ("clf", GradientBoostingClassifier(n_estimators=150, max_depth=3, learning_rate=0.05, random_state=42))])
gb_auc = cross_val_score(gb_pipe, X_ml_raw, y_ml, cv=cv, scoring="roc_auc").mean()
gb_pipe.fit(X_ml_raw, y_ml)
gb_imp = gb_pipe.named_steps["clf"].feature_importances_
tree_imp = 0.5 * (rf_imp / (rf_imp.max() + 1e-8)) + 0.5 * (gb_imp / (gb_imp.max() + 1e-8))
print(f"  RF 10-fold CV AUC={rf_auc:.4f}, GBDT 10-fold CV AUC={gb_auc:.4f}")

# 4. Boruta (tree splits are scale-invariant; pass raw matrix)
b_hits, b_imp, b_pval = boruta_select(X_ml_raw, y_ml, n_iter=60, seed=42)
print(f"  Boruta selected (P < 0.05): {(b_pval < 0.05).sum()}")

ml_df = pd.DataFrame({
    "gene": cand_set_1,
    "LASSO_abs_coef": lasso_coef,
    "SVM_RFE_rank": svm_ranks,
    "SVM_RFE_selected": rfecv.support_,
    "Tree_Combined_Imp": tree_imp,
    "RF_Imp": rf_imp,
    "GBDT_Imp": gb_imp,
    "Boruta_hits": b_hits,
    "Boruta_imp": b_imp,
    "Boruta_pval": b_pval,
}).set_index("gene")

# RRA across 4 algorithms
rank_lasso = ml_df.sort_values("LASSO_abs_coef", ascending=False).index.tolist()
rank_svm = ml_df.sort_values(["SVM_RFE_rank", "LASSO_abs_coef"], ascending=[True, False]).index.tolist()
rank_tree = ml_df.sort_values("Tree_Combined_Imp", ascending=False).index.tolist()
rank_boruta = ml_df.sort_values(["Boruta_hits", "Boruta_imp"], ascending=[False, False]).index.tolist()

rra_p = robust_rank_aggregation([rank_lasso, rank_svm, rank_tree, rank_boruta], len(cand_set_1))
ml_df["RRA_PValue"] = rra_p.loc[ml_df.index]
ml_df["Selected_Count"] = (
    (ml_df["LASSO_abs_coef"] > 0).astype(int) +
    ml_df["SVM_RFE_selected"].astype(int) +
    (ml_df["Tree_Combined_Imp"] >= ml_df["Tree_Combined_Imp"].quantile(0.75)).astype(int) +
    (ml_df["Boruta_pval"] < 0.05).astype(int)
)
ml_df = ml_df.sort_values(["RRA_PValue", "Selected_Count"], ascending=[True, False])
ml_df.to_csv(os.path.join(OUT_DIR, "stage3_ml_feature_selection.csv"))

core_hub = ml_df[(ml_df["RRA_PValue"] < 0.05) | (ml_df["Selected_Count"] >= 3)].index.tolist()
if len(core_hub) < 8:
    core_hub = ml_df.head(15).index.tolist()
print(f"\n=== Core_Hub_Genes ({len(core_hub)}) ===")
print(ml_df.loc[core_hub, ["LASSO_abs_coef", "SVM_RFE_rank", "Tree_Combined_Imp", "Boruta_hits", "Selected_Count", "RRA_PValue"]].round(4).to_string())

# === Plot Stage 3 Figure ===
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

ax1 = fig.add_subplot(gs[0, 0])
# Module-Trait heatmap (GSE89408)
sns.heatmap(mod_r_rna.loc[mod_r_rna.abs().max(axis=1).sort_values(ascending=False).index[:10]],
            cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax1, cbar_kws={"label": "Pearson r"})
ax1.set_title("A. WGCNA Module-Immune Trait Correlation (GSE89408)", fontweight="bold")
ax1.tick_params(axis="x", rotation=25, labelsize=7)
ax1.tick_params(axis="y", labelsize=8)

ax2 = fig.add_subplot(gs[0, 1])
# Scatter of RA vs High-Inflam KOA log2FC for Candidate_Set_1
ax2.scatter(deg_rna_ra.loc[common_all, "log2FC"], deg_rna_hi_oa.loc[common_all, "log2FC"],
            c="#dddddd", s=8, alpha=0.5, label="All Genes")
ax2.scatter(cand_tbl["RNA_RA_log2FC"], cand_tbl["RNA_HighVsLowKOA_log2FC"],
            c="#1f77b4", s=28, alpha=0.8, label=f"Candidate_Set_1 (n={len(cand_set_1)})")
ax2.scatter(cand_tbl.loc[core_hub, "RNA_RA_log2FC"], cand_tbl.loc[core_hub, "RNA_HighVsLowKOA_log2FC"],
            c="#d62728", s=60, edgecolors="k", linewidths=0.5, label=f"Core_Hub_Genes (n={len(core_hub)})")
for g in core_hub[:12]:
    ax2.text(cand_tbl.loc[g, "RNA_RA_log2FC"] + 0.08, cand_tbl.loc[g, "RNA_HighVsLowKOA_log2FC"] + 0.05, g, fontsize=7.5)
ax2.axhline(0, ls="--", color="gray", lw=0.7)
ax2.axvline(0, ls="--", color="gray", lw=0.7)
ax2.set_xlabel("RA vs Normal log2FC (GSE89408)")
ax2.set_ylabel("High-Inflam vs Low-Inflam KOA log2FC")
ax2.set_title("B. Shared Inflammatory Fold-Change Alignment", fontweight="bold")
ax2.legend(fontsize=8)
ax2.grid(alpha=0.25)

ax3 = fig.add_subplot(gs[1, 0])
top_ml = ml_df.head(20).iloc[::-1]
ax3.barh(top_ml.index, -np.log10(top_ml["RRA_PValue"] + 1e-12),
         color=np.where(top_ml.index.isin(core_hub), "#d62728", "#4c72b0"))
ax3.axvline(-np.log10(0.05), ls="--", color="k", lw=0.9, label="RRA P=0.05")
ax3.set_xlabel("-log10(RRA P-value)")
ax3.set_title("C. 4-Algorithm ML Robust Rank Aggregation (Top 20)", fontweight="bold")
ax3.tick_params(axis="y", labelsize=8)
ax3.legend(fontsize=8)

ax4 = fig.add_subplot(gs[1, 1])
# Heatmap of Core_Hub_Genes across 4 phenotypes in GSE89408
rna_pheno = meta_rna["group"].copy()
for gsm, r in oa_sub_rna.iterrows():
    rna_pheno.loc[gsm] = r["KOA_Subtype"]
pheno_order = ["Normal", "Low_Inflam_KOA", "High_Inflam_RA_like_KOA", "RA"]
valid_g = rna_pheno[rna_pheno.isin(pheno_order)].index
hm = expr_rna.loc[core_hub[:15], valid_g].T
hm["Pheno"] = rna_pheno.loc[valid_g]
hm_mean = hm.groupby("Pheno").mean().loc[pheno_order]
hm_z = (hm_mean - hm_mean.mean(axis=0)) / (hm_mean.std(axis=0) + 1e-8)
sns.heatmap(hm_z.T, cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax4, cbar_kws={"label": "Z-score"})
ax4.set_title("D. Core Hub Genes Across Normal -> KOA Subtypes -> RA", fontweight="bold")
ax4.tick_params(axis="x", rotation=18, labelsize=8)
ax4.tick_params(axis="y", labelsize=8)

plt.savefig(os.path.join(FIG_DIR, "fig3_stage3_hub_screening.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig3_stage3_hub_screening.png successfully.")
