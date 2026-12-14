"""Stage 30: Continuous shared-immune score across discovery and external cohorts.

Reproduces the 11-ssGSEA shared immune score under a single, explicit convention
(discovery: mean of the 11 ssGSEA NES, matching the manuscript; external: mean of within-cohort z-scored NES, matching stage21), and adds:
  - cohort-wise Pearson/Spearman correlations of NFIC and SLC39A8 with the score;
  - a random-effects Fisher-z meta-analysis of the four independent cohorts;
  - OA-only continuous-score correlations and the binary subtype split
    (showing how many GSE89408 vs discovery-microarray OA samples are High).
"""
import os, json
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "added_evidence")
S1 = os.path.join(RES, "stage1")
S2 = os.path.join(RES, "stage2")
S5 = os.path.join(RES, "stage5")
os.makedirs(OUT, exist_ok=True)

conc = pd.read_csv(os.path.join(S2, "stage2_concordant_immune_cells.csv"))
features = conc[(conc["Algorithm"] == "ssGSEA") & (conc["Shared_Core"]) & (conc["Micro_Rho"] > 0)]["CellType"].tolist()
assert len(features) == 11, features

def zscore_frame(df):
    return (df - df.mean()) / (df.std(ddof=1) + 1e-12)

def cohort_score(ssg, expr, meta, name):
    """Return per-sample score and correlations; z each feature within cohort."""
    score = ssg[features].mean(axis=1)  # manuscript Mean_Shared_Immune_Score convention
    df = pd.DataFrame({"cohort": name, "sample": ssg.index, "shared_immune_score": score.values})
    for g in ("NFIC", "SLC39A8"):
        x = expr.loc[g, ssg.index].astype(float)
        df[g] = x.values
    return df

rows = []
frames = []
# Discovery microarray (63, all samples)
ssg_m = pd.read_csv(os.path.join(S2, "Microarray_ssgsea.csv"), index_col=0)
expr_m = pd.read_csv(os.path.join(S1, "discovery_microarray_expr.csv.gz"), index_col=0)
meta_m = pd.read_csv(os.path.join(S1, "discovery_microarray_meta.csv")).set_index("GSM")
common = [c for c in ssg_m.index if c in meta_m.index]
ssg_m = ssg_m.loc[common]
dm = cohort_score(ssg_m, expr_m, meta_m, "GSE55235+GSE55457")
dm["group"] = meta_m.loc[dm["sample"], "group"].values
dm["platform"] = "GPL96"
frames.append(dm)

# Discovery RNA-seq (218, all samples)
ssg_r = pd.read_csv(os.path.join(S2, "GSE89408_ssgsea.csv"), index_col=0)
expr_r = pd.read_csv(os.path.join(S1, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta_r = pd.read_csv(os.path.join(S1, "discovery_gse89408_meta.csv")).set_index("GSM")
common = [c for c in ssg_r.index if c in meta_r.index]
ssg_r = ssg_r.loc[common]
dr = cohort_score(ssg_r, expr_r, meta_r, "GSE89408")
dr["group"] = meta_r.loc[dr["sample"], "group"].values
dr["platform"] = "Illumina"
frames.append(dr)

# External RA + KOA cohorts (per cohort; sample-level z already published)
per = pd.read_csv(os.path.join(S5, "external_immune_coupling_per_sample.csv"))
for cohort, sub in per.groupby("cohort"):
    f = sub[["cohort", "sample", "group"]].copy()
    f["shared_immune_score"] = sub["shared_immune_z"].values
    f["NFIC"] = sub["NFIC_z"].values
    f["SLC39A8"] = sub["SLC39A8_z"].values
    f["platform"] = "GPL570"
    frames.append(f)

per_all = pd.concat(frames, ignore_index=True)
per_all.to_csv(os.path.join(OUT, "continuous_immune_score_per_sample.csv"), index=False)

for (cohort, group_label), sub in per_all.groupby(["cohort", "group"], dropna=False):
    if len(sub) < 5:
        continue
    for g in ("NFIC", "SLC39A8"):
        r, p = stats.pearsonr(sub["shared_immune_score"], sub[g])
        rho, p_s = stats.spearmanr(sub["shared_immune_score"], sub[g])
        rows.append({"cohort": cohort, "subset": group_label, "n": len(sub), "gene": g,
                     "pearson_r": r, "pearson_P": p, "spearman_rho": rho, "spearman_P": p_s})

# Whole-cohort correlations (including all disease groups)
for cohort, sub in per_all.groupby("cohort"):
    for g in ("NFIC", "SLC39A8"):
        r, p = stats.pearsonr(sub["shared_immune_score"], sub[g])
        rho, p_s = stats.spearmanr(sub["shared_immune_score"], sub[g])
        rows.append({"cohort": cohort, "subset": "all", "n": len(sub), "gene": g,
                     "pearson_r": r, "pearson_P": p, "spearman_rho": rho, "spearman_P": p_s})

# OA-only correlations in the two discovery cohorts
for cname, ssg, expr, meta, subdf in [
    ("GSE55235+GSE55457", ssg_m, expr_m, meta_m, "Microarray_oa_subtypes.csv"),
    ("GSE89408", ssg_r, expr_r, meta_r, "GSE89408_oa_subtypes.csv"),
]:
    subtype = pd.read_csv(os.path.join(S2, subdf)).set_index("GSM")
    score = ssg[features].mean(axis=1)  # manuscript convention
    idx = [i for i in subtype.index if i in score.index]
    for g in ("NFIC", "SLC39A8"):
        x = expr.loc[g, idx].astype(float)
        r, p = stats.pearsonr(score.loc[idx], x)
        rho, p_s = stats.spearmanr(score.loc[idx], x)
        rows.append({"cohort": cname, "subset": "OA_only", "n": len(idx), "gene": g,
                     "pearson_r": r, "pearson_P": p, "spearman_rho": rho, "spearman_P": p_s})
    # subtype counts and score by subtype
    sub_scores = pd.DataFrame({"score": score.loc[idx].values,
                               "NFIC": expr.loc["NFIC", idx].values,
                               "SLC39A8": expr.loc["SLC39A8", idx].values,
                               "subtype": subtype.loc[idx, "KOA_Subtype"].values}, index=idx)
    sub_scores.to_csv(os.path.join(OUT, f"subtype_continuous_score_{cname.replace('+','_')}.csv"))
    print(cname, "subtype counts:", sub_scores["subtype"].value_counts().to_dict())
    print(sub_scores.groupby("subtype")[["score", "NFIC", "SLC39A8"]].agg(["mean", "std", "count"]).round(3))

corr = pd.DataFrame(rows).sort_values(["gene", "cohort", "subset"])
corr.to_csv(os.path.join(OUT, "continuous_immune_score_correlations.csv"), index=False)

# Random-effects Fisher-z meta-analysis across independent cohorts
# Use whole-cohort correlations for GSE55235+GSE55457, GSE89408, GSE77298, GSE82107.
meta_rows = []
for gene in ("NFIC", "SLC39A8"):
    sub = corr[(corr["gene"] == gene) & (corr["subset"] == "all") & (corr["cohort"].isin(
        ["GSE55235+GSE55457", "GSE89408", "GSE77298", "GSE82107"]))].copy()
    if sub.empty:
        continue
    z = np.arctanh(np.clip(sub["pearson_r"].values, -0.999999, 0.999999))
    se = 1.0 / np.sqrt(sub["n"].values - 3)
    w = 1.0 / se**2
    # DerSimonian-Laird
    fixed = np.sum(w * z) / np.sum(w)
    Q = np.sum(w * (z - fixed)**2)
    k = len(sub)
    C = np.sum(w) - np.sum(w**2) / np.sum(w)
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    w2 = 1.0 / (se**2 + tau2)
    pooled = np.sum(w2 * z) / np.sum(w2)
    pooled_se = np.sqrt(1.0 / np.sum(w2))
    # z-test
    p = 2 * stats.norm.sf(abs(pooled / pooled_se))
    ci = (np.tanh(pooled - 1.96 * pooled_se), np.tanh(pooled + 1.96 * pooled_se))
    meta_rows.append({"gene": gene, "k": k, "pooled_r": np.tanh(pooled), "pooled_CI_low": ci[0],
                      "pooled_CI_high": ci[1], "P": p, "Q": Q, "I2": max(0.0, (Q - (k - 1)) / Q * 100) if Q > 0 else 0.0,
                      "tau2": tau2})
meta = pd.DataFrame(meta_rows)
meta.to_csv(os.path.join(OUT, "continuous_immune_score_meta.csv"), index=False)
print("\nMETA:\n", meta.to_string(index=False))
print("\nCORRELATIONS:\n", corr.round(4).to_string(index=False))

