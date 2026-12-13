
"""Stage 21: Recompute shared-immune coupling in the external GPL570 validation series.

Motivation: the v17 text reported an external-series replication with statistics that could not be
regenerated from the deposited matrices (P = 0.0407 is only compatible with n = 17, not the n = 10
KOA subset it was attributed to). This script recomputes every number reported in Section 3.5 and
writes per-sample and per-test intermediate tables that back the manuscript sentence.

Design (identical to stage2 for the discovery cohorts):
  - ssGSEA over the same 11 Shared_Core immune features, same LM22-derived gene sets,
    same gseapy settings (rank normalisation, min_size 5, max_size 500).
  - Each feature is z-scored within cohort; the shared immune score is the mean of the 11 z-scores.
  - NFIC / SLC39A8 are likewise z-scored within cohort so the two GPL570 cohorts can be pooled.
  - Pearson (primary, matching the discovery-cohort convention) and Spearman (sensitivity).

Outputs
  results/stage5/external_immune_coupling_per_sample.csv
  results/stage5/external_immune_coupling_tests.csv
  results/stage5/external_immune_coupling_summary.json
"""
import json
import os
import numpy as np
import pandas as pd
import gseapy as gp
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
REF = os.path.join(ROOT, "data", "references")
OUT = os.path.join(RES, "stage5")
os.makedirs(OUT, exist_ok=True)


def build_gene_sets():
    lm22 = pd.read_csv(os.path.join(REF, "LM22.txt"), sep="\t", index_col=0)
    med = lm22.median(axis=1) + 1e-6
    ratio = lm22.div(med, axis=0)
    sets = {col: ratio[col].sort_values(ascending=False).head(30).index.tolist() for col in lm22.columns}
    sets["Th1_signature"] = ["TBX21", "IFNG", "STAT4", "IL12RB2", "CXCR3", "CCR5", "TNF", "LTA"]
    sets["Th17_signature"] = ["RORC", "IL17A", "IL17F", "IL23R", "CCR6", "STAT3", "BATF", "IL21"]
    sets["Inflammatory_FLS_THY1"] = ["THY1", "PDPN", "FAP", "MMP3", "MMP13", "IL6", "CCL2", "CXCL12", "POSTN", "COL1A1"]
    return sets


def run_ssgsea(expr_log2, gene_sets):
    ss = gp.ssgsea(data=expr_log2, gene_sets=gene_sets, outdir=None, sample_norm_method="rank",
                   min_size=5, max_size=500, threads=4, no_plot=True, verbose=False)
    res = ss.res2d.pivot(index="Name", columns="Term", values="NES")
    return res.loc[expr_log2.columns].astype(float)


def load_cohort(tag, expr_file, meta_file):
    expr = pd.read_csv(os.path.join(RES, "stage1", expr_file), index_col=0)
    meta = pd.read_csv(os.path.join(RES, "stage1", meta_file))
    gm = dict(zip(meta["GSM"], meta["group"]))
    cols = [c for c in expr.columns if c in gm]
    expr = expr[cols]
    if float(np.nanmax(expr.values)) > 50:
        expr = np.log2(expr.clip(lower=1))
    return expr, pd.Series({c: gm[c] for c in cols}, name="group"), tag


shared = pd.read_csv(os.path.join(RES, "stage2", "stage2_concordant_immune_cells.csv"))
shared = shared[(shared["Shared_Core"]) & (shared["Micro_Rho"] > 0) & (shared["Algorithm"] == "ssGSEA")]
features = shared["CellType"].tolist()
print("shared ssGSEA features:", len(features), features)

sets = build_gene_sets()
cohorts = [load_cohort("GSE77298", "val_ra_gse77298_expr.csv.gz", "val_ra_gse77298_meta.csv"),
           load_cohort("GSE82107", "val_oa_gse82107_expr.csv.gz", "val_oa_gse82107_meta.csv")]

frames = []
for expr, groups, tag in cohorts:
    ssg = run_ssgsea(expr, sets)
    z = (ssg[features] - ssg[features].mean()) / (ssg[features].std(ddof=1) + 1e-12)
    score = z.mean(axis=1)
    genes = {}
    for g in ("NFIC", "SLC39A8"):
        x = expr.loc[g].astype(float)
        genes[g] = (x - x.mean()) / (x.std(ddof=1) + 1e-12)
    frames.append(pd.DataFrame({"cohort": tag, "sample": score.index, "group": groups.loc[score.index].values,
                                "shared_immune_z": score.values, "NFIC_z": genes["NFIC"].values,
                                "SLC39A8_z": genes["SLC39A8"].values}))
per = pd.concat(frames, ignore_index=True)
per.to_csv(os.path.join(OUT, "external_immune_coupling_per_sample.csv"), index=False)

rows = []
def add(label, subset, x, y):
    p = stats.pearsonr(subset[x], subset[y])
    s = stats.spearmanr(subset[x], subset[y])
    rows.append({"analysis": label, "n": int(len(subset)), "pearson_r": round(p[0], 4), "pearson_P": float(f"{p[1]:.3e}"),
                 "spearman_rho": round(s[0], 4), "spearman_P": float(f"{s[1]:.3e}")})

add("NFIC vs shared immune z | GSE77298+GSE82107 (n=40)", per, "NFIC_z", "shared_immune_z")
add("SLC39A8 vs shared immune z | GSE77298+GSE82107 (n=40)", per, "SLC39A8_z", "shared_immune_z")
g82 = per[per["cohort"] == "GSE82107"]
add("NFIC vs shared immune z | GSE82107 all (n=17)", g82, "NFIC_z", "shared_immune_z")
add("SLC39A8 vs shared immune z | GSE82107 all (n=17)", g82, "SLC39A8_z", "shared_immune_z")
ko = g82[g82["group"] == "OA"]
add("NFIC vs shared immune z | GSE82107 OA only (n=10)", ko, "NFIC_z", "shared_immune_z")
add("SLC39A8 vs shared immune z | GSE82107 OA only (n=10)", ko, "SLC39A8_z", "shared_immune_z")

tests = pd.DataFrame(rows)

group_rows = []
for tag, sub in per.groupby("cohort"):
    for grp, s2 in sub.groupby("group"):
        group_rows.append({"cohort": tag, "group": grp, "n": int(len(s2)),
                           "shared_immune_z_mean": round(float(s2["shared_immune_z"].mean()), 4),
                           "NFIC_z_mean": round(float(s2["NFIC_z"].mean()), 4),
                           "SLC39A8_z_mean": round(float(s2["SLC39A8_z"].mean()), 4)})
summ = pd.DataFrame(group_rows)

# OA vs Normal within GSE82107
for gene in ("NFIC_z", "SLC39A8_z", "shared_immune_z"):
    a = ko[gene]; b = g82[g82["group"] == "Normal"][gene]
    t, pt = stats.ttest_ind(a, b, equal_var=False)
    tests.loc[len(tests)] = {"analysis": f"GSE82107 OA vs Normal | {gene}", "n": int(len(a) + len(b)),
                             "pearson_r": round(float(a.mean() - b.mean()), 4), "pearson_P": float(f"{pt:.3e}"),
                             "spearman_rho": np.nan, "spearman_P": np.nan}

tests.to_csv(os.path.join(OUT, "external_immune_coupling_tests.csv"), index=False)
summ.to_csv(os.path.join(OUT, "external_immune_coupling_group_means.csv"), index=False)
json.dump({"features": features, "n_total": int(len(per))},
          open(os.path.join(OUT, "external_immune_coupling_summary.json"), "w"), indent=1)

print(tests.to_string(index=False))
print(summ.to_string(index=False))
