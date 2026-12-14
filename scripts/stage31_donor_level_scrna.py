"""Stage 31: Donor-level single-cell sensitivity analysis.

The manuscript's single-cell RA-vs-KOA contrasts were tested cell-wise. This script
reduces the cache to donor means (2 RA, 3 KOA synovial donors), reports donor-level
effect sizes and exact permutation P values, and keeps the cell-wise results beside
them so the pseudo-replication is explicit.
"""
import os, itertools
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "added_evidence")
os.makedirs(OUT, exist_ok=True)

cache = pd.read_csv(os.path.join(RES, "scrna", "scrna_umap_and_dpt_cache.csv"))
syn = cache[(cache["tissue"] == "Synovium") & (cache["disease"].isin(["RA", "KOA"]))].copy()
genes = ["NFIC", "SLC39A8", "S100A9", "TLR4", "MMP13", "SOX9", "BATF", "CSF1"]
cell_types = ["FLS_Fibroblasts", "Macrophages_Monocytes", "T_cells", "Endothelial", "B_Plasma_cells", "Mast_cells"]

# per donor / cell type / gene mean, and cell counts
rows = []
for (sample, disease, ct), sub in syn.groupby(["sample", "disease", "cell_type"]):
    row = {"sample": sample, "disease": disease, "cell_type": ct, "n_cells": len(sub)}
    for g in genes:
        row[g] = float(sub[g].mean()) if g in sub else np.nan
    if "Macro_ProInflam" in sub and ct == "Macrophages_Monocytes":
        row["Macro_ProInflam"] = float(sub["Macro_ProInflam"].dropna().mean()) if sub["Macro_ProInflam"].notna().any() else np.nan
    else:
        row["Macro_ProInflam"] = np.nan
    rows.append(row)
per = pd.DataFrame(rows)
per.to_csv(os.path.join(OUT, "donor_level_scrna_per_donor.csv"), index=False)

# donor-level tests per cell type/gene; include exact permutation over all 2-vs-3 splits
cells = sorted(per["sample"].unique())
ra_donors = sorted(per.loc[per["disease"] == "RA", "sample"].unique())
ko_donors = sorted(per.loc[per["disease"] == "KOA", "sample"].unique())
stat_rows = []
for ct in cell_types:
    sub = per[per["cell_type"] == ct]
    if sub.empty:
        continue
    for g in genes + (["Macro_ProInflam"] if ct == "Macrophages_Monocytes" else []):
        vals = sub.set_index("sample")[g].dropna()
        if vals.empty:
            continue
        ra = vals.reindex(ra_donors).dropna()
        ko = vals.reindex(ko_donors).dropna()
        if len(ra) + len(ko) < 3:
            continue
        obs = ra.mean() - ko.mean()
        # exact permutation across all choices of 2 donors as "RA" among the available donors
        donors = list(vals.index)
        perm_diffs = []
        for comb in itertools.combinations(donors, 2):
            a = vals.loc[list(comb)].mean()
            b = vals.loc[[d for d in donors if d not in comb]].mean()
            perm_diffs.append(a - b)
        perm_diffs = np.array(perm_diffs)
        p_perm = float(np.mean(np.abs(perm_diffs) >= abs(obs) - 1e-12)) if len(perm_diffs) else np.nan
        # donor-level AUC (RA > KOA) over all RA-KOA donor pairs
        pairs = [(a, b) for a in ra.index for b in ko.index]
        auc = float(np.mean([ra.loc[a] > ko.loc[b] for a, b in pairs])) if pairs else np.nan
        stat_rows.append({"cell_type": ct, "gene": g, "n_RA_donors": len(ra), "n_KOA_donors": len(ko),
                          "mean_RA": ra.mean(), "mean_KOA": ko.mean(), "diff_RA_minus_KOA": obs,
                          "donor_AUC_RA_vs_KOA": auc, "perm_P_two_sided": p_perm,
                          "n_cells": int(sub["n_cells"].sum())})
stat = pd.DataFrame(stat_rows)
stat.to_csv(os.path.join(OUT, "donor_level_scrna_tests.csv"), index=False)

# merge the published cell-wise results for the four focal contrasts
cellwise = pd.read_csv(os.path.join(RES, "hardening", "scrna_within_celltype.csv"))
cellwise = cellwise.rename(columns={"p": "cellwise_P", "auc_RA_vs_KOA": "cellwise_AUC_RA_vs_KOA",
                                    "n_RA": "n_RA_cells", "n_KOA": "n_KOA_cells"})
cellwise.to_csv(os.path.join(OUT, "donor_vs_cellwise_scrna.csv"), index=False)

print("Donor counts:", per.groupby(["disease"]).size().to_dict())
print("Samples:", {k: sorted(v) for k, v in per.groupby("disease")["sample"].unique().items()})
print("\nDONOR-LEVEL KEY CONTRASTS:\n", stat[stat["gene"].isin(["NFIC", "SLC39A8", "S100A9", "Macro_ProInflam"])].round(4).to_string(index=False))
print("\nCELL-WISE:\n", cellwise[["cell_type", "gene", "n_RA_cells", "n_KOA_cells", "cellwise_AUC_RA_vs_KOA", "cellwise_P"]].round(4).to_string(index=False))
