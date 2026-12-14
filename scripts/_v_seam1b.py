
import pandas as pd, numpy as np
from scipy import stats
R = "ra_koa_study/results"
conc = pd.read_csv(R + "/stage2/stage2_concordant_immune_cells.csv")
sp = conc[conc["Shared_Core"] & (conc["Micro_Rho"] > 0)]
cells = sp[sp["Algorithm"] == "ssGSEA"]["CellType"].tolist()
print("n shared ssGSEA cells =", len(cells)); print(cells)
expr = pd.read_csv(R + "/stage1/discovery_microarray_expr.csv.gz", index_col=0)
ssg = pd.read_csv(R + "/stage2/Microarray_ssgsea.csv", index_col=0)
print("ssg rows", ssg.shape, "expr cols", expr.shape)
missing = [c for c in cells if c not in ssg.columns]
print("missing cols:", missing)
score = ssg[cells].mean(axis=1)
common = [s for s in ssg.index if s in expr.columns]
print("common samples", len(common))
for g in ["NFIC", "SLC39A8"]:
    x = expr.loc[g, common].astype(float); y = score.loc[common].astype(float)
    pr = stats.pearsonr(x, y); sr = stats.spearmanr(x, y)
    print(f"{g} vs MeanScore: pearson r={pr[0]:.4f} P={pr[1]:.3e} | spearman rho={sr[0]:.4f} P={sr[1]:.3e}")
for col in ["Macrophages M1"]:
    if col in ssg.columns:
        y = ssg.loc[common, col].astype(float)
        for g in ["NFIC", "SLC39A8"]:
            x = expr.loc[g, common].astype(float)
            pr = stats.pearsonr(x, y); sr = stats.spearmanr(x, y)
            print(f"{g} vs {col}: pearson r={pr[0]:.4f} P={pr[1]:.3e} | spearman rho={sr[0]:.4f} P={sr[1]:.3e}")
