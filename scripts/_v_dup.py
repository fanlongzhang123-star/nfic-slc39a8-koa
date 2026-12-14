
import pandas as pd
ml = pd.read_csv("ra_koa_study/results/stage3/stage3_ml_feature_selection.csv")
print("cols:", list(ml.columns)[:12], "rows", len(ml))
gcol = [c for c in ml.columns if c.lower() in ("gene","symbol","gene_symbol","index")] or [ml.columns[0]]
print("gene col:", gcol)
d = ml[ml[ml.columns[0]].astype(str) == "NFIC"]
print("NFIC rows:", len(d))
print(d.head(10).to_string()[:1200])
print("dup genes total:", ml[ml.columns[0]].duplicated().sum())
print(ml[ml[ml.columns[0]].duplicated(keep=False)].sort_values(ml.columns[0]).head(20).to_string()[:800])
