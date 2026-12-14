
import pandas as pd
ml = pd.read_csv("ra_koa_study/results/stage3/stage3_ml_feature_selection.csv")
ml["neglog"] = -__import__("numpy").log10(ml["RRA_PValue"])
cand = ml[(ml.neglog > 2.0) & (ml.neglog < 2.15)].sort_values("neglog", ascending=False)
print(cand[["gene","RRA_PValue","neglog","Selected_Count"]].to_string())
top = ml.sort_values("RRA_PValue").head(18)
print("\nTop18 by RRA:")
print(top[["gene","RRA_PValue"]].to_string(index=False))
