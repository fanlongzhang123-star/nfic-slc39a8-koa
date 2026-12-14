
import pandas as pd, numpy as np
R = "ra_koa_study/results"
for f in ["val_ra_gse77298_meta.csv", "val_oa_gse82107_meta.csv"]:
    m = pd.read_csv(R + "/stage1/" + f)
    print(f, m.shape, list(m.columns))
    for c in m.columns:
        if m[c].dtype == object and m[c].nunique() < 8:
            print("   ", c, m[c].value_counts().to_dict())
for f in ["val_ra_gse77298_expr.csv.gz", "val_oa_gse82107_expr.csv.gz"]:
    e = pd.read_csv(R + "/stage1/" + f, index_col=0)
    print(f, e.shape, list(e.columns[:4]))
