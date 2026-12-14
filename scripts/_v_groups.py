
import pandas as pd
R = "ra_koa_study/results/stage1/"
for f in ["val_ra_gse77298_meta.csv", "val_oa_gse82107_meta.csv", "val_cart_gse114007_meta.csv"]:
    m = pd.read_csv(R + f)
    print(f, len(m))
    print(m["group"].value_counts().to_dict())
    print(m.head(3).to_string())
