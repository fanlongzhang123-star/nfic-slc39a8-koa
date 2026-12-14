
import pandas as pd, numpy as np
from scipy import stats
R = "ra_koa_study/results"
expr = pd.read_csv(R + "/stage1/discovery_microarray_expr.csv.gz", index_col=0)
print("expr", expr.shape, "cols sample:", list(expr.columns[:3]))
sub = pd.read_csv(R + "/stage2/Microarray_oa_subtypes.csv")
print("subtypes", sub.shape, sub["KOA_Subtype"].value_counts().to_dict())
cib = pd.read_csv(R + "/stage2/Microarray_cibersort.csv")
print("cibersort", cib.shape, list(cib.columns[:6]))
