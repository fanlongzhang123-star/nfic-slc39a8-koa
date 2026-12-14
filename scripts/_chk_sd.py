
import os, glob, pandas as pd, numpy as np
A = "ra_koa_study/results/md/analysis/"
for sysname in sorted(os.listdir(A)):
    p = os.path.join(A, sysname, "mm_energy.csv")
    if os.path.exists(p):
        d = pd.read_csv(p)
        col = [c for c in d.columns if "mm" in c.lower() and "kj" in c.lower()]
        if col:
            v = d[col[0]].astype(float)
            print(sysname, len(v), round(v.mean(),2), "sd_pop", round(v.std(ddof=0),2), "sd_samp", round(v.std(ddof=1),2))
