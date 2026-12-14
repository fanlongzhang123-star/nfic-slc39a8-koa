
import pandas as pd
c=pd.read_csv("ra_koa_study/results/scrna/scrna_umap_and_dpt_cache.csv", index_col=0)
print("shape:", c.shape)
print(list(c.columns)[:40])
ch=c[c["cell_type"]=="Chondrocytes"] if "cell_type" in c.columns else None
print("chondrocytes:", None if ch is None else len(ch))
recs=["ITGB1","SDC4","SDC1","CD44","IGF2","RAMP3"]
print("receptors present:", [g for g in recs if g in c.columns])
print("score cols:", [x for x in c.columns if "Score" in x or "score" in x])
