
import sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
c = pd.read_csv("results/scrna/scrna_umap_and_dpt_cache.csv", index_col=0)
for ct, col in [("Chondrocytes","Chon_DPT"), ("Macrophages_Monocytes","Macro_DPT")]:
    d = c[c["cell_type"]==ct].dropna(subset=[col]).copy()
    print(f"\n== {ct}: n={len(d)} DPT min={d[col].min():.3f} max={d[col].max():.3f}")
    x = d[col].values.astype(float); x = (x-x.min())/(x.max()-x.min()+1e-8)
    for g in ["SLC39A8","NFIC","MMP13","SOX9","S100A9","BATF"]:
        if g not in d.columns: continue
        y = d[g].values.astype(float)
        frac0 = (y==0).mean()
        print(f"  {g:8s} mean={y.mean():.3f} sd={y.std():.3f} frac0={frac0:.2f}")
        q = np.quantile(x, np.linspace(0,1,7))
        means=[]
        for i in range(6):
            m=(x>=q[i])&(x<q[i+1] if i<5 else x<=q[i+1])
            means.append(round(float(y[m].mean()),3) if m.sum() else None)
        print("      decile means:", means)
