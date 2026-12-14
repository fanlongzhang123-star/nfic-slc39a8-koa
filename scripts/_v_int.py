
import pandas as pd
pd.set_option("display.width", 250)
R = "ra_koa_study/results/"
d = pd.read_csv(R + "docking/slc39a8_3d_interactions.csv")
print("cols:", list(d.columns), "rows", len(d))
print(d.head(3).to_string())
ligcol = [c for c in d.columns if "ig" in c.lower()]
print("ligcol candidates:", ligcol)
for name in ["Tasquinimod", "Deferasirox", "Meloxicam"]:
    sub = d[d.apply(lambda r: name.lower() in str(r.values).lower(), axis=1)]
    print("=====", name, len(sub))
    if "Residue" in d.columns or "residue" in [c.lower() for c in d.columns]:
        print(sub.head(20).to_string()[:2000])
