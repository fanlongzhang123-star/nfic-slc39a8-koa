
import pandas as pd
pd.set_option("display.width", 250)
R = "ra_koa_study/results/"
v = pd.read_csv(R + "docking/slc39a8_vina_screening_results.csv")
print("cols:", list(v.columns))
print(v.head(3).to_string())
for name in ["Tasquinimod", "Paquinimod", "Meloxicam", "Deferasirox"]:
    row = v[v.apply(lambda r: name.lower() in str(r.values).lower(), axis=1)]
    print("=====", name); print(row.to_string()[:1500])
