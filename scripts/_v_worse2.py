
import pandas as pd
d = pd.read_csv("ra_koa_study/results/docking_full/redock_scores.csv")
print("median delta:", round(d["delta_kcal"].median(), 4))
print("n improved >0.5:", int((d["delta_kcal"] < -0.5).sum()))
print("n worse:", int((d["delta_kcal"] > 0).sum()))
