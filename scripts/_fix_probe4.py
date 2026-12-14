
import pandas as pd
A = "ra_koa_study/results/md/analysis/"
d1 = pd.read_csv(A + "mm_energy_summary.csv")
d2 = pd.read_csv(A + "mm_energy_summary_replica.csv")
print(d1.to_dict("records"))
print(d2.to_dict("records"))
lines = open("ra_koa_study/results/_fix_supp_paras.txt", encoding="utf-8").read().splitlines()
print("=== index paras 118-131")
for i in range(118, 132):
    print(lines[i][:400])
print("=== Option mentions")
for ln in lines:
    if "option" in ln.lower():
        print(ln[:300])
