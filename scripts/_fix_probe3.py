
import pandas as pd
lines = open("ra_koa_study/results/_fix_supp_paras.txt", encoding="utf-8").read().splitlines()
for i in range(0, 50):
    print(lines[i][:900])
print("=" * 30)
A = "ra_koa_study/results/md/analysis/"
for f in ["mm_energy_summary.csv", "mm_energy_summary_replica.csv"]:
    d = pd.read_csv(A + f)
    print("##", f, d.shape, list(d.columns))
    print(d.to_string(index=False)[:1200])
