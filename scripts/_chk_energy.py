
import pandas as pd
A = "ra_koa_study/results/md/analysis/"
for f in ["mm_energy_summary.csv", "mm_energy_summary_replica.csv", "replica_comparison.csv"]:
    d = pd.read_csv(A + f)
    print("=====", f, d.shape, list(d.columns))
    print(d.head(8).to_string()[:900])
