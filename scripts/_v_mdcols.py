
import pandas as pd
A = "ra_koa_study/results/md/analysis/"
for f in ["mm_energy_summary.csv", "mm_energy_blocks.csv", "contact_occupancy_statistics.csv", "replica_comparison.csv"]:
    d = pd.read_csv(A + f)
    print("=====", f, d.shape)
    print(list(d.columns))
    print(d.head(6).to_string()[:1200])
