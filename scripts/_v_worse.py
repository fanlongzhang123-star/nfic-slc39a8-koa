
import pandas as pd
d = pd.read_csv("ra_koa_study/results/docking_full/redock_scores.csv")
print(list(d.columns)[:10])
col = [c for c in d.columns if "delta" in c.lower() or "shift" in c.lower()]
print("delta cols:", col)
if col:
    c = col[0]
    pos = d[d[c] > 0]
    print("n worse:", len(pos))
    print(pos[[c] + [x for x in ("Name","SafeName") if x in d.columns]].sort_values(c, ascending=False).to_string(index=False))
