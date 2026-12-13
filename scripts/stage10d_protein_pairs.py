"""Per-patient lining/sublining protein values from the cached PXD062696 pg_matrix."""
import os, math, re
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "hardening")
path = os.path.join(OUT, "_pg_matrix.tsv")
lines = open(path, encoding="utf-8", errors="ignore").read().split(chr(10))
hdr = lines[0].rstrip(chr(13)).split(chr(9))
names = hdr[5:]
rows = {}
for ln in lines[1:]:
    c = ln.rstrip(chr(13)).split(chr(9))
    if len(c) > 4:
        rows[c[3]] = c[5:]
pat = re.compile(r"(P" + chr(92) + "d+)-([LS])")
out = []
for g in ["NFIC", "S100A9", "TFRC", "MMP3", "MMP1", "COL2A1", "ADAMTS5"]:
    vals = rows.get(g)
    if not vals:
        continue
    for n, v in zip(names, vals):
        m = pat.search(n)
        if not m:
            continue
        try:
            x = float(v)
        except Exception:
            continue
        if x <= 0:
            continue
        out.append(dict(gene=g, patient=m.group(1), layer=m.group(2), log2=math.log2(x),
                        value=x))
df = pd.DataFrame(out)
df.to_csv(os.path.join(OUT, "protein_pairs.csv"), index=False)
print(df.groupby(["gene", "layer"]).size().to_string())
