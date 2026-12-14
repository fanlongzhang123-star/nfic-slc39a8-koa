
import pandas as pd
from docx import Document
p = "ra_koa_study/results/md/analysis/MeloxicamFL_R2/mm_energy.csv"
d = pd.read_csv(p)
print("cols", list(d.columns), d.shape)
col = [c for c in d.columns if "mm" in c.lower()]
print(d.head(3).to_string())
for c in col:
    print(c, "mean", round(d[c].mean(), 3), "sd(ddof=1)", round(d[c].std(), 3), "sd(ddof=0)", round(d[c].std(ddof=0), 3))
print("=" * 30)
doc = Document("ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx")
t = doc.tables[0]
print("table rows", len(t.rows), "cols", len(t.columns))
for r in t.rows:
    cells = [c.text.strip() for c in r.cells]
    print(" | ".join(cells)[:200])
print("=== Option in paragraphs")
for i, para in enumerate(doc.paragraphs):
    if "option" in para.text.lower():
        print(i, para.text[:200])
