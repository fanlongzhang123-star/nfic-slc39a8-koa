
import json, openpyxl
from docx import Document

docp = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx"
xlsp = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
d = Document(docp)
out = []
for i, p in enumerate(d.paragraphs):
    out.append((i, p.style.name if p.style else "", p.text))
with open("ra_koa_study/results/_fix_supp_paras.txt", "w", encoding="utf-8") as f:
    for i, st, t in out:
        f.write("[%03d|%s] %s\n" % (i, st, t))
print("paras", len(out), "tables", len(d.tables))

keys = ["relocated", "previous version", "1,000-frame", "1,000 frame", "160 per donor",
        "t_mod", "union Reactome", "OpenMM", "3,000 cells", "sampling note", "Sampling note"]
for k in keys:
    hits = [(i, t) for i, st, t in out if k.lower() in t.lower()]
    print("KEY", repr(k), "->", len(hits), [h[0] for h in hits])

wb = openpyxl.load_workbook(xlsp)
print("sheets:", wb.sheetnames)
ws = wb["README_Contents"]
for r in ws.iter_rows(values_only=True):
    print("README|", " || ".join("" if v is None else str(v)[:120] for v in r))
wb.close()
