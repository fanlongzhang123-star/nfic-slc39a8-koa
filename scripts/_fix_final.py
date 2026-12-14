
import openpyxl
from docx import Document

SRC = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(SRC)
hits = []
for ws in wb.worksheets:
    for row in ws.iter_rows():
        for c in row:
            if isinstance(c.value, str) and "option a" in c.value.lower():
                hits.append((ws.title, c.coordinate, c.value[:80]))
print("Option A cells:", hits)
ws = wb["Table_S25_Membrane_MD"]
print("S25 rows:", ws.max_row, "cols:", ws.max_column)
for r in ws.iter_rows(values_only=True):
    print(" | ".join("" if v is None else str(v) for v in r[16:20]))
print("sheetcount:", len(wb.sheetnames), "maxlen:", max(len(n) for n in wb.sheetnames))
wb.close()

docp = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx"
d = Document(docp)
txt = "\n".join(p.text for p in d.paragraphs)
tt = "\n".join(c.text for t in d.tables for row in t.rows for c in row.cells)
print("docx paras:", len(d.paragraphs), "images:", len(d.inline_shapes), "tables:", len(d.tables))
for k in ["relocated", "previous version", "Option A", "160 per donor", "sqrt{s^2", "union Reactome"]:
    print("docx has", repr(k), ":", (k in txt) or (k in tt))
for k in ["Complementary structural-confidence", "Frame-set summary", "OpenMM 8.6.1", "subsampled to ≤3,000", "≤160 cells per donor", "sqrt(s²(1/n₁+1/n₀))", "union with Reactome"]:
    print("docx has", repr(k), ":", k in txt)
