
import openpyxl
p="ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb=openpyxl.load_workbook(p); ws=wb["README_Contents"]
for r in ws.iter_rows(min_row=1, max_row=ws.max_row):
    vals=[str(c.value)[:110] if c.value is not None else "" for c in r]
    if any(k in " ".join(vals) for k in ("S4","S22","S25","S24")):
        print(r[0].row, "|", " || ".join(vals))
