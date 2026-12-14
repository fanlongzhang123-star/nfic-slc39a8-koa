
import openpyxl
p = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(p)
ws = wb["README_Contents"]
for r in range(1, ws.max_row + 1):
    a = ws.cell(r, 1).value
    if a and any(k in str(a) for k in ("S14", "S15", "S18", "S19", "S25")):
        print("ROW", r, "| A:", a)
        print("   E:", ws.cell(r, 5).value)
wb.close()
