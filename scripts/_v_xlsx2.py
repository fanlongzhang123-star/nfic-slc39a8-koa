
import openpyxl
p = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
ws = wb["Table_S25_Membrane_MD"]
rows = list(ws.iter_rows(values_only=True))
hdr = rows[0]
for r in rows:
    print([str(x)[:22] if x is not None else "" for x in r])
print("=== S8 NFIC rows")
ws8 = wb["Table_S8_Master_TF_Regulons"]
r8 = list(ws8.iter_rows(values_only=True))
print("S8 hdr:", r8[0])
for row in r8[1:]:
    if row and str(row[0]) == "NFIC":
        print(row)
wb.close()
