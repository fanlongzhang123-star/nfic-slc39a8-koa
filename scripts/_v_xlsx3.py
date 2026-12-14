
import openpyxl
p = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
for name in ["Table_S23_Perturbation_Core", "Table_S24_FullLength_Redock", "Table_S22_SLC39A8_3D_Contacts"]:
    ws = wb[name]
    rows = list(ws.iter_rows(values_only=True))
    print("=====", name, len(rows))
    print([str(x)[:18] if x is not None else "" for x in rows[0]])
    for r in rows[1:6]:
        print([str(x)[:18] if x is not None else "" for x in r])
wb.close()
