
import openpyxl
p = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
print("sheets:", len(wb.sheetnames))
print(wb.sheetnames)
for name in wb.sheetnames:
    ws = wb[name]
    print("---", name, ws.max_row, "x", ws.max_column)
wb.close()
