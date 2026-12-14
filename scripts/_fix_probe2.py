
import openpyxl
lines = open("ra_koa_study/results/_fix_supp_paras.txt", encoding="utf-8").read().splitlines()
for idx in [28,29,30,44,45,46,47,79,80,81,82,83,84,85,86,88,89,90]:
    if idx < len(lines):
        print(lines[idx][:1500])
print("=" * 40)
wb = openpyxl.load_workbook("ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx")
ws = wb["Table_S25_Membrane_MD"]
for r in ws.iter_rows(values_only=True):
    print("S25|", " || ".join("" if v is None else str(v) for v in r))
print("--- S14 header")
ws2 = wb["Table_S14_RA_to_KOA_IVs"]
rows = list(ws2.iter_rows(values_only=True))
print("S14 rows", len(rows))
print("HDR|", " || ".join(str(x) for x in rows[0]))
print("R1|", " || ".join("" if x is None else str(x) for x in rows[1]))
print("--- S15 header")
ws3 = wb["Table_S15_SMR_Coloc_All"]
r3 = list(ws3.iter_rows(values_only=True))
print("S15 HDR|", " || ".join(str(x) for x in r3[0]))
print("S15 R1|", " || ".join("" if x is None else str(x) for x in r3[1]))
wb.close()
