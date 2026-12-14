
import shutil, openpyxl
SRC = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
BAK = "ra_koa_study/results/_backup_Supplementary_Tables.xlsx"
shutil.copy2(SRC, BAK)

wb = openpyxl.load_workbook(SRC)
ws = wb["Table_S25_Membrane_MD"]
E = {
 ("R1", "Tasquinimod"): (-137.8, 42.2, -143.2, 5.4),
 ("R2", "Tasquinimod"): (-201.4, 17.3, -135.4, -66.0),
 ("R1", "Meloxicam"):   (-195.5, 30.1, -128.2, -67.3),
 ("R2", "Meloxicam"):   (-195.1, 17.9, -149.8, -45.3),
 ("R1", "Deferasirox"): (-226.6, 14.6, -87.0, -139.7),
 ("R2", "Deferasirox"): (-233.9, 15.2, -89.0, -144.9),
}
log = []
for r in range(2, ws.max_row + 1):
    run = str(ws.cell(r, 1).value).strip()
    lig = str(ws.cell(r, 2).value).strip()
    key = (run, lig)
    if key in E:
        for j, v in enumerate(E[key]):
            ws.cell(r, 17 + j).value = v
        log.append((r, key, [ws.cell(r, 17 + j).value for j in range(4)]))

# rename sheets
wb["Table_S18_OptionA_GWAS_Rep"].title = "Table_S18_GWAS_Replication"
wb["Table_S19_OptionA_Compartment"].title = "Table_S19_Compartment_Correlation"

# README updates
rd = wb["README_Contents"]
for r in range(1, rd.max_row + 1):
    a = rd.cell(r, 1).value
    e = rd.cell(r, 5).value
    if a == "Table_S14_RA_to_KOA_IVs" and "did not report" not in str(e):
        rd.cell(r, 5).value = str(e).rstrip() + " EAF is blank where the source GWAS did not report it."
    elif a == "Table_S14b_KOA_to_RA_IVs" and "did not report" not in str(e):
        rd.cell(r, 5).value = str(e).rstrip() + " EAF is blank where the source GWAS did not report it."
    elif a == "Table_S15_SMR_Coloc_All" and "gating not met" not in str(e):
        rd.cell(r, 5).value = str(e).rstrip() + " Cond_PP.H4 is blank where gating was not met (PP.H3+PP.H4 < 0.50), i.e. NA."
    elif a == "Table_S18_OptionA_GWAS_Rep":
        rd.cell(r, 1).value = "Table_S18_GWAS_Replication"
        rd.cell(r, 5).value = str(e).replace(
            "Option A (NFIC, SLC39A8) multi-cohort genetic replication",
            "GWAS replication of the two prioritized loci")
    elif a == "Table_S19_OptionA_Compartment":
        rd.cell(r, 1).value = "Table_S19_Compartment_Correlation"

wb.save(SRC)
print("S25 LOG:", log)

# ---- verify ----
wb2 = openpyxl.load_workbook(SRC)
print("SHEETS:", wb2.sheetnames)
ws2 = wb2["Table_S25_Membrane_MD"]
for r in ws2.iter_rows(values_only=True):
    print("S25|", " || ".join("" if v is None else str(v) for v in r))
rd2 = wb2["README_Contents"]
for r in range(1, rd2.max_row + 1):
    a = rd2.cell(r, 1).value
    if a and any(k in str(a) for k in ("S14", "S15", "S18", "S19")):
        print("README", r, "|", a, "||", str(rd2.cell(r, 5).value)[:300])
print("sheetcount:", len(wb2.sheetnames))
print("OptionA remaining:", [s for s in wb2.sheetnames if "Option" in s])
wb2.close()
