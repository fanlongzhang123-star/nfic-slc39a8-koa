"""Stage 33: add continuous immune-score (S26) and donor-level scRNA (S27) tables.
Creates Supplementary_Tables_S1_to_S27.xlsx; original S1_to_S25 file is preserved.
"""
import os, shutil
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
PKG = os.path.join(ROOT, "submission_package", "03_Supplementary")
SRC = os.path.join(PKG, "Supplementary_Tables_S1_to_S25.xlsx")
OUT = os.path.join(PKG, "Supplementary_Tables_S1_to_S27.xlsx")
ADD = os.path.join(ROOT, "results", "added_evidence")

corr = pd.read_csv(os.path.join(ADD, "continuous_immune_score_correlations.csv"))
meta = pd.read_csv(os.path.join(ADD, "continuous_immune_score_meta.csv"))
donor = pd.read_csv(os.path.join(ADD, "donor_level_scrna_tests.csv"))
donor = donor.rename(columns={"cell_type":"Cell_type","gene":"Gene"})

# Drop exact duplicate OA_only rows; OA rows already carry the same n and values.
corr = corr[corr["subset"] != "OA_only"].copy()
corr["Role"] = corr["cohort"].map({"GSE55235+GSE55457":"Discovery","GSE89408":"Discovery","GSE77298":"External","GSE82107":"External"})
corr["Score_definition"] = corr["Role"].map({"Discovery":"Mean_Shared_Immune_Score: raw mean of 11 Shared_Core ssGSEA NES","External":"shared_immune_z: within-cohort z-score mean; stage21"}).fillna("")
corr["Analysis"] = "Per-cohort Pearson correlation"

cols26 = ["Cohort","Role","Subset","n","Gene","Pearson_r","Pearson_P","Spearman_rho","Spearman_P","Score_definition","Analysis","CI_low","CI_high","I2_percent","Q","tau2"]
rows26 = []
for _,r in corr.iterrows():
    rows26.append([r["cohort"], r["Role"], r["subset"], int(r["n"]), r["gene"], float(r["pearson_r"]), float(r["pearson_P"]), float(r["spearman_rho"]), float(r["spearman_P"]), r["Score_definition"], r["Analysis"], None, None, None, None, None])
for _,r in meta.iterrows():
    rows26.append(["Four-cohort random-effects meta","Meta","all",321,r["gene"],float(r["pooled_r"]),float(r["P"]),None,None,"Fisher-z random effects","Random-effects meta-analysis",float(r["pooled_CI_low"]),float(r["pooled_CI_high"]),float(r["I2"]),float(r["Q"]),float(r["tau2"])])

cols27 = ["Cell_type","Gene","n_RA_donors","n_KOA_donors","mean_RA","mean_KOA","diff_RA_minus_KOA","donor_AUC_RA_vs_KOA","perm_P_two_sided","n_cells"]
rows27 = donor[cols27].values.tolist()

wb = openpyxl.load_workbook(SRC)
# Remove existing S26/S27/README rows if rerun
for sn in list(wb.sheetnames):
    if sn.startswith("Table_S26") or sn.startswith("Table_S27"):
        del wb[sn]

header_fill = PatternFill("solid", fgColor="1E3A8A")
light_fill = PatternFill("solid", fgColor="F8FAFC")
white_fill = PatternFill("solid", fgColor="FFFFFF")
header_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
body_font = Font(name="Calibri", size=10)

def style_table(ws, headers, rows, widths, num_formats=None):
    ws.append(headers)
    for c in ws[1]:
        c.font = header_font; c.fill = header_fill; c.alignment = Alignment(vertical="center", wrap_text=True)
    for i,row in enumerate(rows, start=2):
        ws.append(row)
        for c in ws[i]:
            c.font = body_font
            c.fill = light_fill if i % 2 == 0 else white_fill
    ws.freeze_panes = "A2"
    ws.row_dimensions[1].height = 30
    for j,w in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(j)].width = w
    if num_formats:
        for j,fmt in num_formats.items():
            for i in range(2, ws.max_row+1):
                ws.cell(row=i,column=j).number_format = fmt

ws26 = wb.create_sheet("Table_S26_Continuous_Score")
style_table(ws26, cols26, rows26, [24,11,11,7,10,12,14,14,14,55,30,12,12,11,10,10], {6:'0.000',7:'0.00E+00',8:'0.000',9:'0.00E+00',12:'0.000',13:'0.000',14:'0.0',15:'0.00',16:'0.0000'})
ws27 = wb.create_sheet("Table_S27_Donor_Level_scRNA")
style_table(ws27, cols27, rows27, [26,10,12,13,11,11,16,17,15,9], {5:'0.000',6:'0.000',7:'0.000',8:'0.000',9:'0.0'})

# README rows
idx = wb.sheetnames.index("README_Contents")
wsr = wb["README_Contents"]
# Remove any existing S26/S27 rows
for i in range(wsr.max_row, 1, -1):
    if str(wsr.cell(row=i, column=1).value or "").startswith(("Table_S26","Table_S27")):
        wsr.delete_rows(i)
for row_vals in [
    ["Table_S26_Continuous_Score","Table S26",len(rows26),len(cols26),"Continuous shared-immune-score correlations for NFIC and SLC39A8 across four independent cohorts (discovery microarray/GSE89408 and external GSE77298/GSE82107, all samples and disease subsets) plus the four-cohort Fisher-z random-effects meta-analysis. Discovery score = raw mean of 11 Shared_Core ssGSEA NES; external score = within-cohort z mean (stage21)."],
    ["Table_S27_Donor_Level_scRNA","Table S27",len(rows27),len(cols27),"Donor-level single-cell sensitivity analysis (2 RA donors: RA_856/RA_884; 3 KOA donors: KOA_SY113/116/118) for NFIC, SLC39A8, S100A9 and other focal genes across six synovial lineages: donor means, difference, donor-level AUC and exact permutation P. Minimum attainable two-sided permutation P is 0.1 at 2 vs 3 donors; cell-level P values are not donor-level evidence."]
]:
    r = wsr.max_row + 1
    for j,v in enumerate(row_vals, start=1):
        c = wsr.cell(row=r, column=j, value=v)
        c.font = Font(name="Calibri", size=10, bold=(j<=2))
        c.fill = light_fill if r % 2 == 0 else white_fill
        c.alignment = Alignment(vertical="top", wrap_text=(j==5))
    wsr.row_dimensions[r].height = 55

wb.save(OUT)
# copy to root supplementary_materials for the Data Availability path
os.makedirs(os.path.join(ROOT,"supplementary_materials"), exist_ok=True)
shutil.copy2(OUT, os.path.join(ROOT,"supplementary_materials","Supplementary_Tables_S1_to_S27.xlsx"))
print("saved", OUT, "S26", len(rows26), "x", len(cols26), "S27", len(rows27), "x", len(cols27))
print("sheets", len(wb.sheetnames), wb.sheetnames[-3:])
