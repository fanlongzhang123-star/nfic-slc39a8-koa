
import openpyxl
p="ra_koa_study/submission_package/03_Supplementary/Supplementary_Tables_S1_to_S25.xlsx"
wb=openpyxl.load_workbook(p); ws=wb["README_Contents"]
notes = {
 4: " Includes the 20 discovery-microarray OA samples assigned by the same consensus-clustering procedure; the main text reports the GSE89408 stratification (n = 22, 12 High / 10 Low).",
 23: " Lists the 15 compounds with at least one canonical pore-residue contact; the remaining 27 library compounds are reported in Table S21/S24.",
 27: " The apo system is analysed for pore geometry and ligand-free RMSD only (Figure S8) and therefore has no ligand-protein interaction energy row.",
}
for row in ws.iter_rows(min_row=1, max_row=ws.max_row):
    key = row[0].row - 1
    if key in notes:
        # description column is the last non-empty cell
        cells = [c for c in row if c.value is not None]
        target = cells[-1]
        target.value = str(target.value) + notes[key]
        print("row", row[0].row, "updated")
wb.save(p)
print("saved")
