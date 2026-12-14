import openpyxl
XL=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package\03_Supplementary\Supplementary_Tables_S1_to_S27.xlsx"
wb=openpyxl.load_workbook(XL); ws=wb["Table_S25_Membrane_MD"]
# find apo rows
apo_rows=[r for r in range(2,ws.max_row+1) if str(ws.cell(row=r,column=2).value or "").startswith("apo")]
print("apo rows",apo_rows)
# keep the first apo row only; mark the replica as not analysed
if len(apo_rows)>1:
    # delete the later ones
    for r in sorted(apo_rows[1:], reverse=True):
        ws.delete_rows(r)
    print("deleted duplicate apo rows")
# rewrite the remaining apo row honestly
r=apo_rows[0]
vals={2:"apo (no ligand)",3:"ApoFL",4:65608,5:20,6:200,7:5.04,8:6.48,13:"none (apo)"}
for c,v in vals.items(): ws.cell(row=r,column=c,value=v)
notes_col=ws.max_column
ws.cell(row=r,column=notes_col,value=("apo: RMSD columns are the 224-296 IDR-loop RMSD (mean/max). An independent "
    "apo replica (ApoFL_R2) was simulated but not analysed for these descriptors; ligand-specific columns are not applicable."))
wb.save(XL)
print("rows now",ws.max_row)
for row in ws.iter_rows(values_only=True): print(row[:8],"...",row[-1][:60] if isinstance(row[-1],str) else row[-1])
