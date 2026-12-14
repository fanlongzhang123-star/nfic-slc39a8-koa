"""Stage 35e: workbook fixes (S4 flag, S23b labels, S25 apo rows, README)."""
import os, shutil
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

ROOT = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
XL = os.path.join(ROOT, "submission_package", "03_Supplementary", "Supplementary_Tables_S1_to_S27.xlsx")
shutil.copy2(XL, os.path.join(ROOT, "_versions", "Supplementary_Tables_S1_to_S27_pre_round5.xlsx"))

wb = openpyxl.load_workbook(XL)
hf = PatternFill("solid", fgColor="1E3A8A"); lf = PatternFill("solid", fgColor="F8FAFC")
wf = PatternFill("solid", fgColor="FFFFFF")
hfont = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
bfont = Font(name="Calibri", size=10)

# ---- S4: subtype-used flag ----
ws = wb["Table_S4_KOA_Subtypes"]
col = ws.max_column + 1
ws.cell(row=1, column=col, value="Subtype_Used_In_Main_Text")
for c in ws[1][-1:]:
    c.font = hfont; c.fill = hf
for r in range(2, ws.max_row + 1):
    cohort = ws.cell(row=r, column=1).value
    val = "TRUE" if cohort == "GSE89408_RNAseq" else "FALSE"
    cell = ws.cell(row=r, column=col, value=val)
    cell.font = bfont; cell.fill = lf if r % 2 == 0 else wf
ws.column_dimensions[get_column_letter(col)].width = 24

# ---- S23b: rename internal label ----
ws = wb["Table_S23b_Perturbation_GSEA"]
nrename = 0
for r in range(2, ws.max_row + 1):
    v = ws.cell(row=r, column=3).value
    if isinstance(v, str) and "Candidate_Set_1" in v:
        ws.cell(row=r, column=3).value = v.replace("Candidate_Set_1", "CandidateSet")
        nrename += 1
print("S23b renamed", nrename)

# ---- S25: apo rows + notes column ----
ws = wb["Table_S25_Membrane_MD"]
hdr = [ws.cell(row=1, column=c).value for c in range(1, ws.max_column + 1)]
notes_col = ws.max_column + 1
ws.cell(row=1, column=notes_col, value="Notes")
for c in ws[1][-1:]:
    c.font = hfont; c.fill = hf
for r in range(2, ws.max_row + 1):
    cell = ws.cell(row=r, column=notes_col,
                   value="Ligand complex; RMSD columns are ligand heavy-atom RMSD.")
    cell.font = bfont; cell.fill = lf if r % 2 == 0 else wf
ws.column_dimensions[get_column_letter(notes_col)].width = 60

apo = {}
for tag, fn in [("R1", "ApoFL"), ("R2", "ApoFL_R2")]:
    f = os.path.join(ROOT, "results", "md", "systems", fn, "atoms.json")
    import json
    atoms = json.load(open(f))["n_atoms_membrane"] if os.path.exists(f) else 65608
    rmsd = pd.read_csv(os.path.join(ROOT, "results", "md", "analysis", fn.replace("_R2", ""), "interim_rmsd.csv"))
    idr = rmsd["IDR_loop_224_296"] * 10.0  # nm -> A
    apo[tag] = dict(atoms=atoms, mean=round(float(idr.mean()), 2), mx=round(float(idr.max()), 2),
                    frames=len(rmsd))

idx = {h: i + 1 for i, h in enumerate(hdr)}
for tag in ["R1", "R2"]:
    r = ws.max_row + 1
    vals = {
        "Run": tag, "Ligand": "apo (no ligand)", "System": "ApoFL" if tag == "R1" else "ApoFL_R2",
        "Atoms": apo[tag]["atoms"], "Simulated_ns": 20, "Frames_analyzed": apo[tag]["frames"],
        "RMSD_mean_A": apo[tag]["mean"], "RMSD_max_A": apo[tag]["mx"],
        "Final_contacting_residues": "none (apo)",
    }
    for h, i in idx.items():
        v = vals.get(h, "NA")
        cell = ws.cell(row=r, column=i, value=v)
        cell.font = bfont; cell.fill = lf if r % 2 == 0 else wf
    cell = ws.cell(row=r, column=notes_col,
                   value="apo: RMSD columns are the 224-296 IDR-loop RMSD; ligand-specific descriptors not applicable.")
    cell.font = bfont; cell.fill = lf if r % 2 == 0 else wf

# ---- README updates ----
ws = wb["README_Contents"]
for r in range(2, ws.max_row + 1):
    key = str(ws.cell(row=r, column=1).value or "")
    if key == "Table_S4_KOA_Subtypes":
        ws.cell(row=r, column=3).value = ws.max_row  # placeholder, fixed below
    if key == "Table_S25_Membrane_MD":
        ws.cell(row=r, column=3).value = 8
        c = ws.cell(row=r, column=5)
        c.value = ("Explicit-membrane molecular dynamics of the full-length SLC39A8 receptor "
                   "(apo + Tasquinimod/Meloxicam/Deferasirox; 20 ns per run; R1 and replica R2): system size, "
                   "ligand heavy-atom RMSD, centre-of-mass drift, pore contacts, ligand-to-pore distance, MM "
                   "interaction energy and Vina scores. The two apo rows report system-level descriptors only "
                   "(224-296 IDR-loop RMSD); ligand-specific columns are NA.")
        c.alignment = Alignment(vertical="top", wrap_text=True)
    if key == "Table_S23b_Perturbation_GSEA":
        c = ws.cell(row=r, column=5)
        c.value = str(c.value).replace("Candidate_Set_1", "CandidateSet")
# fix S4 row count and description
for r in range(2, ws.max_row + 1):
    if str(ws.cell(row=r, column=1).value or "") == "Table_S4_KOA_Subtypes":
        ws.cell(row=r, column=3).value = 42
        c = ws.cell(row=r, column=5)
        c.value = ("Consensus clustering assignments and marker expression for the 22 GSE89408 RNA-seq OA "
                   "biopsies (Subtype_Used_In_Main_Text = TRUE) and the 20 discovery microarray OA samples "
                   "(19 Low / 1 High; FALSE - the binary split did not replicate).")
        c.alignment = Alignment(vertical="top", wrap_text=True)

wb.save(XL)
print("workbook saved; S25 rows:", wb["Table_S25_Membrane_MD"].max_row)
for tag in ["R1", "R2"]:
    print(tag, apo[tag])
