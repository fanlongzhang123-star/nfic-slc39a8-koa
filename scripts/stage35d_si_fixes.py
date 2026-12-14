"""Stage 35d: SI legends, guide rows, apo methods sentence."""
import os, shutil
from docx import Document

PKG = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
SI = os.path.join(PKG, "03_Supplementary", "Supplementary_Information.docx")
shutil.copy2(SI, os.path.join(r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study", "_versions",
                              "Supplementary_Information_pre_round5.docx"))

def run_repl(p, old, new):
    if old in p.text:
        t = p.text.replace(old, new)
        runs = p.runs
        if not runs: return False
        runs[0].text = t
        for r in runs[1:]:
            r._element.getparent().remove(r._element)
        return True
    return False

d = Document(SI)
pairs = [
 ("(20 improved by >0.5 kcal/mol, 4 worsened).",
  "(20 improved and 4 worsened by >0.5 kcal/mol; six worsened in total)."),
 ("(C) Number of the 24 laser-capture sections in which each candidate protein was quantified; SLC39A8 was not detected.",
  "(C) Number of the 24 laser-capture sections in which each candidate protein was quantified (NFIC 23/24, S100A9 22/24, TFRC 18/24, MMP3 19/24, MMP1 10/24, ADAMTS5 3/24, COL2A1 24/24); SLC39A8 was not detected. ADAMTS5 was quantified in too few paired layers for a paired test."),
 ("Rigid docking samples one conformer of the disordered 224–296 gate (§3.8), so four explicit POPC bilayer systems were simulated for 20 ns each: the apo full-length receptor and its Tasquinimod, Meloxicam and Deferasirox complexes.",
  "Rigid docking samples one conformer of the disordered 224–296 gate (§3.8), so four explicit POPC bilayer systems were simulated for 20 ns each: the apo full-length receptor and its Tasquinimod, Meloxicam and Deferasirox complexes. Both replicas were run for the apo system as well; because no ligand is present, apo trajectories are analysed for 224–296 IDR-loop RMSD and pore clearance only, and are reported as the apo rows of Table S25 with ligand-specific descriptors marked not applicable."),
]
miss = []
for old, new in pairs:
    hit = False
    for p in d.paragraphs:
        if run_repl(p, old, new): hit = True
    if not hit: miss.append(old[:70])
print("SI paragraph misses:", miss)

# guide rows in the table
t = d.tables[0]
upd = {
 "Table_S4_KOA_Subtypes": ("Consensus clustering assignments (High_Inflam_RA_like_KOA vs. Low_Inflam_KOA) and marker expression (MMP13, MMP3, CCL2, SPP1, TNF, CD68).",
   "Consensus clustering assignments (High_Inflam_RA_like_KOA vs. Low_Inflam_KOA) and marker expression (MMP13, MMP3, CCL2, SPP1, TNF, CD68) for the 22 GSE89408 RNA-seq OA biopsies (Subtype_Used_In_Main_Text = TRUE) and the 20 discovery microarray OA samples on which the same procedure yielded 19 Low / 1 High (Subtype_Used_In_Main_Text = FALSE; the binary split did not replicate)."),
 "Table_S25_Membrane_MD": ("Explicit-membrane molecular dynamics of the full-length SLC39A8 receptor (apo + Tasquinimod/Meloxicam/Deferasirox, 20 ns per run), reported separately for the first run (R1) and an independent replica (R2): system size, ligand heavy-atom RMSD (mean/m",
   "Explicit-membrane molecular dynamics of the full-length SLC39A8 receptor (apo + Tasquinimod/Meloxicam/Deferasirox; 20 ns per run; R1 and independent replica R2): system size, ligand heavy-atom RMSD (mean/max), centre-of-mass drift, pore contacts, ligand-to-pore distance, MM interaction energy and Vina scores. The two apo rows report only system-level descriptors (IDR-loop RMSD, pore clearance); ligand-specific columns are marked NA."),
}
for row in t.rows:
    key = row.cells[0].text.strip()
    if key in upd:
        old, new = upd[key]
        c = row.cells[2]
        txt = c.text
        if old in txt:
            newtxt = txt.replace(old, new)
        else:
            newtxt = new
        for p in c.paragraphs[1:]:
            p._element.getparent().remove(p._element)
        p = c.paragraphs[0]
        if p.runs:
            p.runs[0].text = newtxt
            for r in p.runs[1:]:
                r._element.getparent().remove(r._element)
        else:
            p.add_run(newtxt)
        print("guide updated:", key)

# S23b guide row mentions Candidate_Set_1 -> keep generic wording
for row in t.rows:
    if row.cells[0].text.strip().startswith("Table_S23b"):
        c = row.cells[2]
        txt = c.text.replace("Candidate_Set_1", "CandidateSet")
        p = c.paragraphs[0]
        if p.runs:
            p.runs[0].text = txt
            for r in p.runs[1:]:
                r._element.getparent().remove(r._element)
        print("S23b guide updated")

d.save(SI)
print("SI saved")
