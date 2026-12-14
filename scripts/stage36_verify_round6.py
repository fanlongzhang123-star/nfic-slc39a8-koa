import os, re
from docx import Document
import openpyxl
PKG=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
SI=os.path.join(PKG,"03_Supplementary","Supplementary_Information.docx")
def run_repl(p,old,new):
    if old in p.text:
        t=p.text.replace(old,new); runs=p.runs
        if not runs: return False
        runs[0].text=t
        for r in runs[1:]: r._element.getparent().remove(r._element)
        return True
    return False
d=Document(SI)
old="≥2 contacts in 38% (Tasquinimod), 3% (Meloxicam) and 14% (Deferasirox) of frames in R1, versus 16%, 0.5% and 10% in the replica (annotated at the right)."
new="≥2 contacts in 38% (Tasquinimod), 2.8% (Meloxicam) and 14.5% (Deferasirox) of frames in R1, versus 15.8%, 0.5% and 10.5% in the replica (annotated at the right; figure labels are rounded to integers)."
hit=False
for p in d.paragraphs:
    if run_repl(p,old,new): hit=True
d.save(SI); print("SI S6 legend",hit)
# verify workbook
XL=os.path.join(PKG,"03_Supplementary","Supplementary_Tables_S1_to_S27.xlsx")
wb=openpyxl.load_workbook(XL,read_only=True)
s23=[r for r in wb["Table_S23b_Perturbation_GSEA"].iter_rows(min_row=2,values_only=True)]
print("S23b labels", sorted(set(r[2] for r in s23)))
ws=wb["Table_S25_Membrane_MD"]; print("S25 rows",ws.max_row,"cols",ws.max_column)
print("S25 apo", [r[:8] for r in ws.iter_rows(min_row=2,values_only=True) if str(r[1]).startswith("apo")])
ws=wb["Table_S4_KOA_Subtypes"]; print("S4 cols",ws.max_column,"last header",list(ws.iter_rows(max_row=1,values_only=True))[0][-1])
# README Candidate_Set_1 check
rd=wb["README_Contents"]; hits=[r[0] for r in rd.iter_rows(min_row=2,values_only=True) if "Candidate_Set_1" in " ".join(str(x) for x in r if x)]
print("README Candidate_Set_1 hits",hits)
# word count
for tag,fn in [("EN","Manuscript_EN_JTM_v18.docx"),("ZH","Manuscript_ZH_v16.docx")]:
    dd=Document(os.path.join(PKG,"01_Manuscript",fn)); ps=dd.paragraphs
    def wc(t): return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*",t))
    print(tag,"wc",wc(" ".join(p.text for p in ps[19:151])), "tables", len(dd.tables), "table2 cols", len(dd.tables[2].columns))
