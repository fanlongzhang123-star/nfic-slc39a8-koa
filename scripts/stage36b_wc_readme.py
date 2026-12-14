import os, re, openpyxl
from docx import Document
PKG=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
for fn in ["Manuscript_EN_JTM_v18.docx","Manuscript_ZH_v16.docx"]:
    p=os.path.join(PKG,"01_Manuscript",fn); d=Document(p); n=0
    for p_ in d.paragraphs[:12]:
        for r in p_.runs:
            if "12,627" in r.text: r.text=r.text.replace("12,627","12,724"); n+=1
    d.save(p); print(fn,"wc updated",n)
for fn in ["README.txt","04_Documents/Submission_Checklist.txt"]:
    p=os.path.join(PKG,fn); s=open(p,encoding="utf-8",errors="ignore").read(); s=s.replace("12,627","12,724"); open(p,"w",encoding="utf-8").write(s)
XL=os.path.join(PKG,"03_Supplementary","Supplementary_Tables_S1_to_S27.xlsx")
wb=openpyxl.load_workbook(XL); ws=wb["README_Contents"]
n=0
for row in ws.iter_rows(min_row=2):
    c=row[4]
    if isinstance(c.value,str) and "Candidate_Set_1" in c.value:
        c.value=c.value.replace("Candidate_Set_1","the 289-gene candidate set"); n+=1
wb.save(XL); print("README desc replaced",n)
# copy root manuscript copies
import shutil
for fn,rootfn in [("Manuscript_EN_JTM_v18.docx","manuscript_polished_EN_v18.docx"),("Manuscript_ZH_v16.docx","manuscript_polished_ZH_v16.docx")]:
    shutil.copy2(os.path.join(PKG,"01_Manuscript",fn),os.path.join(r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study",rootfn))
print("synced")
