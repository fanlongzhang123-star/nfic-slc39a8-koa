import os,re
from docx import Document
PKG=r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study\submission_package"
for fn in ["Manuscript_EN_JTM_v20.docx","Manuscript_ZH_v18.docx"]:
    p=os.path.join(PKG,"01_Manuscript",fn); d=Document(p); n=0
    for par in d.paragraphs[:12]:
        for r in par.runs:
            if "12,791" in r.text: r.text=r.text.replace("12,791","12,928"); n+=1
    d.save(p); print(fn,"wc updates",n)
p=os.path.join(PKG,"03_Supplementary","Supplementary_Information.docx"); d=Document(p); n=0
for par in d.paragraphs:
    for r in par.runs:
        if "Manuscript_EN_JTM_v19.docx" in r.text or "Manuscript_ZH_v17.docx" in r.text:
            r.text=r.text.replace("Manuscript_EN_JTM_v19.docx","Manuscript_EN_JTM_v20.docx").replace("Manuscript_ZH_v17.docx","Manuscript_ZH_v18.docx"); n+=1
d.save(p); print("SI companion updates",n)
