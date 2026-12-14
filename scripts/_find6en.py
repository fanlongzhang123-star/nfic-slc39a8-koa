
import re
from docx import Document
EN="ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH="ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"
de=Document(EN); dz=Document(ZH)
print("EN136:", de.paragraphs[136].text[:200])
for i,p in enumerate(de.paragraphs):
    if "6-TM" in p.text or "six-TM" in p.text:
        print("EN six-TM at P%03d: %s" % (i, p.text[:160]))
