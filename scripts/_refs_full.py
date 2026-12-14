
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
paras = [p.text for p in d.paragraphs]
refs = [t.strip() for t in paras[178:] if re.match(r"^\d+\.\s", t.strip())]
for i in [0, 3, 10, 13, 24, 40, 45, 49, 50, 51, 52]:
    print("-----", refs[i])
