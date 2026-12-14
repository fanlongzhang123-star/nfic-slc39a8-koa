
import re
from docx import Document
pe = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx").paragraphs
t = pe[87].text
i = t.find("external GPL570")
print("EN87:", t[i-40:i+320] if i>0 else "not found")
pz = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
pzps = pz.paragraphs
for j,p in enumerate(pzps):
    if "正文词数" in p.text:
        p.runs[0].text = "正文词数：12,369（英文版正文，Introduction–Conclusions）；图 7 幅；表 7 张；补充图 S1–S12；补充表 S1–S25。"
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
        print("ZH P%03d updated" % j)
        break
pz.save("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
