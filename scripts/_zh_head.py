
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
ps = d.paragraphs
print("n:", len(ps))
for i in range(168, 182):
    print(i, "|", ps[i].text[:80])
