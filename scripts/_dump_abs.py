
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
for i in (11, 13, 15, 17):
    print("P%03d:" % i, d.paragraphs[i].text)
    print()
