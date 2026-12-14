
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
for i, p in enumerate(d.paragraphs):
    if "Figure S3A" in p.text or "Figure S3E" in p.text:
        print("P%03d [S3]:" % i, p.text[max(0, p.text.find("Figure S3")-120):p.text.find("Figure S3")+120])
print("---- abstract")
for i in range(9, 18):
    print("P%03d:" % i, d.paragraphs[i].text[:200])
