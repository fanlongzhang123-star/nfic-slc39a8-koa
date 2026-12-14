
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
ps = d.paragraphs
print("n paras:", len(ps))
for i in (5, 15, 35, 47, 52, 69, 87, 89, 91, 93, 104, 110, 111, 122, 132, 157, 163, 173, 176, 177):
    print("===== P%03d =====" % i)
    print(ps[i].text[:1400])
