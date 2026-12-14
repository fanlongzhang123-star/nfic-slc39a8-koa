
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
for i, p in enumerate(d.paragraphs[:176]):
    if "Ishigaki" in p.text or "Table 2;" in p.text:
        print("P%03d:" % i, p.text[:600])
        print()
