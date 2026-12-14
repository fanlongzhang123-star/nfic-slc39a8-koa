
from docx import Document
ZH="ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"
d=Document(ZH)
hits=[(i,p.text) for i,p in enumerate(d.paragraphs) if "六跨膜" in p.text]
print("hits:", len(hits))
for i,t in hits:
    j=t.find("六跨膜")
    print("P%03d ..." % i, t[max(0,j-60):j+60])
