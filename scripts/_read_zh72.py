
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx")
t = d.paragraphs[72].text
i = t.find("CD44")
print(repr(t[max(0,i-160):i+80]))
