
import re
from docx import Document
ZH="ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"
d=Document(ZH); ps=d.paragraphs
for i,p in enumerate(ps):
    if "六跨膜" in p.text:
        for m in re.finditer(r".{50}六跨膜.{50}", p.text):
            print("P%03d:" % i, m.group(0))
