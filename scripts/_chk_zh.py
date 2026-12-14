
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
ps = d.paragraphs
print("n paras:", len(ps))
for i in (15, 20, 28, 41, 69, 87, 89, 104, 122, 157, 163):
    print("P%03d:" % i, ps[i].text[:300])
    print()
print("residual author-year:", sum(1 for p in ps[:176] if re.search(r"et al\.,\s*20\d\d", p.text) or "[PMID" in p.text))
print("refs:", sum(1 for p in ps if re.match(r"^\d+\.\s", p.text.strip())))
print("last ref:", ps[-1].text[:90])
