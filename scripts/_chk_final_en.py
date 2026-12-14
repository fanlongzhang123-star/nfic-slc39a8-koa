
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
ps = d.paragraphs
for i in (5, 20, 28, 41, 69, 87, 89, 104, 157, 163):
    print("P%03d:" % i, ps[i].text[:520])
    print()
print("=== refs 1-10, 52-54")
import re
start = next(i for i,p in enumerate(ps) if p.text.strip()=="References")
refs = [p.text for p in ps[start+1:] if re.match(r"^\d+\.\s", p.text.strip())]
for t in refs[:10]:
    print(t[:150])
print("...")
for t in refs[-3:]:
    print(t[:150])
print("n refs:", len(refs))
