
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
ps = d.paragraphs
start = next(i for i,p in enumerate(ps) if p.text.strip()=="References")
print("n paras:", len(ps), "refs start:", start)
for i in range(len(ps)-4, len(ps)):
    print(i, "|", ps[i].text[:160])
print("--- citations sanity")
import re
bad = [ (i,p.text[:80]) for i,p in enumerate(ps[:start]) if "et al., 20" in p.text or "[PMID" in p.text]
print("residual author-year:", len(bad))
for b in bad[:5]: print(b)
