
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
ps = d.paragraphs
for i, p in enumerate(ps[:176]):
    if re.search(r"et al\.,\s*20\d\d", p.text) or "[PMID" in p.text or "[[C" in p.text:
        print("P%03d:" % i, p.text[:400])
print("---- bracket oddities")
for i, p in enumerate(ps[:176]):
    for m in re.finditer(r"\[\d[\d,\-]*\]", p.text):
        pre = p.text[max(0,m.start()-8):m.start()]
        if "；" in pre or "，" in pre:
            print(i, "|", p.text[max(0,m.start()-30):m.end()+10])
print("P041 tail:", ps[41].text[-40:])
print("P087 external:", "r = −0.639" in ps[87].text, "| 113:", "113 个人类" in ps[69].text)
