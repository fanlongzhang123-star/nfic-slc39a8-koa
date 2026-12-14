
import re
from docx import Document
EN = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
ZH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx"

def scan(path):
    d = Document(path); out = []
    for i, p in enumerate(d.paragraphs):
        for m in re.finditer(r"\((?:19|20)\d{2}[^)]{0,40}\)\s*\[\d[\d,\-]*\]", p.text):
            out.append((i, m.group(0)))
        for m in re.finditer(r"\uff08\[\d[\d,\-]*\][^\uff09]{0,40}\uff09", p.text):
            out.append((i, m.group(0)))
    return out

print("EN artifacts:", scan(EN))
print("ZH artifacts:", scan(ZH))

d = Document(EN); ps = d.paragraphs
n = 0
for i, p in enumerate(ps[:176]):
    t = p.text
    nt = re.sub(r"(Kim et al\.) \((?:2014);? ?(?:PMID: \d+)?\) \[\d+\]", r"\1 [4]", t)
    nt = re.sub(r"(Sakaue et al\.) \((?:2021)\) \[(\d+)\]", r"\1 [\2]", nt)
    if nt != t:
        ps[i].runs[0].text = nt
        for r in ps[i].runs[1:]: r._element.getparent().remove(r._element)
        n += 1
d.save(EN)
print("EN paragraphs fixed:", n)

dz = Document(ZH); pz = dz.paragraphs
t = pz[131].text
if "（[49]，2017 [PMID: 28742830]）" in t:
    pz[131].runs[0].text = t.replace("（[49]，2017 [PMID: 28742830]）", "[49,50]")
    for r in pz[131].runs[1:]: r._element.getparent().remove(r._element)
    dz.save(ZH)
    print("ZH P131 fixed")
else:
    print("ZH pattern not found:", t[t.find("Zn2+"):t.find("Zn2+")+80])
