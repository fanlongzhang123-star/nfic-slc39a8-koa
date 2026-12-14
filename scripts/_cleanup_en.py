
import re
from docx import Document
P = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(P); ps = d.paragraphs
END = next(i for i,p in enumerate(ps) if p.text.strip()=="References")

def setp(i, t):
    p = ps[i]
    p.runs[0].text = t
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)

# move trailing citation outside parentheses
n = 0
for i in range(END):
    t = ps[i].text
    if not t or "[" not in t: continue
    nt = re.sub(r"[;,]\s*(\[[\d,\-]+\])\)", r") \1", t)
    if nt != t:
        setp(i, nt); n += 1
print("paren fixes:", n)

# residual GSE104782 in perturbation sentence
t104 = ps[104].text
if "In GSE104782, GSE104795" in t104:
    setp(104, t104.replace("In GSE104782, GSE104795", "In GSE104795"))
    print("fixed P104 dataset")

d.save(P)

# recount and set word count
d2 = Document(P); ps2 = d2.paragraphs
def wc(t): return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*", t))
main = wc(" ".join(p.text for p in ps2[19:151]))
print("main words:", main)
ps2[5].runs[0].text = ("Word count (main text): {:,}; Figures: 7; Tables: 7; Supplementary Figures: S1\u2013S12; Supplementary Tables: S1\u2013S25.".format(main))
for r in ps2[5].runs[1:]:
    r._element.getparent().remove(r._element)
d2.save(P)
print("P005:", Document(P).paragraphs[5].text)
