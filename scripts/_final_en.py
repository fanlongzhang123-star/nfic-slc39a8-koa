
import re
from docx import Document
P = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(P); ps = d.paragraphs
def wc(t): return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*", t))
main = wc(" ".join(p.text for p in ps[19:151]))
print("main words:", main)
ps[5].runs[0].text = "Word count (main text): {:,}; Figures: 7; Tables: 7; Supplementary Figures: S1\u2013S12; Supplementary Tables: S1\u2013S25.".format(main)
for r in ps[5].runs[1:]: r._element.getparent().remove(r._element)
d.save(P)
d = Document(P); ps = d.paragraphs
print("P005:", ps[5].text)
checks = {
 "113-gene": "113-gene human DoRothEA" in ps[69].text,
 "six worsening": "only six worsening" in ps[111].text,
 "HEXPH defined": "HExxH-type zinc-binding motif" in ps[93].text,
 "1.04 bound": "random-effects bound 1.04" in ps[122].text,
 "external r": "-0.639" in ps[87].text,
 "G82107 delta": "Δz = 0.71" in ps[89].text,
 "no GSE104782 perturb": "GSE104782" not in ps[52].text and "GSE104782" not in ps[104].text,
 "authors 4": "Author 4" in ps[163].text,
 "refs count": sum(1 for p in ps if re.match(r"^\d+\.\s", p.text.strip())),
}
print(checks)
