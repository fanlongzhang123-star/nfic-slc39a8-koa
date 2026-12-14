
import re
from docx import Document
P = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(P); ps = d.paragraphs
last = "54. Sternberg C, Armstrong A, Pili R, Ng S, Huddart R, Agarwal N, et al. Randomized, double-blind, placebo-controlled phase III study of tasquinimod in men with metastatic castration-resistant prostate cancer. Journal of Clinical Oncology. 2016;34(22):2636\u20132643. doi:10.1200/JCO.2016.66.9697. PMID: 27298414."
if not ps[-1].text.startswith("54. "):
    newp = d.add_paragraph(last)
    # copy style of previous ref paragraph
    newp.style = ps[-2].style
d.save(P)

d2 = Document(P); ps2 = d2.paragraphs
def wc(t): return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*", t))
main = wc(" ".join(p.text for p in ps2[19:151]))
print("main words:", main)
print("refs:", sum(1 for p in ps2 if re.match(r"^\d+\.\s", p.text.strip())))
print("last:", ps2[-1].text[:90])
# sanity: double brackets, empty brackets, stray markers
issues = []
for i, p in enumerate(ps2):
    t = p.text
    for bad in ["[[]]", "[,", ",]", "[[", "]]", "()", "[ ]", "  "]:
        if bad in t:
            issues.append((i, bad, t[:90]))
print("format issues:", issues[:10])
