
import re
from docx import Document
PATH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(PATH); ps = d.paragraphs
def rep_para(idx, new):
    p = ps[idx]; p.runs[0].text = new
    for r in p.runs[1:]: r._element.getparent().remove(r._element)
def wc(t): return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*", t))
p11 = ps[11].text.replace("arising in chronically inflamed joints", "in chronically inflamed joints")
p13 = ps[13].text.replace("datasets separated the arms", "datasets separated them")
p15 = (ps[15].text
       .replace("(\u22652 contacts in 38%/16% of frames)", "(38%/16% of frames)")
       .replace("on primary KOA (OR = 1.007", "on KOA (OR = 1.007"))
rep_para(11, p11); rep_para(13, p13); rep_para(15, p15)
d.save(PATH)
d2 = Document(PATH)
print("abstract words:", wc(" ".join(p.text for p in d2.paragraphs[10:18])))
print("main words:", wc(" ".join(p.text for p in d2.paragraphs[19:151])))
