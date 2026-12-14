
import re
from docx import Document
EN = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
ZH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx"

def fix(path, pairs):
    d = Document(path); ps = d.paragraphs
    for idx, old, new in pairs:
        t = ps[idx].text
        if old not in t:
            print("MISS", path.split("_")[-1], idx, old[:40]); continue
        ps[idx].runs[0].text = t.replace(old, new)
        for r in ps[idx].runs[1:]:
            r._element.getparent().remove(r._element)
    d.save(path)

fix(EN, [(45, " combinations (option_a_deep_analysis.py).", " combinations.")])
fix(ZH, [
    (45, "（coloc.abf；[39]；option_a_deep_analysis.py）", "（coloc.abf [39]）"),
    (22, "Kim 等人（2014；PMID: 24529376）", "Kim 等人 [4]"),
    (131, "Kim 等人（2014；PMID: 24529376）", "Kim 等人 [4]"),
    (104, "Kim 等人 2014  [4]确立", "Kim 等人 [4] 确立"),
    (41, "[27-29,32]", "[27-32]"),
])
print("done")
