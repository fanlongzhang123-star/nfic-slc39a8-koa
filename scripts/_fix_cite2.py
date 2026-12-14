
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f, is_zh in [("manuscript_polished_EN_v11.docx", False), ("submission_JTM/01_Manuscript_EN_JTM.docx", False),
                 ("manuscript_polished_ZH_v9.docx", True), ("submission_JTM/01b_Manuscript_ZH.docx", True)]:
    d = docx.Document(f)
    old7 = "图 7" if is_zh else "Figure 7"
    oldS4 = "图 S4" if is_zh else "Figure S4"
    newS4 = "图 S4" if is_zh else "Figure S4"
    new93 = "图 7 与图 S4" if is_zh else "Figure 7 and Figure S4"
    a = b = False
    for r in d.paragraphs[48].runs:
        if r.text == old7:
            r.text = newS4; a = True
    for r in d.paragraphs[93].runs:
        if r.text == oldS4:
            r.text = new93; b = True
    d.save(f)
    print(f, "p48", a, "p93", b)
