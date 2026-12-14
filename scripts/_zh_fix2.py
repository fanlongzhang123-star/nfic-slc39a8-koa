
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_ZH_v9.docx","submission_JTM/01b_Manuscript_ZH.docx"]:
    d = docx.Document(f); a = b = False
    for r in d.paragraphs[48].runs:
        if r.text == "附图 7":
            r.text = "附图 S4"; a = True
    for r in d.paragraphs[93].runs:
        if r.text == "附图 S4":
            r.text = "图 7 与附图 S4"; b = True
    d.save(f); print(f, a, b)
