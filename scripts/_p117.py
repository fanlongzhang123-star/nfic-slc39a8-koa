
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f, old, new in [("manuscript_polished_EN_v11.docx","Figure 3D","Figure 3D,E"),
                    ("submission_JTM/01_Manuscript_EN_JTM.docx","Figure 3D","Figure 3D,E"),
                    ("manuscript_polished_ZH_v9.docx","图 3D","图 3D、E"),
                    ("submission_JTM/01b_Manuscript_ZH.docx","图 3D","图 3D、E")]:
    d = docx.Document(f)
    done = False
    for r in d.paragraphs[117].runs:
        if r.text == old:
            r.text = new; done = True
    d.save(f)
    print(f, done)
