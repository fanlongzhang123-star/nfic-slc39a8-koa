
import sys, docx
sys.stdout.reconfigure(encoding="utf-8")
for a,b in [("manuscript_polished_EN_v11.docx","submission_JTM/01_Manuscript_EN_JTM.docx"),
            ("manuscript_polished_ZH_v9.docx","submission_JTM/01b_Manuscript_ZH.docx")]:
    da, db = docx.Document(a), docx.Document(b)
    ta = [p.text for p in da.paragraphs]; tb = [p.text for p in db.paragraphs]
    same_text = ta == tb
    same_img = (round(da.inline_shapes[0].width.cm,2) == round(db.inline_shapes[0].width.cm,2))
    print(a.split('/')[-1], "text_equal:", same_text, "img_equal:", same_img, "tables:", len(da.tables), len(db.tables))
