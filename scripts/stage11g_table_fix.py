import shutil
from docx import Document

MAP = [
    ("IL-1beta", "IL-1β"),
    ("2 x 20 ns", "2 × 20 ns"),
    ("OR 1.007 (0.986-1.029)", "OR 1.007 (0.986–1.029)"),
    ("null P = 0.17-0.20", "null P = 0.17–0.20"),
    ("Nfic -0.45", "Nfic −0.45"),
    ("log2 -0.34", "log2 −0.34"),
]
def fix(path):
    d = Document(path)
    n = 0
    for t in d.tables:
        for row in t.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    txt = p.text
                    new = txt
                    for a, b in MAP:
                        new = new.replace(a, b)
                    if new != txt:
                        runs = p.runs
                        if runs:
                            runs[0].text = new
                            for r in runs[1:]:
                                r._element.getparent().remove(r._element)
                        n += 1
    d.save(path)
    return n
print("EN", fix("manuscript_polished_EN_v12.docx"))
print("ZH", fix("manuscript_polished_ZH_v10.docx"))
shutil.copy2("manuscript_polished_EN_v12.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v10.docx", "submission_JTM/01b_Manuscript_ZH.docx")
print("copied")
