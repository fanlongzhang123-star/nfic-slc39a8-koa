import shutil, os
from docx import Document
SRC = "supplementary_materials/Supplementary_Information_OptionA_RA_KOA.docx"
doc = Document(SRC)
ps = doc.paragraphs
def find(sub, start=0):
    for i in range(start, len(ps)):
        if sub in ps[i].text:
            return i
    raise KeyError(sub)
i_note = find("Human OA cartilage single-cell data (GSE104782")
i_s10cap = find("Figure S10.")
note = ps[i_note]._p
cap = ps[i_s10cap]._p
cap.addnext(note)
doc.save(SRC)
shutil.copy2(SRC, os.path.join("submission_JTM", "03_Supplementary", os.path.basename(SRC)))
print("moved note")
