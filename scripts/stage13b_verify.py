import os, glob, shutil
from docx import Document

pkg = "submission_package"
for root, dirs, files in os.walk(pkg):
    for f in sorted(files):
        p = os.path.join(root, f)
        print(f"{p} | {round(os.path.getsize(p)/1024)}k")

for name in ["manuscript_polished_EN_v13.docx", "manuscript_polished_ZH_v11.docx"]:
    d = Document(name)
    print(name, "paras", len(d.paragraphs), "tables", len(d.tables))

# refresh working submission copies too
shutil.copy2("manuscript_polished_EN_v13.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v11.docx", "submission_JTM/01b_Manuscript_ZH.docx")
print("working copies updated")
