import shutil, os
pairs = [
    ("manuscript_polished_EN_v12.docx", "submission_JTM/01_Manuscript_EN_JTM.docx"),
    ("manuscript_polished_ZH_v10.docx", "submission_JTM/01b_Manuscript_ZH.docx"),
]
for s, d in pairs:
    shutil.copy2(s, d)
    print("copied", d, os.path.getsize(d))
