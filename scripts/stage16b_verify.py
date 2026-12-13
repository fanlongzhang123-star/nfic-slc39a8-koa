import os, shutil, docx
for f in ["manuscript_polished_EN_v15.docx", "manuscript_polished_ZH_v13.docx"]:
    d = docx.Document(f)
    print(f, "| paras", len(d.paragraphs), "| tables", len(d.tables))
    print("  ", d.paragraphs[0].text)
ck = [p.text for p in docx.Document("submission_package/01_Manuscript/Manuscript_EN_JTM_v15.docx").paragraphs if "Word count" in p.text]
print("counts:", ck)
lt = [p.text for p in docx.Document("submission_package/04_Documents/Cover_Letter_JTM.docx").paragraphs if p.text.startswith("We submit")][0]
print("letter:", lt[:200])
for f in ["manuscript_polished_EN_v14.docx", "manuscript_polished_ZH_v12.docx"]:
    if os.path.exists(f):
        shutil.move(f, os.path.join("_versions", f))
print("archived")
print(sorted(os.listdir("submission_package/01_Manuscript")))
