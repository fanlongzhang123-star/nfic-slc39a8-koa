import shutil
from docx import Document

def sub_all(path, pairs):
    d = Document(path); n = 0
    for p in d.paragraphs:
        for a, b in pairs:
            if a in p.text:
                t = p.text.replace(a, b)
                runs = p.runs
                if runs:
                    runs[0].text = t
                    for r in runs[1:]:
                        r._element.getparent().remove(r._element)
                n += 1
    d.save(path)
    return n

print("EN fixes", sub_all("manuscript_polished_EN_v13.docx", [("IL-1beta", "IL-1\u03b2")]))
print("ZH fixes", sub_all("manuscript_polished_ZH_v11.docx", [
    ("以下局限性必须明确指出：", "以下边界是量化的，每一条同时也定义了检验模型的实验："),
]))
shutil.copy2("manuscript_polished_EN_v13.docx", "submission_package/01_Manuscript/Manuscript_EN_JTM_v13.docx")
shutil.copy2("manuscript_polished_ZH_v11.docx", "submission_package/01_Manuscript/Manuscript_ZH_v11.docx")
shutil.copy2("manuscript_polished_EN_v13.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v11.docx", "submission_JTM/01b_Manuscript_ZH.docx")
print("recopied")
