import shutil
from docx import Document
d = Document("manuscript_polished_ZH_v12.docx")
old = "其 95% 置信区间可排除大于 1.029 的因果优势比；"
new = "固定效应 95% CI 可排除大于 1.029 的因果优势比，随机效应下界放宽至 1.040；"
n = 0
for p in d.paragraphs:
    if old in p.text:
        t = p.text.replace(old, new)
        runs = p.runs
        if runs:
            runs[0].text = t
            for r in runs[1:]:
                r._element.getparent().remove(r._element)
        n += 1
d.save("manuscript_polished_ZH_v12.docx")
shutil.copy2("manuscript_polished_ZH_v12.docx", "submission_package/01_Manuscript/Manuscript_ZH_v12.docx")
shutil.copy2("manuscript_polished_ZH_v12.docx", "submission_JTM/01b_Manuscript_ZH.docx")
print("patched", n)
