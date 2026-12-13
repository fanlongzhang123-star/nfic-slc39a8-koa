import shutil
from docx import Document

def patch(path, pairs, tables=False):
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
                break
    if tables:
        for t in d.tables:
            for row in t.rows:
                for cell in row.cells:
                    for p in cell.paragraphs:
                        for a, b in pairs:
                            if a in p.text:
                                txt = p.text.replace(a, b)
                                runs = p.runs
                                if runs:
                                    runs[0].text = txt
                                    for r in runs[1:]:
                                        r._element.getparent().remove(r._element)
                                n += 1
    d.save(path)
    return n

en = [
 ("the 95% CI excluded causal odds ratios above 1.03", "the 95% CI excluded causal odds ratios above 1.04"),
 ("The 95% CI still excluded causal odds ratios above 1.029, and with 38 instruments",
  "The fixed-effect 95% CI excluded causal odds ratios above 1.029; under random effects the bound widened to 1.040, and with 38 instruments"),
 ("excludes OR > 1.03", "excludes OR > 1.04"),
]
zh = [
 ("其 95% 置信区间可排除大于 1.03 的因果优势比", "其 95% 置信区间可排除大于 1.04 的因果优势比"),
 ("其 95% CI 可排除大于 1.029 的因果优势比", "固定效应 95% CI 可排除大于 1.029 的因果优势比，随机效应下界放宽至 1.040；"),
 ("可排除 OR > 1.03", "可排除 OR > 1.04"),
]
print("EN", patch("manuscript_polished_EN_v14.docx", en, tables=True))
print("ZH", patch("manuscript_polished_ZH_v12.docx", zh, tables=True))
shutil.copy2("manuscript_polished_EN_v14.docx", "submission_package/01_Manuscript/Manuscript_EN_JTM_v14.docx")
shutil.copy2("manuscript_polished_ZH_v12.docx", "submission_package/01_Manuscript/Manuscript_ZH_v12.docx")
shutil.copy2("manuscript_polished_EN_v14.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v12.docx", "submission_JTM/01b_Manuscript_ZH.docx")
print("recopied")
