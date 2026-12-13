import shutil
from docx import Document

def patch(path, pairs):
    doc = Document(path)
    n = 0
    for p in doc.paragraphs:
        for old, new in pairs:
            if old in p.text:
                t = p.text.replace(old, new)
                runs = p.runs
                if runs:
                    runs[0].text = t
                    for r in runs[1:]:
                        r._element.getparent().remove(r._element)
                n += 1
                break
    doc.save(path)
    return n

en = [
    ("This study is computational and uses public data; no new specimens were collected.",
     "The work is computational and uses public data; no new specimens were collected."),
    ("and of the wider candidate panel only S100A9, TFRC, MMP3, MMP1 and COL2A1 were quantified",
     "and besides NFIC only S100A9, TFRC, MMP3, MMP1 and COL2A1 were quantified among the wider candidate panel"),
]
zh = [
    ("本研究为计算研究并使用公开数据，未采集新样本。",
     "本文为计算研究并使用公开数据，未采集新样本。"),
    ("更宽的候选面板中也仅 S100A9、TFRC、MMP3、MMP1 与 COL2A1 可定量",
     "除 NFIC 外，候选面板中仅 S100A9、TFRC、MMP3、MMP1 与 COL2A1 可定量"),
]
print("EN", patch("manuscript_polished_EN_v12.docx", en))
print("ZH", patch("manuscript_polished_ZH_v10.docx", zh))
shutil.copy2("manuscript_polished_EN_v12.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v10.docx", "submission_JTM/01b_Manuscript_ZH.docx")
print("copied")
