
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx",
          "submission_JTM/01_Manuscript_EN_JTM.docx","submission_JTM/01b_Manuscript_ZH.docx"]:
    d = docx.Document(f)
    txt = "\n".join(p.text for p in d.paragraphs)
    print(f, "| paras", len(d.paragraphs), "| img", len(d.inline_shapes), "| tables", len(d.tables),
          "| Fig7 legend", ("Figure 7." in txt or "图 7." in txt),
          "| S10", ("Figure S10" in txt or "图 S10" in txt),
          "| cites Fig7", (txt.count("Figure 7") or txt.count("图 7")))
