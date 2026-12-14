
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    print("\n#####", f, "paras", len(d.paragraphs))
    for i in range(138, 147):
        t = d.paragraphs[i].text.strip()
        if t: print(f"[{i}] {t[:260]}")
