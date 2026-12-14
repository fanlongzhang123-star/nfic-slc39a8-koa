
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    for i,p in enumerate(d.paragraphs):
        if "2.03" in p.text:
            print(f, i, [(j, r.text) for j, r in enumerate(p.runs) if "2.03" in r.text or "RMSD" in r.text])
