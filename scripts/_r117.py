
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    p = d.paragraphs[117]
    hits = [(j, r.text) for j, r in enumerate(p.runs) if "3D" in r.text]
    print(f, hits)
