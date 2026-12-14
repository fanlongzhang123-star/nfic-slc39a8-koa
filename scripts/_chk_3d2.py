
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    for i,p in enumerate(d.paragraphs):
        t = p.text
        for tag in ["Figure 3D","图 3D"]:
            if tag in t:
                k = t.find(tag)
                print(f, i, "...", t[max(0,k-60):k+40].replace("\n"," "))
