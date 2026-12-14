
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
for f in ["manuscript_polished_EN_v11.docx","manuscript_polished_ZH_v9.docx"]:
    d = docx.Document(f)
    for i,p in enumerate(d.paragraphs):
        t = p.text
        if ("Both trajectories" in t or "两条轨迹" in t):
            print(f, i, "...", t[-160:])
