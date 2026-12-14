
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [48, 93]:
    p = d.paragraphs[i]
    print(f"\n[{i}]", p.text[:300])
    print("   runs with Figure:", [(j,r.text) for j,r in enumerate(p.runs) if "Figure" in r.text])
