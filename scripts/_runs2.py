
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [81,82,88,93,117,125,138,139,140,141,142,143]:
    p = d.paragraphs[i]
    print(f"[{i}] runs={len(p.runs)} :: " + " | ".join(f"{j}:{r.text[:40]!r}" for j,r in enumerate(p.runs[:6])))
