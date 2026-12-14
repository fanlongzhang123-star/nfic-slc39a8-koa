
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i,p in enumerate(d.paragraphs):
    t = p.text
    if "Tasquinimod" in t and any(k in t.lower() for k in ["trial","phase","pharmacokin","clinical","toxicit","intra-articular","delivery"]):
        print(f"[{i}] {t[:400]}\n")
