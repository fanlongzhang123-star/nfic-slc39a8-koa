
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
terms = re.compile(r"vestibule|entrance|intracellular|extracellular|224|gate|pore", re.I)
for i,p in enumerate(d.paragraphs):
    t = p.text.strip()
    if t and terms.search(t):
        print(f"\n[{i}] {t}")
