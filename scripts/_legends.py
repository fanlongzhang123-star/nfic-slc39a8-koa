
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in list(range(134,144)) + [79,80,81,82,86,92,95,106]:
    t = d.paragraphs[i].text.strip()
    if t: print(f"\n[{i}] {t[:900]}")
