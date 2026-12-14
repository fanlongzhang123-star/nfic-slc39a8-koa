
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_ZH_v9.docx")
for i in range(136, 148):
    t = d.paragraphs[i].text.strip()
    if t: print(f"\n[{i}] {t[:700]}")
