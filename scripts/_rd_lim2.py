
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [130,131,132]:
    t = d.paragraphs[i].text
    print(f"\n[{i}] {t[:700]}")
