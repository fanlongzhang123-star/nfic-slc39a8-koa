
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [129, 145]:
    print(f"\n[{i}] {d.paragraphs[i].text[:1200]}")
