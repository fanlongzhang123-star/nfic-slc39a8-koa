
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [28,29,30,31,32,61,62,63,64,65,128]:
    print(f"\n[{i}] {d.paragraphs[i].text[:900]}")
