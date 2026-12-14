
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document("manuscript_polished_EN_v11.docx")
for i in [81,82,88,93,106,117]:
    t = d.paragraphs[i].text
    for tag in ["Figure S9A","Figure 6A","Figure 6B","Figure 6C","Figure 6D","Figure 7","Figure 3D"]:
        if tag in t:
            k = t.find(tag)
            print(f"[{i}] ...{t[max(0,k-70):k+60]}...")
    print()
