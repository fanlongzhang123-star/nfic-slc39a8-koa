
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
p = r"C:\Users\12137\Desktop\新建 DOCX 文档.docx"
d = docx.Document(p)
print("paras", len(d.paragraphs), "tables", len(d.tables), "shapes", len(d.inline_shapes), "sections", len(d.sections))
for i, para in enumerate(d.paragraphs):
    t = para.text.strip()
    img = "graphicData" in para._p.xml
    if t or img:
        print(f"[{i}]<{para.style.name}>{' [IMG]' if img else ''} {t[:110]}")
