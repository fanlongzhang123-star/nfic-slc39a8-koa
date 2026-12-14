
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
p = r"C:\Users\12137\Desktop\新建 DOCX 文档.docx"
d = docx.Document(p)
for i, para in enumerate(d.paragraphs):
    t = para.text.strip()
    if t:
        print(f"\n[{i}] {t}")
print("\n=== TABLE ===")
for ti, tb in enumerate(d.tables):
    print(f"-- table {ti}: {len(tb.rows)}x{len(tb.columns)}")
    for row in tb.rows:
        print(" | ".join(c.text.strip().replace("\n"," ")[:80] for c in row.cells))
