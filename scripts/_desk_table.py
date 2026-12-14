
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
p = r"C:\Users\12137\Desktop\新建 DOCX 文档.docx"
d = docx.Document(p)
tb = d.tables[0]
for r_i, row in enumerate(tb.rows):
    print(f"\n===== ROW {r_i} =====")
    for c_i, c in enumerate(row.cells):
        print(f"-- col{c_i}: {c.text.strip()}")
