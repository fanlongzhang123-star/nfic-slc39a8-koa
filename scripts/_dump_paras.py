
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document(sys.argv[1])
out = []
out.append(f"FILE {sys.argv[1]} paras={len(d.paragraphs)} tables={len(d.tables)} shapes={len(d.inline_shapes)}")
for i,p in enumerate(d.paragraphs):
    t = p.text.strip()
    if t:
        out.append(f"{i}|{p.style.name}|{t[:100]}")
sys.stdout.write("\n".join(out))
