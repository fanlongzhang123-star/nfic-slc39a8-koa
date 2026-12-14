
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document(sys.argv[1])
want = [int(x) for x in sys.argv[2].split(",")]
for i in want:
    p = d.paragraphs[i]
    print(f"\n### [{i}] {p.style.name}\n{p.text.strip()}")
