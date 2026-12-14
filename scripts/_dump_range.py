import docx, sys
p, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
d = docx.Document(p)
for i, para in enumerate(d.paragraphs):
    if a <= i <= b and para.text.strip():
        print(f"[{i}] {para.text.strip()}")
