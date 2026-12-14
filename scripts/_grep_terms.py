import docx, re, sys
d = docx.Document(sys.argv[1])
pat = re.compile("|".join(sys.argv[2:]), re.I)
for i, p in enumerate(d.paragraphs):
    t = p.text.strip()
    if t and pat.search(t):
        print(f"[{i}] {t[:300]}")
