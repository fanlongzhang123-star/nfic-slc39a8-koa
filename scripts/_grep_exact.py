import docx, sys
d = docx.Document(sys.argv[1])
needles = sys.argv[2:]
for i, p in enumerate(d.paragraphs):
    t = p.text
    for n in needles:
        if n in t:
            print(i, n, "|", t[:200])
            break
