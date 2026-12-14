import docx, sys
d = docx.Document(sys.argv[1])
for ti, t in enumerate(d.tables):
    if len(t.rows) != 8:
        continue
    print("TABLE", ti, len(t.rows), "x", len(t.columns))
    for r in t.rows:
        print(" | ".join(c.text.strip()[:70] for c in r.cells))
