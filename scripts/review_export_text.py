
import sys, json
from docx import Document

def export(path, out):
    d = Document(path)
    with open(out, "w", encoding="utf-8") as f:
        for i, p in enumerate(d.paragraphs):
            st = p.style.name if p.style is not None else ""
            f.write("[%03d|%s] %s\n" % (i, st, p.text))
        f.write("\n\n===== TABLES =====\n")
        for ti, tb in enumerate(d.tables):
            f.write("\n--- TABLE %d (%d rows x %d cols) ---\n" % (ti, len(tb.rows), len(tb.columns)))
            for r in tb.rows:
                cells = []
                seen = set()
                for c in r.cells:
                    if id(c._tc) in seen: continue
                    seen.add(id(c._tc))
                    cells.append(c.text.replace("\n"," ").strip())
                f.write(" || ".join(cells) + "\n")
    print("wrote", out, len(d.paragraphs), "paras", len(d.tables), "tables")

export(sys.argv[1], sys.argv[2])
