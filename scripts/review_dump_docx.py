
import sys, json, re
from docx import Document
from docx.shared import Pt

def dump(path):
    d = Document(path)
    paras = []
    for i, p in enumerate(d.paragraphs):
        t = p.text
        st = p.style.name if p.style is not None else ""
        paras.append({"i": i, "style": st, "text": t})
    tables = []
    for ti, tb in enumerate(d.tables):
        rows = []
        for r in tb.rows:
            rows.append([c.text.strip() for c in r.cells])
        tables.append(rows)
    # sections headers/footers
    hf = []
    for si, sec in enumerate(d.sections):
        h = " | ".join(p.text for p in sec.header.paragraphs if p.text.strip())
        f = " | ".join(p.text for p in sec.footer.paragraphs if p.text.strip())
        hf.append({"section": si, "header": h, "footer": f})
    core = d.core_properties
    return {"path": path, "n_paras": len(paras), "paras": paras, "tables": tables,
            "hf": hf, "n_images": len(d.inline_shapes),
            "title": core.title, "subject": core.subject, "author": core.author,
            "comments": core.comments, "keywords": core.keywords}

if __name__ == "__main__":
    outpath = sys.argv[1]
    out = {}
    for p in sys.argv[2:]:
        out[p] = dump(p)
    with open(outpath, "w", encoding="utf-8") as f:
        f.write(json.dumps(out, ensure_ascii=False))
    print("ok", len(out))
