
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
import docx
d = docx.Document(sys.argv[1])
terms = sys.argv[2].split("|")
for term in terms:
    print(f"\n===== {term} =====")
    for i,p in enumerate(d.paragraphs):
        t = p.text
        for m in re.finditer(re.escape(term), t, re.I):
            s = max(0, m.start()-160); e = min(len(t), m.end()+200)
            print(f"[{i}] ...{t[s:e]}...")
    for ti,tb in enumerate(d.tables):
        for r in tb.rows:
            for c in r.cells:
                if term.lower() in c.text.lower():
                    print(f"TABLE{ti}: {c.text[:200]}")
