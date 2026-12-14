
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
bad = []
for i, p in enumerate(d.paragraphs):
    t = p.text.strip()
    if len(t) < 40: continue
    letters = sum(1 for ch in t if ch.isascii() and ch.isalpha())
    cjk = sum(1 for ch in t if "\u4e00" <= ch <= "\u9fff")
    if cjk == 0:
        bad.append((i, round(letters / max(len(t),1), 2), t[:160]))
print("paragraphs with no CJK (len>=40):", len(bad))
for b in bad[:20]: print(b)
# ASCII hyphen-minus used as minus sign
hy = [(i, p.text[:120]) for i, p in enumerate(d.paragraphs) if re.search(r"(?<=[0-9A-Za-z\)])\-[0-9]", p.text)]
print("\nASCII-minus contexts:", len(hy))
for h in hy[:15]: print(h[0], h[1])
