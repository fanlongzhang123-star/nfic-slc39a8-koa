
import re
from collections import Counter
from docx import Document

d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
paras = [p.text for p in d.paragraphs]

body = paras[:178]           # up to References
refs = paras[178:]

pat_paren = re.compile(r"\(([^()]*?(?:19|20)\d{2}[^()]*?)\)")
items = Counter()
for pi, t in enumerate(body):
    for m in pat_paren.finditer(t):
        seg = m.group(1)
        for part in seg.split(";"):
            part = part.strip()
            if re.search(r"(19|20)\d{2}", part) and re.search(r"[A-Za-z]{3,}", part):
                items[part] += 1
# inline author (year) form
pat_inline = re.compile(r"([A-Z][A-Za-z\u00c0-\u024f\-]+(?: et al\.| and [A-Z][A-Za-z\-]+)?)\s*\(((?:19|20)\d{2}[^()]*)\)")
for m in pat_inline.finditer("\n".join(body)):
    items[m.group(1) + " (" + m.group(2) + ")"] += 1

print("unique citation items:", len(items))
for k, v in sorted(items.items(), key=lambda x: -x[1]):
    print(f"{v:3d}  {k}")
