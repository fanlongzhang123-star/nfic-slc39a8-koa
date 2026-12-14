
import re
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
ps = d.paragraphs
END = next(i for i,p in enumerate(ps) if p.text.strip()=="References")
tok = re.compile(r"\[(\d[\d,\-]*)\]")
rows = []
for i in range(END):
    t = ps[i].text
    for m in tok.finditer(t):
        pre = t[max(0,m.start()-10):m.start()]
        post = t[m.end():m.end()+6]
        if re.search(r"[;,] $", pre) or post.startswith(")") or pre.endswith("("):
            rows.append((i, pre + m.group(0) + post))
print("suspicious contexts:", len(rows))
for r in rows[:30]:
    print(r[0], "|", r[1])
