
from docx import Document
d = Document("ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx")
ps = d.paragraphs
print("paras:", len(ps), "images:", len(d.inline_shapes))
for i, p in enumerate(ps):
    t = p.text.strip()
    if t.startswith("Supplementary Figure S12") or t.startswith("Figure S12") or "S1–S12" in t or "S1-S12" in t:
        print(i, "|", t[:160])
