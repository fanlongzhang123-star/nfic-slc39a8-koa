
from docx import Document
d = Document("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
ps = d.paragraphs
for i in (27, 32, 34, 35, 37, 45, 57, 69, 92, 104, 106):
    t = ps[i].text
    import re
    for m in re.finditer(r"\[[\d,\-]+\]", t):
        s = max(0, m.start()-70); e = min(len(t), m.end()+40)
        print("P%03d ... %s ..." % (i, t[s:e]))
    print("-----")
