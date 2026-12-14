
from docx import Document
P = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(P); ps = d.paragraphs
p = ps[41]
assert "[27-29,32]" in p.text, p.text[-120:]
p.runs[0].text = p.text.replace("[27-29,32]", "[27-32]")
for r in p.runs[1:]:
    r._element.getparent().remove(r._element)
d.save(P)
print("repaired:", p.text[-80:])
