
from docx import Document
doc = Document("ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx")
P = doc.paragraphs
full = "\n".join(p.text for p in P)
print("P086 tail:", P[86].text[-260:])
print("P090 head:", P[90].text[:200])
print("has '160 per donor':", "160 per donor" in full)
print("has 'relocated':", "relocated" in full)
print("has 'previous version':", "previous version" in full)
print("has 'sqrt{s^2':", "sqrt{s^2" in full)
print("has 'union Reactome Cell Cycle, Cell Cycle':", "union Reactome Cell Cycle, Cell Cycle" in full)
print("has 'OpenMM 8.6.1':", "OpenMM 8.6.1" in full)
print("has 'subsampled to':", "subsampled to ≤3,000 cells per sample" in full)
print("has '≤160 cells per donor':", "≤160 cells per donor, post-QC" in full)
print("has 'Complementary structural-confidence and ranking panels':", "Complementary structural-confidence and ranking panels" in full)
print("has 'Frame-set summary':", "Frame-set summary" in full)
print("n_paras:", len(P))
# tables / images intact?
print("tables:", len(doc.tables), "inline_shapes:", len(doc.inline_shapes))
