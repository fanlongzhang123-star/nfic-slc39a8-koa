
import re
from docx import Document

def paras(p):
    return [x.text for x in Document(p).paragraphs]

en = paras("ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx")
zh = paras("ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx")
num = re.compile(r"[-\u2212]?\d[\d,]*\.?\d*(?:\s*[x\u00d7]\s*10[-\u2212]?\d+)?")
def nums(t):
    out = []
    for m in num.findall(t):
        s = m.replace(",", "").replace("\u2212", "-").replace(" ", "")
        out.append(s)
    return out
bad = []
for i, (a, b) in enumerate(zip(en, zh)):
    na, nb = nums(a), nums(b)
    sa, sb = sorted(na), sorted(nb)
    if len(a) > 0 and sa != sb:
        only_a = [x for x in sa if x not in sb]
        only_b = [x for x in sb if x not in sa]
        if only_a or only_b:
            bad.append((i, only_a[:8], only_b[:8], a[:90], b[:90]))
print("paragraphs with numeric mismatch:", len(bad))
for i, oa, ob, ta, tb in bad[:30]:
    print(f"[{i:03d}] EN-only={oa} ZH-only={ob}")
    print("   EN:", ta)
    print("   ZH:", tb)
