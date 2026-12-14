
import re
from docx import Document
EN = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
ZH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx"
de, dz = Document(EN), Document(ZH)
pe, pz = de.paragraphs, dz.paragraphs
print("paras:", len(pe), len(pz))
tok = re.compile(r"\[(\d[\d,\-]*)\]")
def toks(t):
    out = []
    for m in tok.finditer(t):
        s = m.group(1)
        if s.startswith("0000"): continue
        out.append(s)
    return out
diff = 0
for i, (a, b) in enumerate(zip(pe, pz)):
    if toks(a.text) != toks(b.text):
        diff += 1
        if diff <= 12:
            print("P%03d EN=%s ZH=%s" % (i, toks(a.text)[:6], toks(b.text)[:6]))
print("paragraphs with differing citation tokens:", diff)
# reference lists
se = next(i for i,p in enumerate(pe) if p.text.strip()=="References")
sz = next(i for i,p in enumerate(pz) if p.text.strip() in ("References","参考文献"))
re_ = [p.text.strip() for p in pe[se+1:] if re.match(r"^\d+\.\s", p.text.strip())]
rz_ = [p.text.strip() for p in pz[sz+1:] if re.match(r"^\d+\.\s", p.text.strip())]
print("refs:", len(re_), len(rz_), "identical:", re_ == rz_)
# residuals
for tag, ps in (("EN", pe), ("ZH", pz)):
    res = [i for i,p in enumerate(ps[:se]) if re.search(r"et al\.,\s*20\d\d|\[PMID|\[\[C", p.text)]
    print(tag, "residual author-year/PMID:", res[:5], len(res))
