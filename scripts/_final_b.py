
import shutil, re
from docx import Document
PKG="ra_koa_study/submission_package"
EN=PKG+"/01_Manuscript/Manuscript_EN_JTM_v18.docx"; ZH=PKG+"/01_Manuscript/Manuscript_ZH_v16.docx"

def patch(path, pairs):
    d=Document(path)
    for old,new in pairs:
        hit=0
        for p in d.paragraphs:
            if old in p.text:
                p.runs[0].text=p.text.replace(old,new)
                for r in p.runs[1:]: r._element.getparent().remove(r._element)
                hit+=1
        print(" hits",hit,"|",old[:45])
    d.save(path)

patch(EN, [("and MMP1–CD44 (0.643 RA FLS). Along synovial",
            "and MMP1–CD44 (0.643 RA FLS). GO enrichment of these eleven genes is summarised in Figure S13. Along synovial")])
patch(ZH, [("以及 MMP1–CD44（RA FLS 0.643）最为显著。沿滑膜巨噬细胞",
            "以及 MMP1–CD44（RA FLS 0.643）最为显著。这些基因的 GO 富集见附图 S13。沿滑膜巨噬细胞")])

# checklist / README
cp=PKG+"/04_Documents/Submission_Checklist.txt"
t=open(cp,encoding="utf-8").read()
t=t.replace("[x] Supplementary figures S11 and S12 embedded in the supplementary DOCX",
            "[x] Supplementary figures S11, S12 and S13 embedded in the supplementary DOCX")
open(cp,"w",encoding="utf-8").write(t)
rp=PKG+"/README.txt"
t=open(rp,encoding="utf-8").read()
t=t.replace("supplementary S11 and S12 as PNG","supplementary S11-S13 as PNG")
open(rp,"w",encoding="utf-8").write(t)
print("checklist/README updated")

for s,d in [(EN,"ra_koa_study/manuscript_polished_EN_v18.docx"),(ZH,"ra_koa_study/manuscript_polished_ZH_v16.docx"),
            (EN,"ra_koa_study/submission_JTM/01_Manuscript_EN_JTM.docx"),(ZH,"ra_koa_study/submission_JTM/01b_Manuscript_ZH.docx")]:
    shutil.copy2(s,d)

# final consistency
for tag,p in [("EN",EN),("ZH",ZH)]:
    d=Document(p); t72=d.paragraphs[72].text; t171=d.paragraphs[171].text; t5=d.paragraphs[5].text
    print(tag,"| P072 S13:", ("Figure S13" in t72) or ("附图 S13" in t72),
          "| P072 3C:", ("Figure 3C" in t72) or ("图 3C" in t72),
          "| legend new:", ("six prioritized ligand–receptor pairs" in t171) or ("6 条优先配体–受体轴" in t171),
          "| P005 S13:", "S1–S13" in t5)
sup=Document(PKG+"/03_Supplementary/Supplementary_Information.docx")
txt="\n".join(x.text for x in sup.paragraphs)
print("supp S13:", "Supplementary Figure S13" in txt, "| caption:", "Figure S13." in txt, "| images:", len(sup.inline_shapes))
