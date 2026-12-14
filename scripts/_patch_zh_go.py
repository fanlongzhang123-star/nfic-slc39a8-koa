
import shutil
from docx import Document
PKG="ra_koa_study/submission_package"
EN=PKG+"/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH=PKG+"/01_Manuscript/Manuscript_ZH_v16.docx"

def patch(path, pairs):
    d=Document(path)
    for old,new in pairs:
        hit=0
        for p in d.paragraphs:
            if old in p.text:
                p.runs[0].text=p.text.replace(old,new)
                for r in p.runs[1:]: r._element.getparent().remove(r._element)
                hit+=1
        print(" hits",hit,"|",old[:48])
    d.save(path)

patch(EN, [("toward damaged chondrocytes (Figure 3C), led by", "toward damaged chondrocytes, led by")])
patch(ZH, [("以及 MMP1–CD44（RA FLS 0.643）最为显著。沿滑膜巨噬细胞",
            "以及 MMP1–CD44（RA FLS 0.643）最为显著。这 9 条轴涉及的 11 个配体/受体基因在 GO 层面显著富集于 MAPK 级联、炎症反应、胞内信号转导以及受体内化/内吞（图 3C 气泡面板）。沿滑膜巨噬细胞")])
for s,d in [(EN,"ra_koa_study/manuscript_polished_EN_v18.docx"),(ZH,"ra_koa_study/manuscript_polished_ZH_v16.docx"),
            (EN,"ra_koa_study/submission_JTM/01_Manuscript_EN_JTM.docx"),(ZH,"ra_koa_study/submission_JTM/01b_Manuscript_ZH.docx")]:
    shutil.copy2(s,d)
print("synced")
