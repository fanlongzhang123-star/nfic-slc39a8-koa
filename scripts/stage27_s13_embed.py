
# -*- coding: utf-8 -*-
import os, shutil
from docx import Document
from docx.shared import Inches
from PIL import Image

PKG="ra_koa_study/submission_package"
SUPP=PKG+"/03_Supplementary/Supplementary_Information.docx"
EN=PKG+"/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH=PKG+"/01_Manuscript/Manuscript_ZH_v16.docx"
S13="ra_koa_study/supplementary_materials/FigureS13_GO_Enrichment_Crosstalk.png"

d=Document(SUPP); ps=d.paragraphs
# heading
h=ps[97].insert_paragraph_before("Supplementary Figure S13")
h.style=ps[94].style
# image
ip=ps[97].insert_paragraph_before()
ip.add_run().add_picture(S13, width=Inches(6.2))
# caption
cap=ps[97].insert_paragraph_before(
 "Figure S13. GO biological-process enrichment of the ligand and receptor genes of the nine prioritized crosstalk axes. "
 "Left, the eleven ligand and receptor genes linked to the GO terms in which they are over-represented; right, gene ratio, "
 "gene count (bubble size) and enrichment P (colour) for the same terms. Hypergeometric test against the 16,564 genes "
 "expressed in GSE089408 synovium; terms with at least three overlapping genes are shown.")
cap.style=ps[96].style
# fix the typo-prone accession in caption
for p in d.paragraphs:
    if "GSE089408" in p.text:
        p.runs[0].text=p.text.replace("GSE089408","GSE89408")
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
# update the section heading count
for p in d.paragraphs:
    if "S1–S12" in p.text:
        p.runs[0].text=p.text.replace("S1–S12","S1–S13")
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
d.save(SUPP)
print("supp paras:", len(Document(SUPP).paragraphs), "images:", len(Document(SUPP).inline_shapes))

# manuscript title-page counts
def patch(path,old,new):
    dd=Document(path); hit=0
    for p in dd.paragraphs:
        if old in p.text:
            p.runs[0].text=p.text.replace(old,new)
            for r in p.runs[1:]: r._element.getparent().remove(r._element)
            hit+=1
    dd.save(path); return hit
print("EN P005 hits:", patch(EN,"S1–S12","S1–S13"), "| ZH:", patch(ZH,"S1–S12","S1–S13"))

# TIF export
src="ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png"
dst=PKG+"/02_Figures/Figure3_SingleCell_Atlas_And_Trajectories.tif"
im=Image.open(src).convert("RGB"); im.save(dst, compression="tiff_lzw", dpi=(300,300))
print("TIF:", im.size, os.path.getsize(dst))

# copies
shutil.copy2(dst,"ra_koa_study/submission_JTM/02_Main_Figures/Figure3_SingleCell_Atlas_And_Trajectories.tif")
shutil.copy2(S13,PKG+"/02_Figures/FigureS13_GO_Enrichment_Crosstalk.png")
shutil.copy2(SUPP,"ra_koa_study/supplementary_materials/Supplementary_Information_OptionA_RA_KOA.docx")
shutil.copy2(SUPP,"ra_koa_study/submission_JTM/03_Supplementary/Supplementary_Information_OptionA_RA_KOA.docx")
for s,dd in [(EN,"ra_koa_study/manuscript_polished_EN_v18.docx"),(ZH,"ra_koa_study/manuscript_polished_ZH_v16.docx"),
             (EN,"ra_koa_study/submission_JTM/01_Manuscript_EN_JTM.docx"),(ZH,"ra_koa_study/submission_JTM/01b_Manuscript_ZH.docx")]:
    shutil.copy2(s,dd)
print("synced")
