
# -*- coding: utf-8 -*-
import os, re, shutil, datetime
from docx import Document
from PIL import Image
PKG="ra_koa_study/submission_package"
src="ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png"
dst=PKG+"/02_Figures/Figure3_SingleCell_Atlas_And_Trajectories.tif"
im=Image.open(src).convert("RGB"); im.save(dst, compression="tiff_lzw", dpi=(300,300))
shutil.copy2(dst,"ra_koa_study/submission_JTM/02_Main_Figures/Figure3_SingleCell_Atlas_And_Trajectories.tif")
print("TIF:", im.size, os.path.getsize(dst), datetime.datetime.fromtimestamp(os.path.getmtime(dst)).strftime("%H:%M:%S"))

EN=PKG+"/01_Manuscript/Manuscript_EN_JTM_v18.docx"; ZH=PKG+"/01_Manuscript/Manuscript_ZH_v16.docx"
de,dz=Document(EN),Document(ZH)
for tag,d in (("EN",de),("ZH",dz)):
    ps=d.paragraphs; t="\n".join(p.text for p in ps)
    refs=[p for p in ps if re.match(r"^\d+\.\s", p.text.strip())]
    start=next(i for i,p in enumerate(ps) if p.text.strip() in ("References","参考文献"))
    refs=[p for p in ps[start+1:] if re.match(r"^\d+\.\s", p.text.strip())]
    print(tag,"| paras:",len(ps),"| refs:",len(refs),
          "| placeholder DOI left:","to be inserted" in t or "投稿前填入" in t,
          "| P005:",ps[5].text[:60])
sup=Document(PKG+"/03_Supplementary/Supplementary_Information.docx")
print("SUPP | paras:",len(sup.paragraphs),"| images:",len(sup.inline_shapes),"| S13:","Supplementary Figure S13" in "\n".join(p.text for p in sup.paragraphs))
print("\npackage tree:")
for dp,_,fn in os.walk(PKG):
    for f in sorted(fn):
        p=os.path.join(dp,f)
        print("%9d  %s" % (os.path.getsize(p), os.path.relpath(p,PKG)))
