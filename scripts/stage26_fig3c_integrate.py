
# -*- coding: utf-8 -*-
import os, shutil
from docx import Document
from PIL import Image

PKG = "ra_koa_study/submission_package"
EN = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v18.docx")
ZH = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v16.docx")

def patch(path, pairs):
    d = Document(path); n = 0
    for old, new in pairs:
        hit = 0
        for p in d.paragraphs:
            if old in p.text:
                p.runs[0].text = p.text.replace(old, new)
                for r in p.runs[1:]:
                    r._element.getparent().remove(r._element)
                hit += 1
        print("  hits", hit, "|", old[:50])
        n += hit
    d.save(path); return n

en_pairs = [
 ("(C) Sankey-bubble diagram of the nine strongest Candidate_Set_1 synovial immune-to-damaged-chondrocyte ligand\u2013receptor axes; ribbon width and bubble area scale with the communication score, sender bars are coloured by disease (red, RA; blue, KOA) and the receiver node pools all axes.",
  "(C) Sankey\u2013bubble view of the ligand and receptor genes of the nine strongest Candidate_Set_1 synovial immune-to-damaged-chondrocyte axes. Genes (left) are linked to the GO biological processes in which they are over-represented (hypergeometric test against the 16,564 expressed synovial genes); ribbons are coloured by gene and scaled to shared membership. The companion panel reports gene ratio (x), gene count (bubble size) and enrichment P (colour)."),
 ("and MMP1\u2013CD44 (0.643 RA FLS). Along synovial",
  "and MMP1\u2013CD44 (0.643 RA FLS). Across the eleven ligand and receptor genes of these nine axes, GO enrichment concentrated on MAPK cascade, inflammatory response, intracellular signal transduction and receptor internalization/endocytosis (Figure 3C). Along synovial"),
]
zh_pairs = [
 ("（C） 排名前 9 的 Candidate_Set_1 滑膜免疫细胞至损伤软骨细胞配体\u2013受体轴的桑基气泡图：流带宽度与气泡面积对应通讯评分，左侧发送端色条按疾病着色（红，RA；蓝，KOA），右侧为汇总的受体节点。",
  "（C） 排名前 9 的 Candidate_Set_1 滑膜免疫细胞至损伤软骨细胞配体\u2013受体轴基因的桑基\u2013气泡图：左侧为配体/受体基因，右侧为这些基因显著富集的 GO 生物学过程（以 16,564 个滑膜表达基因为背景的超几何检验），流带按基因着色、宽度对应共享成员数；右侧气泡图给出基因比例（x）、基因数（气泡大小）与富集 P 值（颜色）。"),
]
print("EN:"); n1 = patch(EN, en_pairs)
print("ZH:"); n2 = patch(ZH, zh_pairs)

# TIF conversion
src = "ra_koa_study/manuscript_figures/Figure3_SingleCell_Atlas_And_Trajectories.png"
dst = os.path.join(PKG, "02_Figures", "Figure3_SingleCell_Atlas_And_Trajectories.tif")
im = Image.open(src).convert("RGB")
im.save(dst, compression="tiff_lzw", dpi=(300, 300))
print("TIF written:", dst, im.size, os.path.getsize(dst))

# sync manuscript copies
for s, d in [(EN, "ra_koa_study/manuscript_polished_EN_v18.docx"),
             (ZH, "ra_koa_study/manuscript_polished_ZH_v16.docx"),
             (EN, "ra_koa_study/submission_JTM/01_Manuscript_EN_JTM.docx"),
             (ZH, "ra_koa_study/submission_JTM/01b_Manuscript_ZH.docx")]:
    shutil.copy2(s, d)
print("copies synced")
