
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
        print(" hits",hit,"|",old[:55])
    d.save(path)

en_leg_old="(C) Sankey–bubble view of the ligand and receptor genes of the nine strongest Candidate_Set_1 synovial immune-to-damaged-chondrocyte axes. Genes (left) are linked to the GO biological processes in which they are over-represented (hypergeometric test against the 16,564 expressed synovial genes); ribbons are coloured by gene and scaled to shared membership. The companion panel reports gene ratio (x), gene count (bubble size) and enrichment P (colour)."
en_leg_new="(C) Synovial immune-to-chondrocyte crosstalk. Ribbons connect five synovial sender states (RA, red; KOA, blue) to the six prioritized ligand–receptor pairs (ribbon width proportional to communication score) and to the damaged-chondrocyte receiver. The companion panel ranks the pairs by maximum communication score (x), the number of sender states supporting each pair (bubble size) and the receptor detection rate in chondrocytes (colour)."
zh_leg_old="（C） 排名前 9 的 Candidate_Set_1 滑膜免疫细胞至损伤软骨细胞配体–受体轴基因的桑基–气泡图：左侧为配体/受体基因，右侧为这些基因显著富集的 GO 生物学过程（以 16,564 个滑膜表达基因为背景的超几何检验），流带按基因着色、宽度对应共享成员数；右侧气泡图给出基因比例（x）、基因数（气泡大小）与富集 P 值（颜色）。"
zh_leg_new="（C） 滑膜免疫细胞至软骨细胞的通讯图：流带连接 5 种滑膜发送状态（RA 红、KOA 蓝）与 6 条优先配体–受体轴（流带宽度对应通讯评分），并汇入损伤软骨细胞；右侧点阵按最大通讯评分排序（x），气泡大小表示支持该轴的发送状态数，颜色表示受体在软骨细胞中的检出比例。"

en_go=" (0.643 RA FLS). Across the eleven ligand and receptor genes of these nine axes, GO enrichment concentrated on MAPK cascade, inflammatory response, intracellular signal transduction and receptor internalization/endocytosis (Figure 3C)."
zh_go="这 9 条轴涉及的 11 个配体/受体基因在 GO 层面显著富集于 MAPK 级联、炎症反应、胞内信号转导以及受体内化/内吞（图 3C 气泡面板）。"

patch(EN, [(en_leg_old, en_leg_new),
           ("toward damaged chondrocytes, led by", "toward damaged chondrocytes (Figure 3C), led by"),
           (en_go, " (0.643 RA FLS).")])
patch(ZH, [(zh_leg_old, zh_leg_new), (zh_go, "")])

for s,d in [(EN,"ra_koa_study/manuscript_polished_EN_v18.docx"),(ZH,"ra_koa_study/manuscript_polished_ZH_v16.docx"),
            (EN,"ra_koa_study/submission_JTM/01_Manuscript_EN_JTM.docx"),(ZH,"ra_koa_study/submission_JTM/01b_Manuscript_ZH.docx")]:
    shutil.copy2(s,d)
print("synced")
