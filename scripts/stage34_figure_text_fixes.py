from docx import Document
import os
PKG=os.path.join(r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study","submission_package")
def run_repl(p,old,new):
    hit=False
    for r in p.runs:
        if old in r.text:
            r.text=r.text.replace(old,new); hit=True
    return hit
# Main manuscripts
for tag,fn,repls in [
 ("EN","Manuscript_EN_JTM_v18.docx",[
  ("the HEXPH gate (the HExxH-type zinc-binding motif centred on His314)","the CDALHNFID region (residues 310–318)"),
  ("the upper HEXPH vestibule","the upper vestibule at the CDALHNFID region (residues 310–318)"),
  ("Correlation of NFIC and SLC39A8 with synovial immune features (upper block, n = 218) and cartilage ECM genes (lower block, n = 38)","Correlation of NFIC and SLC39A8 with all 11 shared synovial ssGSEA immune features (upper block, n = 218) and seven cartilage genes including TCF7L1 (lower block, n = 38)"),
  ("(D) Within-cell-type contrasts in single cells; open circles are KOA and filled circles RA, and the RA-versus-KOA AUC is given at the right (***P < 0.001, **P < 0.01, *P < 0.05, two-sided Mann-Whitney U).","(D) Cell-level within-lineage contrasts (donor-level sensitivity is underpowered; Table S27); open circles are KOA and filled circles RA, and the RA-versus-KOA AUC is given at the right (***P < 0.001, **P < 0.01, *P < 0.05, cell-level two-sided Mann-Whitney U)."),
  ("Minimum heavy-atom distance between each ligand and ten canonical pore residues; bold residue names belong to the HEXPH and TM7 gates marked by the bars above, and distances <= 3.6 A are printed.","Minimum heavy-atom distance between each ligand and twelve pore residues; bold residue names mark canonical gate/TM7 residues, and the bars above show the CDALHNFID (310–318) and EEFPHELGD (343–351) motifs; distances <= 3.6 A are printed."),
 ]),
 ("ZH","Manuscript_ZH_v16.docx",[
  ("深嵌于 HEXPH 门控区（即以 His314 为中心的 HExxH 型锌结合基序）","深嵌于 CDALHNFID 区段（310–318 位）"),
  ("锚定于 HEXPH 上前庭","锚定于前庭上部的 CDALHNFID 区段（310–318 位）"),
  ("与滑膜免疫特征（上块，n = 218）及软骨 ECM 基因（下块，n = 38）","与全部 11 项共享滑膜 ssGSEA 免疫特征（上块，n = 218）及 7 个软骨基因（含 TCF7L1，下块，n = 38）"),
  ("(D) 单细胞内的细胞类型对比；空心圆为 KOA、实心圆为 RA，右侧给出 RA 对 KOA 的 AUC（***P<0.001，**P<0.01， *P<0.05，双侧 Mann-Whitney U）。","(D) 细胞水平的谱系内对比（供体水平敏感性效能不足；附表 S27）；空心圆为 KOA、实心圆为 RA，右侧给出 RA 对 KOA 的 AUC（***P<0.001，**P<0.01， *P<0.05，细胞水平双侧 Mann-Whitney U）。"),
  ("各配体与十个经典孔道残基的最小重原子距离；加粗的残基名属于上方色条标出的 HEXPH 与 TM7 门，距离 ≤ 3.6 Å 者标出数值。","各配体与十二个孔道残基的最小重原子距离；加粗的残基名标示经典门控/TM7 残基；上方色条显示 CDALHNFID（310–318）与 EEFPHELGD（343–351）基序，距离 ≤ 3.6 Å 者标出数值。"),
 ])]:
    path=os.path.join(PKG,"01_Manuscript",fn); d=Document(path); misses=[]
    for old,new in repls:
        hit=False
        for p in d.paragraphs:
            if run_repl(p,old,new): hit=True
        if not hit: misses.append(old[:80])
    d.save(path); print(tag,"misses",misses)
# External legends
for tag,fn,repls in [
 ("EN","Figure_Legends_EN.txt",[
  ("Correlation of NFIC and SLC39A8 with synovial immune features (upper block, n = 218) and\ncartilage ECM genes (lower block, n = 38); values are Pearson r with significance stars.","Correlation of NFIC and SLC39A8 with all 11 shared synovial ssGSEA immune features (upper block,\nn = 218) and seven cartilage genes including TCF7L1 (lower block, n = 38); values are Pearson r\nwith significance stars."),
  ("(D) Within-cell-type contrasts in single cells; open circles are\nKOA and filled circles RA, and the RA-versus-KOA AUC is given at the right (***P < 0.001,\n**P < 0.01, *P < 0.05, two-sided Mann-Whitney U).","(D) Cell-level within-lineage contrasts (donor-level sensitivity is underpowered; Table S27); open\ncircles are KOA and filled circles RA, and the RA-versus-KOA AUC is given at the right (***P < 0.001,\n**P < 0.01, *P < 0.05, cell-level two-sided Mann-Whitney U)."),
  ("ten canonical pore\nresidues; bold residue names belong to the HEXPH and TM7 gates marked by the bars above, and\ndistances <= 3.6 A are printed.","twelve pore\nresidues; bold residue names mark canonical gate/TM7 residues, and the bars above show the\nCDALHNFID (310–318) and EEFPHELGD (343–351) motifs; distances <= 3.6 A are printed."),
 ]),
 ("ZH","Figure_Legends_ZH.txt",[
  ("与滑膜免疫特征（上块，n = 218）及软骨 ECM 基因（下块，n = 38）","与全部 11 项共享滑膜 ssGSEA 免疫特征（上块，n = 218）及 7 个软骨基因（含 TCF7L1，下块，n = 38）"),
  ("(D) 单细胞内的细胞类型对比；空心圆为 KOA、实心圆为 RA，右侧给出 RA 对 KOA 的 AUC（***P<0.001，**P<0.01， *P<0.05，双侧 Mann-Whitney U）。","(D) 细胞水平的谱系内对比（供体水平敏感性效能不足；附表 S27）；空心圆为 KOA、实心圆为 RA，右侧给出 RA 对 KOA 的 AUC（***P<0.001，**P<0.01， *P<0.05，细胞水平双侧 Mann-Whitney U）。"),
  ("残基名属于上方色条标出的 HEXPH 与 TM7 门，距离 ≤ 3.6 Å 者标出数值。","残基名标示经典门控/TM7 残基；上方色条显示 CDALHNFID（310–318）与 EEFPHELGD（343–351）基序，距离 ≤ 3.6 Å 者标出数值。"),
 ])]:
    fp=os.path.join(PKG,"04_Documents",fn); s=open(fp,encoding="utf-8",errors="ignore").read()
    for old,new in repls:
        if old not in s: print("MISS",tag,old[:60])
        s=s.replace(old,new)
    open(fp,"w",encoding="utf-8").write(s)
# SI S13 legend
sp=os.path.join(PKG,"03_Supplementary","Supplementary_Information.docx"); sd=Document(sp)
old="Figure S13. GO biological-process enrichment of the ligand and receptor genes of the nine prioritized crosstalk axes. Left, the eleven ligand and receptor genes linked to the GO terms in which they are over-represented; right, gene ratio, gene count (bubble size) and enrichment P (colour) for the same terms. Hypergeometric test against the 16,564 genes expressed in GSE89408 synovium; terms with at least three overlapping genes are shown."
new="Figure S13. GO biological-process enrichment of the ligand and receptor genes of the six unique crosstalk axes represented by the top nine ranked interactions. Left, the 8 of 11 unique ligand and receptor genes that annotate to the seven enriched GO terms; right, gene ratio (of 11 unique genes), gene count (bubble size) and enrichment P (colour) for the same terms. SDC1, SDC4 and MMP1 did not annotate to these terms. Hypergeometric test against the 16,564 genes expressed in GSE89408 synovium; terms with at least three overlapping genes are shown."
hit=False
for p in sd.paragraphs:
    if run_repl(p,old,new): hit=True
sd.save(sp); print("SI S13 legend",hit)
