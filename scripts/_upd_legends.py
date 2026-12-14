
import sys, re
from copy import deepcopy
sys.stdout.reconfigure(encoding="utf-8")
import docx
from docx.shared import Pt
from docx.text.paragraph import Paragraph
from docx.oxml.ns import qn

GENES = ["SLC39A8","ZIP8","NFIC","S100A9","TFRC","SELL","CSF1","TCF7L1","BATF","TLR4","CD44","ITGB1",
         "MMP13","MMP3","ADAMTS5","COL2A1","ACAN","SOX9","CD14","CCL5","SDC4","SDC1","MMP1","IGFBP6",
         "IGF2","ADM","RAMP3","MTF1","KLF4","CEBPB","SPP1","CD68","TNF","Mmp3","Mmp13","Adamts5",
         "Acan","Col2a1","Tcf7l1","Sox9","Nfic","Slc39a8"]
_pat = re.compile("(" + "|".join(sorted(set(GENES), key=len, reverse=True)) + ")")

def rebuild(p, text, ea=None, size=10.5):
    for r in list(p.runs):
        r._element.getparent().remove(r._element)
    for part in _pat.split(text):
        if not part:
            continue
        r = p.add_run(part)
        r.font.name = "Calibri"
        r.font.size = Pt(size)
        if ea:
            r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), ea)
        if _pat.fullmatch(part):
            r.italic = True
    return p

def replace_runs(doc, pairs):
    misses = []
    for old, new in pairs:
        hit = False
        for p in doc.paragraphs:
            for r in p.runs:
                if old in r.text:
                    r.text = r.text.replace(old, new)
                    hit = True
                    break
            if hit:
                break
        if not hit:
            misses.append(old)
    return misses

def insert_after(p, text, ea=None):
    new_el = deepcopy(p._p)
    p._p.addnext(new_el)
    np_ = Paragraph(new_el, p._parent)
    rebuild(np_, text, ea=ea)
    return np_

EN3 = ("• Figure 3. Tissue-separated single-cell transcriptomic atlas across 17,625 synovial and cartilage cells. "
"(A) Pure-Python harmonypy UMAP embedding of 11,625 synovial cells (GSE200815 + GSE152805 synovium, analysed "
"separately from cartilage) recovering six canonical lineages including adaptive T cells (678) and B plasma cells (51). "
"(B) Row-standardized cell-type Z-score heatmap of focal regulators, receptors and matrix effectors (SLC39A8 chondrocyte "
"Z = +1.79 / macrophage Z = +1.00; NFIC FLS Z = +1.60 / chondrocyte Z = +0.89). (C) Sankey-bubble diagram of the nine "
"strongest Candidate_Set_1 synovial immune-to-damaged-chondrocyte ligand-receptor axes; ribbon width and bubble area scale "
"with the communication score, sender bars are coloured by disease (red, RA; blue, KOA) and the receiver node pools all axes. "
"(D) Synovial macrophage pseudotime with LOESS-smoothed bin means and bootstrap 95% confidence bands: NFIC rises "
"(rho = +0.21), S100A9 rises (rho = +0.35) and SLC39A8 peaks early and then declines (rho = -0.17). (E) Chondrocyte "
"pseudotime (intact to damaged) in the same format: SLC39A8 (rho = -0.15) and SOX9 decline, whereas NFIC is comparatively "
"flat (rho = -0.04).")

EN6 = ("• Figure 6. Structure-guided prioritization and explicit-membrane gate occupancy in SLC39A8. (A) Binding strength vs. "
"QED Pareto quadrant (Vina <= -7.20 kcal/mol, QED >= 0.70, zero Lipinski violations) highlighting five optimal drug-like "
"repurposing candidates (Tasquinimod, Celecoxib, Meloxicam, Paquinimod, Upadacitinib). (B) All-atom minimum heavy-atom "
"distances (A) across canonical SLC39A8 pore residues (close contact <= 3.50 A). (C) PyMOL ray-traced poses showing steric "
"occlusion of the vestibule near His314-His347-Asp351-Asp410-Glu414 by Tasquinimod, Deferasirox, Sulfasalazine and Meloxicam. "
"(D) Fraction of 20-ns simulation frames in which each ligand maintains at least two canonical pore contacts, replica 1 (solid) "
"and replica 2 (hatched), with Wilson 95% confidence intervals; mean ligand-to-pore distances in the two replicas are given "
"below each ligand.")

EN7 = ("• Figure 7. Cross-species perturbation validation dissociates the two effector arms. (A) log2 fold changes in primary "
"mouse chondrocytes after Ad-Zip8 overexpression (GSE104795): Mmp3, Mmp13 and Adamts5 rise, Acan, Col2a1, Tcf7l1 and Sox9 "
"fall, whereas Nfic is unchanged (P = 0.796). (B) IL-1beta challenge (GSE104793): Slc39a8 rises while Nfic falls, together with "
"the same catabolic programme. (C) log2FC in the two models plotted against each other; Nfic lies below the identity line "
"(changed only by IL-1beta) while Slc39a8 lies near it, showing that the two arms are dissociable. Asterisks, BH-FDR "
"* P < 0.05, ** P < 0.01, *** P < 0.001; ns, not significant.")

ZH3 = ("• 图 3. 跨越 17,625 个滑膜与软骨细胞的组织分离单细胞转录组图谱。 （A） 11,625 个滑膜细胞（GSE200815 + GSE152805 滑膜样本，"
"与软骨独立分析）的纯 Python harmonypy UMAP 降维图，解析出包括适应性 T 细胞（678）与 B/浆细胞（51）在内的 6 个经典谱系。"
"（B） 核心调控因子、受体与基质效应分子的按行标准化细胞类型 Z 评分热图（SLC39A8 软骨细胞 Z = +1.79 / 巨噬细胞 Z = +1.00；"
"NFIC FLS Z = +1.60 / 软骨细胞 Z = +0.89）。（C） 排名前 9 的 Candidate_Set_1 滑膜免疫细胞至损伤软骨细胞配体–受体轴的桑基气泡图："
"流带宽度与气泡面积对应通讯评分，左侧发送端色条按疾病着色（红，RA；蓝，KOA），右侧为汇总的受体节点。（D） 滑膜巨噬细胞拟时序"
"（LOESS 平滑的分箱均值 + bootstrap 95% 置信带）：NFIC 上升（ρ = +0.21）、S100A9 上升（ρ = +0.35），SLC39A8 早期达峰后下降"
"（ρ = −0.17）。（E） 软骨细胞拟时序（完整至损伤），格式同上：SLC39A8（ρ = −0.15）与 SOX9 下降，NFIC 相对平坦（ρ = −0.04）。")

ZH6 = ("• 图 6. SLC39A8 的结构导向优先级排序与显式膜门控占据。 （A） 结合强度与 QED 帕累托象限（Vina ≤ −7.20 kcal/mol，QED ≥ 0.70，"
"零 Lipinski 违例），高亮 5 个最优成药性药物重定位候选物（Tasquinimod、Celecoxib、Meloxicam、Paquinimod、Upadacitinib）。"
"（B） 跨经典 SLC39A8 孔道残基的全原子最小重原子距离热图（近距离接触 ≤ 3.50 Å）。（C） PyMOL 光线追踪构象，展示 Tasquinimod、"
"Deferasirox、Sulfasalazine 与 Meloxicam 在 His314–His347–Asp351–Asp410–Glu414 附近形成的前庭占位。（D） 20 ns 模拟中配体维持"
"至少 2 个经典孔道接触的帧比例（副本 1 实心、副本 2 斜线，Wilson 95% 置信区间）；每个配体下方给出两副本的平均配体–孔道距离。")

ZH7 = ("• 图 7. 跨物种扰动验证区分两条效应臂。 （A） 小鼠原代软骨细胞 Ad-Zip8 过表达（GSE104795）后的 log2 倍数变化：Mmp3、Mmp13、"
"Adamts5 升高，Acan、Col2a1、Tcf7l1、Sox9 降低，而 Nfic 不变（P = 0.796）。（B） IL-1β 刺激（GSE104793）：Slc39a8 升高同时 Nfic 降低，"
"并伴随相同的分解代谢程序。（C） 两种模型的 log2FC 相互对照；Nfic 位于等值线下方（仅受 IL-1β 影响），Slc39a8 接近等值线，"
"说明两条臂可分离。星号表示 BH-FDR：* P < 0.05，** P < 0.01，*** P < 0.001；ns 为不显著。")

EN_BODY = [
    ("Figure 6B–C", "Figure 6A and Figure S9B"),
    ("Figure 6D–E", "Figure 6B–C"),
    ("Figure 6A", "Figure S9A"),
    ("Figure 6C", "Figure 6A"),
    ("Figure 6E", "Figure 6C"),
    ("Figure S4", "Figure 7"),
    ("Figure 3D", "Figure 3D,E"),
    ("(Figure S6A–B)", "(Figure 6D and Figure S6A–B)"),
]
ZH_BODY = [
    ("图 6B–C", "图 6A 与图 S9B"),
    ("图 6D–E", "图 6B–C"),
    ("图 6A", "图 S9A"),
    ("图 6C", "图 6A"),
    ("图 6E", "图 6C"),
    ("图 S4", "图 7"),
    ("图 3D", "图 3D、E"),
    ("（图 S6A–B）", "（图 6D 与图 S6A–B）"),
]

for path, body, t3, t6, t7, ea in [
    ("manuscript_polished_EN_v11.docx", EN_BODY, EN3, EN6, EN7, None),
    ("submission_JTM/01_Manuscript_EN_JTM.docx", EN_BODY, EN3, EN6, EN7, None),
    ("manuscript_polished_ZH_v9.docx", ZH_BODY, ZH3, ZH6, ZH7, "Microsoft YaHei"),
    ("submission_JTM/01b_Manuscript_ZH.docx", ZH_BODY, ZH3, ZH6, ZH7, "Microsoft YaHei"),
]:
    d = docx.Document(path)
    misses = replace_runs(d, body)
    idx = {}
    for i, p in enumerate(d.paragraphs):
        t = p.text
        if t.startswith("• Figure 3.") or t.startswith("• 图 3."):
            idx["fig3"] = i
        if t.startswith("• Figure 6.") or t.startswith("• 图 6."):
            idx["fig6"] = i
    rebuild(d.paragraphs[idx["fig3"]], t3, ea=ea)
    rebuild(d.paragraphs[idx["fig6"]], t6, ea=ea)
    insert_after(d.paragraphs[idx["fig6"]], t7, ea=ea)
    d.save(path)
    print(path, "| fig3", idx["fig3"], "fig6", idx["fig6"], "| misses:", misses)
