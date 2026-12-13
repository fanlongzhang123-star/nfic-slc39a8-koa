import copy
from docx import Document
from docx.text.paragraph import Paragraph

SRC = "manuscript_polished_ZH_v9.docx"
DST = "manuscript_polished_ZH_v10.docx"
doc = Document(SRC)
paras = doc.paragraphs

def find(sub, start=0):
    for i in range(start, len(paras)):
        if sub in paras[i].text:
            return i
    raise KeyError(sub)

def set_text(p, text):
    runs = p.runs
    if not runs:
        p.add_run(text)
        return
    runs[0].text = text
    for r in runs[1:]:
        r._element.getparent().remove(r._element)

def insert_after(p, text):
    new_p = copy.deepcopy(p._p)
    p._p.addnext(new_p)
    np_ = Paragraph(new_p, p._parent)
    set_text(np_, text)
    return np_

def replace_para(sub, text):
    set_text(paras[find(sub)], text)

replace_para("2.6 诊断迁移模型",
    "2.6 探索性迁移模型审计、AlphaFold2 结构分析与 AutoDock Vina v1.2.5 孔道筛选")
replace_para("严格在 GSE89408 RA vs. Normal 数据集上训练冻结的 L2 正则化",
    "跨组织相关性、42 个化合物完整对接文库及各残基三维接触几何参数见附表 S19–S22。在任何分类模型写入论文之前，我们先对其进行了审计并最终撤除该结论：在 GSE89408 RA vs. Normal 上训练冻结的 L2 正则化逻辑回归模型（2 基因核心：NFIC、SLC39A8，C = 0.1；以及依据发现集 RRA 结果预先锁定的 7 基因面板 S100A9、SLC39A8、TFRC、SELL、CSF1、TCF7L1、NFIC，C = 0.05），在零泄露条件下外推至 GSE77298、GSE82107 与 GSE114007，并以 500 组随机 2 基因对与 200 次标签置换作为零分布（stage10_hardening.py；附图 S12）。由于实测外部 AUC 均落在两个零分布之内，本文不作任何诊断或预后主张，亦不报告决策曲线分析。")

# abstract results
i = find("正向 MR 未检出 RA 遗传易感性对原发性 KOA 的效应")
t = paras[i].text.replace("无基因座通过 SMR 校正。", "其 95% 置信区间可排除大于 1.03 的因果优势比；无基因座通过 SMR 校正。")
t = t.replace("SLC39A8 的 224–296 区段构成", "蛋白层面，NFIC 在人滑膜中呈现预期的空间梯度（衬里层更低，P = 0.0049），而 SLC39A8 低于蛋白组检出限。SLC39A8 的 224–296 区段构成")
set_text(paras[i], t)

# abstract conclusions
replace_para("据此提名临床阶段 S100A9 拮抗剂 Tasquinimod",
    "NFIC 缺失与 SLC39A8 激活是滑膜炎症向类 RA 型 KOA 转换的平行输出，而非共享多基因易感。决定先导分子的不是静态亲和力而是门控占据，据此提名临床阶段 S100A9 拮抗剂 Tasquinimod 进入实验检验——其巨噬细胞抗炎作用与 SLC39A8 孔道占据构成双靶点。")

# 3.3 protein paragraph
i = find("我们在一个独立的 10 供体软骨队列")
insert_after(paras[i],
    "随后我们在独立人体组织中寻找蛋白层面证据。在激光显微切割结合 DIA 的 RA 滑膜空间蛋白质组（PXD062696；9 例患者衬里层与衬里下层配对切片共 24 张）中，NFIC 在 24 张切片中的 23 张被定量，且衬里层低于衬里下层（log2 平均差 −0.34；8/9 例同向；配对 t = −3.85，P = 0.0049；附图 S11A）；与之相反，Tasquinimod 的靶点 S100A9 呈相反梯度（+0.80；7/8 对；t = +3.51，P = 0.0098；附图 S11B）。SLC39A8 在 24 张切片中均未检出，更宽的候选面板中也仅 S100A9、TFRC、MMP3、MMP1 与 COL2A1 可定量（附图 S11C）。在 OA 软骨蛋白质组（PXD014666；103 例）中，NFIC 以高置信度被检出（12 条唯一肽段，覆盖度 33.7%），而 SLC39A8 仅由 1 条肽段支持（覆盖度 1.5%，低置信）。因此蛋白层面的支持并不对称：NFIC 可在人体组织中解析并符合预期空间梯度，而 SLC39A8 臂目前仍依赖转录与结构证据。")

# 3.4 bounded null
i = find("循环单核细胞、淋巴细胞和中性粒细胞计数")
insert_after(paras[i],
    "该前向估计并非仅有阴性点估计：其 95% 置信区间可排除大于 1.029 的因果优势比；在 38 个工具变量下，本设计的 80% 把握度可检出 OR = 1.031。因此在本工具变量集所能达到的分辨率下，RA 共享多基因易感性被排除为滑膜开关的解释；反向前向（原发 KOA 易感性指向 RA）仍为正值，应理解为关节退变抬高炎症风险的轴向。")

# 3.5 replacement
i = find("单基因外部验证证实二者在 GSE114007")
set_text(paras[i],
    "由于 bulk 滑膜信号可能由白细胞构成变化造成，我们对两个对比在调整免疫细胞分数后重新估计。在 High_Inflam_RA_like_KOA vs. Low_Inflam_KOA 对比中，调整 M1/M2 巨噬细胞、浆细胞与活化 CD4 记忆 T 细胞后，NFIC 系数基本不变（−2.24，P = 0.0025），SLC39A8 系数甚至更大（+1.26，P = 0.0028）；在逐一调整任一种细胞分数时，衰减范围为 −22% 至 +38%，组别项始终显著（P ≤ 0.031）（图 5C）。RA vs. Normal 对比中，两基因系数分别衰减 16%（NFIC）与 28%（SLC39A8），但仍显著（P < 0.001）。在单细胞层面，RA 的 FLS（AUC = 0.34，P < 0.001）与 T 细胞（AUC = 0.44，P < 0.001）中 NFIC 低于 KOA，而 RA 巨噬细胞中 SLC39A8 高于 KOA（AUC = 0.69，P < 0.001），FLS 中则略低（AUC = 0.49）（图 5D）。可见这些关联除构成变化外还包含细胞内在成分。")
insert_after(paras[i],
    "在报告之前，我们还对基于同两基因的探索性迁移模型做了审计。外部 AUC 分别为 0.705（GSE77298 RA 滑膜）与 0.694（GSE114007 软骨），均落在 500 组随机 2 基因对（经验 P = 0.17 与 0.20）和 200 次标签置换（P = 0.18 与 0.21）所产生的范围内；GSE82107 KOA 队列表现为随机水平（AUC = 0.443，P = 0.64）（附图 S12）。由于分类器无法与这些零分布区分，本文不作诊断主张，撤回决策曲线分析，仅将该模型保留为透明性审计。")

# 3.10 predictions
i_end = find("4. 讨论")
anchor = paras[i_end - 1]
h = insert_after(anchor, "3.10 预测先于检验写下，其中包括一条未通过的预测")
p2 = insert_after(h,
    "双臂模型给出了一组本可以失败的预测。六条得到确认：在把握度充足的工具变量集下，RA 易感性对原发性 KOA 的任何实质前向效应都应被排除（界值 1.03）；IL-1β 应同时升高 Slc39a8、降低 Nfic；强制 Zip8 过表达应驱动分解代谢而不改变 Nfic；NFIC 蛋白应在炎症界面更低；S100A9 蛋白应在同一界面更高；区分模拟候选物的应是门控占据而非静态亲和力。第七条预测——2 基因分类器可跨队列诊断迁移——被否定，相应结论已撤回。表 5 逐条记录了检验与结果。")
cap = insert_after(p2, "表 5. 预设预测、检验所用数据与结果。")

rows = [
    ("预设预测", "检验数据", "结果"),
    ("正向 RA 易感性对原发性 KOA 无实质效应", "两样本 MR，38 个非 MHC 工具变量", "OR 1.007（0.986–1.029）；可排除 OR > 1.03"),
    ("IL-1β 同时升高 Slc39a8、降低 Nfic", "GSE104793 小鼠软骨细胞", "Slc39a8 +3.44；Nfic −0.45（P = 0.0105）"),
    ("Zip8 过表达驱动分解代谢而不降低 Nfic", "GSE104782 / GSE104795", "Mmp3 +5.99、Mmp13 +4.41、Adamts5 +1.52；Nfic P = 0.796"),
    ("NFIC 蛋白在炎症界面更低", "PXD062696 LCM 空间蛋白质组", "log2 −0.34；8/9 例；P = 0.0049"),
    ("S100A9 蛋白在同一界面更高", "PXD062696 LCM 空间蛋白质组", "log2 +0.80；7/8 例；P = 0.0098"),
    ("区分候选物的是门控占据而非亲和力", "2 × 20 ns 显式膜 MD", "Tasquinimod 38%/16%；Deferasirox 14%/10%；Meloxicam 3%/0.5%"),
    ("2 基因分类器可跨队列诊断迁移", "GSE77298、GSE82107、GSE114007", "AUC 0.705 / 0.443 / 0.694；零分布 P = 0.17–0.20；已撤回"),
]
tbl = doc.add_table(rows=len(rows), cols=3)
tbl.style = "Table Grid"
for r, row in enumerate(rows):
    for c, val in enumerate(row):
        cell = tbl.cell(r, c)
        cell.text = val
        for p in cell.paragraphs:
            for run in p.runs:
                if r == 0:
                    run.bold = True
cap._p.addnext(tbl._tbl)

# limitations
i1 = find("1. 缺乏本课题组原创湿实验验证")
i2 = find("6. 横断面研究设计与")
set_text(paras[i1],
    "本研究为计算研究并使用公开数据，未采集新样本。真正需要界定的边界是定量的而非泛泛而谈。滑膜排序是横断面的而非纵向随访，因此阶跃拐点是阶段间对比。软骨拟时序来自单供体，但两基因在软骨细胞中的表达已在 10 例独立供体中重现。基因座层面遗传学仍为名义性（SMR_FDR = 0.7493），4q24 信号呈高 PP.H3（0.570–0.576）。对接仅对固有无序门控（pLDDT = 34.6）的单一构象采样；20 ns 轨迹仅用单一力场且未含结构 Zn2+，分块标准误为朴素逐帧估计的 2–4 倍。蛋白层面支持覆盖 NFIC 与 S100A9，但 SLC39A8 低于已发表 bottom-up 蛋白组检出限。")
set_text(paras[i2],
    "这些边界恰好定义了可用于检验模型的实验：（i）以 Tasquinimod 处理 IL-1β 刺激的人软骨外植体，读出 MMP3、MMP13、ADAMTS5 与 COL2A1/ACAN；（ii）SLC39A8 敲低或门控残基突变，以 Zn2+ 摄取与分解代谢输出为终点；（iii）软骨细胞中 NFIC 的缺失与获得功能，检验两条臂是否保持独立。每一条在表 5 中都有预测方向，因此都是真正的检验而非确认。")
for k in range(i1 + 1, i2):
    paras[k]._element.getparent().remove(paras[k]._element)

# figure 5 legend
replace_para("• 图 5. GSE89408 疾病连续谱阶跃拐点",
    "• 图 5. GSE89408 疾病连续谱阶跃拐点、软骨 ECM 偶联及构成校正后的稳健性。 （A） NFIC 与 SLC39A8 跨越 7 个滑膜阶段（n = 218）的均值 ± SEM 表达轨迹（log2 归一化表达量），展示 Low_Inflam_KOA 向 High_Inflam_RA_like_KOA 处的协同塌陷/骤升。（B） NFIC 和 SLC39A8 与滑膜共享免疫特征（GSE89408）及无监督 ComBat 处理的膝软骨合成/分解代谢基因（GSE114007）之间的 Pearson 相关性热图。（C） High_Inflam_RA_like_KOA vs. Low_Inflam_KOA 与 RA vs. Normal 两个对比在调整 M1/M2 巨噬细胞、浆细胞与活化 CD4 记忆 T 细胞前后的回归系数（灰色为未调整，红色为调整后），误差线为 95% CI；P 值对应调整后模型。（D） 单细胞层面的谱系内对比（RA vs. KOA）：FLS 与 T 细胞中的 NFIC、巨噬细胞与 FLS 中的 SLC39A8，并标注基于秩的 AUC。")

# data availability
i = find("数据与代码可用性")
set_text(paras[i + 1], paras[i + 1].text + "本文新增分析（stage10_hardening.py、stage10b_hardening_stats.py、stage10c_composition.py、stage10d_protein_pairs.py、stage10e_supp_figures.py）及其派生表格见 results/hardening/。蛋白层面分析复用了公开 PRIDE 数据集 PXD062696 与 PXD014666。")

doc.save(DST)
print("saved", DST)
