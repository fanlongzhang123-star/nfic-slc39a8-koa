"""Stage 32: first revision pass (logic/claim wording only, EN+ZH 1:1).
No new numerical results are introduced here; donor-level/meta additions are deferred to the next pass.
"""
import os, re, shutil, copy
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
PKG = os.path.join(ROOT, "submission_package", "01_Manuscript")
VER = os.path.join(ROOT, "_versions")
os.makedirs(VER, exist_ok=True)

GENE_TERMS = sorted(["NFIC","SLC39A8","Slc39a8","Nfic","MMP3","Mmp3","MMP13","Mmp13","ADAMTS5","Adamts5","SOX9","Sox9","TCF7L1","Tcf7l1","COL2A1","Col2a1","ACAN","Acan","S100A9","S100a9","TLR4","Tlr4","TFRC","SELL","CSF1","BATF","CEBPB","NR2F2","RXRA","STAT2","KLF4","PRDM14","WT1","MTF1","Mtf1","ZIP8","Zip8","Mmp3","Mmp13","Adamts5"], key=len, reverse=True)
GENE_RE = re.compile(r"(?i)\b(" + "|".join(re.escape(g) for g in GENE_TERMS) + r")\b")

def make_run(text, rpr, italic=None):
    r = OxmlElement("w:r")
    if rpr is not None:
        rpr2 = copy.deepcopy(rpr)
        # remove existing italic and bold? keep bold; set italic per segment
        for tag in ("w:i", "w:iCs"):
            for el in rpr2.findall(qn(tag)):
                rpr2.remove(el)
        if italic:
            rpr2.append(OxmlElement("w:i"))
        r.append(rpr2)
    t = OxmlElement("w:t")
    t.set(qn("xml:space"), "preserve")
    t.text = text
    r.append(t)
    return r

def replace_in_paragraph(p, old, new):
    runs = p.runs
    if not runs:
        return False
    full = "".join(r.text for r in runs)
    if old not in full:
        return False
    start = full.find(old); end = start + len(old)
    # run boundaries
    pos = 0; spans = []
    for i, r in enumerate(runs):
        rs = pos; re_ = pos + len(r.text); spans.append((rs, re_)); pos = re_
    si = next(i for i, (a,b) in enumerate(spans) if a <= start < b or (a == b == start))
    ei = next(i for i, (a,b) in enumerate(spans) if a < end <= b or (a == b == end))
    so = start - spans[si][0]; eo = end - spans[ei][0]
    prefix = runs[si].text[:so]; suffix = runs[ei].text[eo:]
    base_rpr = runs[si]._element.rPr
    new_elems = []
    if prefix:
        new_elems.append(make_run(prefix, runs[si]._element.rPr, italic=True if (runs[si].italic is True) else False))
    # segments of replacement; italics for gene tokens
    last = 0
    for m in GENE_RE.finditer(new):
        if m.start() > last:
            seg = new[last:m.start()]
            new_elems.append(make_run(seg, base_rpr, italic=False))
        new_elems.append(make_run(m.group(0), base_rpr, italic=True))
        last = m.end()
    if last < len(new):
        new_elems.append(make_run(new[last:], base_rpr, italic=False))
    if suffix:
        new_elems.append(make_run(suffix, runs[ei]._element.rPr, italic=True if (runs[ei].italic is True) else False))
    anchor = runs[si]._element
    for el in new_elems:
        anchor.addprevious(el)
    for i in range(si, ei + 1):
        el = runs[i]._element
        el.getparent().remove(el)
    return True

EN = [
("chronic inflammation converts low-inflammation KOA into an RA-like, high-inflammation synovial state; forward Mendelian randomization found no effect of RA liability on primary KOA (OR = 1.007, P = 0.50), pointing to a local synovial-to-cartilage circuit rather than shared polygenic susceptibility.",
 "chronic inflammation is associated with a low-inflammation KOA to RA-like, high-inflammation synovial state; forward Mendelian randomization found no detectable effect of RA liability on primary KOA (OR = 1.007, P = 0.50), consistent with a local synovial-to-cartilage circuit; shared polygenic architecture was not directly tested."),
("(2) Two parallel effector arms downstream of IL-1β in chondrocytes:", "(2) Two parallel effector arms downstream of IL-1β in chondrocytes (model):"),
("the juxtamembrane/intracellular intrinsically disordered SLC39A8 224–296 gate (schematically depicted at the pore entrance) is the druggable site;",
 "the juxtamembrane/intracellular intrinsically disordered SLC39A8 224–296 gate (schematically depicted at the pore entrance) is a candidate druggable site;"),
("among the three simulated candidates only Tasquinimod holds the gate closest to the pore (≥2 canonical contacts in 38%/16% of frames), Meloxicam binds without retaining pore contact, and Deferasirox is the most favourable energetic partner yet sits farthest.",
 "among the three simulated candidates Tasquinimod showed the highest gate occupancy (≥2 canonical contacts in 38%/16% of frames), Meloxicam stayed bound without retaining pore contact, and Deferasirox had the most favorable MM interaction energy yet sat farthest."),
("Tasquinimod additionally blocks macrophage S100A9–TLR4 signalling.", "Tasquinimod-mediated blockade of macrophage S100A9–TLR4 signalling remains a hypothesis."),
("Six public Gene Expression Omnibus cohorts (n = 359) were integrated into five datasets with 17,625 single cells analysed by tissue.",
 "Six public bulk Gene Expression Omnibus cohorts (n = 359) were organized into five analytical datasets; 17,625 single cells from two additional 10x Genomics datasets were analysed by tissue, with a separate 10-donor cartilage cohort for generalisation."),
("and KOA synovium split into a high-inflammation, RA-like group (n = 12) and a low-inflammation group (n = 10).",
 "and in GSE89408 KOA synovium split into a high-inflammation, RA-like group (n = 12) and a low-inflammation group (n = 10); this binary split did not replicate in the 20 discovery microarray OA samples (1 high, 19 low)."),
("Of 289 cross-disease candidates, 28 hub genes emerged, led by SLC39A8 (rank 1, P = 1.81 × 10-6) and NFIC (rank 17).",
 "Of 289 cross-disease candidates, 28 hub genes emerged, with SLC39A8 ranked first (P = 1.81 × 10-6) and NFIC seventeenth but the second-ranked expressed master transcription factor."),
("identifying two parallel arms.", "consistent with two parallel arms."),
("Forward MR showed no effect of RA liability on KOA (OR = 1.007, P = 0.50; random-effects 95% CI excluding ORs above 1.04); no locus survived SMR correction.",
 "Forward MR showed no detectable causal effect of RA liability on primary KOA (OR = 1.007, P = 0.50; random-effects 95% CI excluding ORs above 1.04); shared polygenicity was not tested; no locus survived SMR correction."),
("among three candidates only Tasquinimod held gate occupancy (38%/16% of frames), while Deferasirox bound most favourably yet sat farthest.",
 "among three candidates Tasquinimod showed the highest gate occupancy (38%/16% of frames), while Deferasirox had the most favorable MM interaction energy yet sat farthest."),
("NFIC loss and SLC39A8 activation mark the inflammatory conversion to RA-like KOA as parallel outputs of synovial inflammation, not shared polygenic liability. Gate occupancy, not static affinity, nominates Tasquinimod, a clinical S100A9 antagonist, as a lead coupling macrophage-directed anti-inflammatory action with SLC39A8 pore blockade.",
 "NFIC loss and SLC39A8 activation mark the transition to RA-like KOA as parallel outputs of synovial inflammation; forward MR detected no causal effect of RA liability on primary KOA and did not test shared polygenicity. Dynamic gate occupancy supports Tasquinimod, a clinically tested S100A9-binding agent, as a lead candidate coupling a proposed macrophage-directed S100A9–TLR4 effect with SLC39A8 pore occupancy; functional blockade of the channel remains to be tested."),
("with StandardScaler() embedded strictly inside scikit-learn Pipeline folds to prevent feature-scaling leakage:",
 "with StandardScaler() embedded inside scikit-learn Pipeline folds; because the 289-gene candidate set was itself derived from these discovery data, this is a discovery-level ranking rather than an unbiased performance estimate:"),
("a pre-specified sensitivity analysis removed genes annotated to KEGG Cell cycle", "a sensitivity analysis removed genes annotated to KEGG Cell cycle"),
("either as a pre-specified four-covariate set or one fraction at a time", "either as a four-covariate set or one fraction at a time"),
("Consensus clustering of the 22 GSE89408 OA synovial biopsies cleanly partitioned them into High_Inflam_RA_like_KOA (n = 12) and Low_Inflam_KOA (n = 10) (Figure 1D).",
 "Consensus clustering of the 22 GSE89408 OA synovial biopsies cleanly partitioned them into High_Inflam_RA_like_KOA (n = 12) and Low_Inflam_KOA (n = 10) (Figure 1D). Applying the same procedure to the 20 discovery microarray OA samples yielded 19 Low and 1 High, indicating that the binary high-inflammation subtype is specific to the GSE89408 RNA-seq cohort; the continuous shared-immune score was used for cross-cohort comparisons."),
("Evaluating the candidate set in leakage-free 10-fold cross-validation", "Evaluating the candidate set in discovery-level 10-fold cross-validation"),
("Shared RA polygenic liability is therefore excluded as an explanation of the synovial switch at the resolution this instrument set supports, whereas",
 "No causal effect of RA liability on primary KOA was detected at this instrument strength; shared polygenic architecture was not tested and cannot be excluded by these MR estimates, whereas"),
("Within single cells, NFIC was lower in RA than KOA FLS (AUC = 0.34, P < 0.001) and T cells (AUC = 0.44, P < 0.001), whereas SLC39A8 was higher in RA macrophages (AUC = 0.69, P < 0.001) and marginally lower in FLS (AUC = 0.49) (Figure 5D). The associations therefore carry a cell-intrinsic component in addition to any compositional shift.",
 "At the cell level, NFIC was lower in RA than KOA FLS (AUC = 0.34, cell-level P < 0.001) and T cells (AUC = 0.44, P < 0.001), and SLC39A8 was higher in RA macrophages (AUC = 0.69, P < 0.001) (Figure 5D). Because these cell-level tests treat cells as independent and the RA and KOA samples derive from only 2 and 3 donors, respectively, they establish within-lineage expression differences but not donor-level replication; a donor-level sensitivity analysis of the same five donors showed direction consistency for FLS NFIC and macrophage SLC39A8/S100A9 but was underpowered, whereas T-cell NFIC was not consistent."),
("All three ligands stayed bound, but only Tasquinimod held the vestibule.", "All three ligands stayed bound, but Tasquinimod showed the highest and most persistent gate occupancy."),
("drifting outward from 0.93 nm over the first 5 ns to 1.16 nm over the last 5 ns", "drifting outward from 1.04 nm over the first 5 ns to 1.12 nm over the last 5 ns"),
("only Tasquinimod achieves both.", "Tasquinimod showed the highest gate occupancy."),
("3.10 Predictions Were Written Before the Tests, Including One That Failed", "3.10 Predictions and Outcomes, Including One That Failed"),
("The two-arm model implies predictions that could have failed. Six were confirmed:", "The two-arm model generated a set of predictions that could have failed. Six were supported:"),
("A seventh prediction, that the 2-gene classifier would transport diagnostically, was rejected and the corresponding claim removed.", "A seventh prediction, that the 2-gene classifier would transport diagnostically, was not supported and the corresponding claim removed."),
("and gate occupancy, not static affinity, would separate the simulated candidates.", "and gate occupancy, not static interaction energy, would separate the simulated candidates."),
("Table 5. Pre-specified predictions, the data used to test them, and outcomes.", "Table 5. Predictions tested and outcomes."),
("Conceptually, rather than shared systemic polygenic inheritance, secondary KOA in inflamed joints appears to be triggered when", "Conceptually, independent of any shared systemic polygenic architecture, secondary KOA in inflamed joints appears to be triggered when"),
("S100A9 independently ranked #2 overall in our leakage-free ML screen", "S100A9 independently ranked #2 overall in our discovery ML screen"),
("What separates these compounds is not static affinity, therefore, but retention of the open gate.", "The dynamic trajectories therefore support retention of the open gate as the discriminating feature; static Vina scores alone do not report retention."),
("both behave as parallel effector arms of a common upstream inflammatory signal, converging on the same matrix-degrading program.", "these data are consistent with parallel effector arms of a common upstream inflammatory signal converging on the same matrix-degrading program, although the NFIC arm remains a model because NFIC itself was not functionally perturbed."),
("NFIC carries only 6 the candidate set targets", "NFIC carries only 6 candidate-set targets"),
("under leakage-free validation rules", "using external validation of frozen models with explicit null calibration"),
("Further, 20 ns explicit-membrane molecular dynamics simulations across two independent replicas identify Tasquinimod as the only candidate among the three tested that sustains gate occupancy,",
 "Further, 20 ns explicit-membrane molecular dynamics simulations across two independent replicas showed that Tasquinimod had the highest and most persistent gate occupancy among the three tested,"),
("Dynamic gate occupancy, rather than static interaction energy, thus prioritizes Tasquinimod", "Dynamic gate occupancy thus prioritizes Tasquinimod"),
("Because Tasquinimod was developed as an S100A9 antagonist and S100A9 itself ranked second in our leakage-free screen, the same molecule couples macrophage-directed anti-inflammatory action to SLC39A8 gate occupancy, making it a dual-target repurposing candidate rather than a purely structural hit.",
 "Because Tasquinimod was developed as an S100A9 antagonist and S100A9 itself ranked second in our discovery screen, the same molecule is proposed to couple macrophage-directed anti-inflammatory action to SLC39A8 gate occupancy, making it a dual-target repurposing hypothesis rather than a purely structural hit."),
("Following the pre-specified removal of these genes", "Following removal of these genes"),
]

ZH = [
("慢性炎症使低炎症型 KOA 转变为类 RA 的高炎症滑膜状态；正向孟德尔随机化未检出 RA 遗传易感性对原发性 KOA 的效应（OR = 1.007，P = 0.50），提示驱动因素位于滑膜至软骨的局部环路。",
 "慢性炎症与低炎症型 KOA 向类 RA 高炎症滑膜状态相关；正向孟德尔随机化未检出 RA 遗传易感性对原发性 KOA 的因果效应（OR = 1.007，P = 0.50），与滑膜至软骨的局部环路一致；未直接检验共享多基因结构。"),
("（2）软骨细胞中 IL-1β 下游的两条平行效应臂：", "（2）软骨细胞中 IL-1β 下游的两条平行效应臂（模型）："),
("三个模拟候选物中仅 Tasquinimod 持续占据门控且距孔道最近（≥2 个经典孔道接触的帧比例为 38%/16%），Meloxicam 结合但不保留孔道接触，Deferasirox 结合能最有利却距孔道最远。Tasquinimod 还可阻断巨噬细胞 S100A9–TLR4 信号。",
 "三个模拟候选物中 Tasquinimod 的门控占据率最高且距孔道最近（≥2 个经典孔道接触的帧比例为 38%/16%），Meloxicam 结合但不保留孔道接触，Deferasirox 的 MM 相互作用能最有利却距孔道最远。Tasquinimod 对巨噬细胞 S100A9–TLR4 的阻断仍为假说。"),
("SLC39A8 近膜/胞内内在无序的 224–296 门控区（示意图中简化描绘于孔道入口处）是可成药位点；", "SLC39A8 近膜/胞内内在无序的 224–296 门控区（示意图中简化描绘于孔道入口处）是候选可成药位点；"),
("整合 6 个公开 GEO 转录组队列（n = 359）与 17,625 个单细胞（按组织分别解析）为 5 个分析数据集。", "将 6 个公开 bulk GEO 队列（n = 359）整理为 5 个分析数据集；另对来自 2 个 10x Genomics 数据集的 17,625 个单细胞按组织解析，并以 10 例供体软骨队列作泛化验证。"),
("14 项滑膜免疫特征沿正常、KOA、RA 单调升高，KOA 滑膜分为高炎症类 RA 组（n = 12）与低炎症组（n = 10）。",
 "14 项滑膜免疫特征沿正常、KOA、RA 单调升高；在 GSE89408 中 KOA 滑膜分为高炎症类 RA 组（n = 12）与低炎症组（n = 10）；该二分在 20 例发现期芯片 OA 样本中未复现（1 例高、19 例低）。"),
("289 个跨疾病候选中得出 28 个枢纽基因，以 SLC39A8（第 1，P = 1.81 × 10-6）与 NFIC（第 17）居前。", "289 个跨疾病候选中得出 28 个枢纽基因，SLC39A8 排名第 1（P = 1.81 × 10-6），NFIC 排名第 17 但为第 2 位滑膜表达主转录因子。"),
("提示两条平行效应臂。", "与两条平行效应臂一致。"),
("正向 MR 未检出 RA 遗传易感性对原发性 KOA 的效应（OR = 1.007，P = 0.50）；其随机效应 95% 置信区间可排除大于 1.04 的因果优势比；无基因座通过 SMR 校正。",
 "正向 MR 未检出 RA 遗传易感性对原发性 KOA 的因果效应（OR = 1.007，P = 0.50）；其随机效应 95% 置信区间可排除大于 1.04 的因果优势比；未检验共享多基因结构；无基因座通过 SMR 校正。"),
("三个模拟候选物中仅 Tasquinimod 保持门控占据（≥2 个接触帧 38%/16%），Deferasirox 结合能最有利却距孔道最远。",
 "三个模拟候选物中 Tasquinimod 的门控占据率最高（≥2 个接触帧 38%/16%），Deferasirox 的 MM 相互作用能最有利却距孔道最远。"),
("NFIC 缺失与 SLC39A8 激活是滑膜炎症向类 RA 型 KOA 转换的平行输出，而非共享多基因易感。决定先导分子的不是静态亲和力而是门控占据，据此提名临床阶段 S100A9 拮抗剂 Tasquinimod 进入实验检验——其巨噬细胞抗炎作用与 SLC39A8 孔道占据构成双靶点。",
 "NFIC 缺失与 SLC39A8 激活是滑膜炎症向类 RA 型 KOA 转换的平行输出；正向 MR 未检出 RA 遗传易感性对原发性 KOA 的因果效应，且未检验共享多基因结构。动态门控占据支持将临床上已测试的 S100A9 结合剂 Tasquinimod 作为先导候选——其巨噬细胞 S100A9–TLR4 作用仍为假说，与 SLC39A8 孔道占据共同构成双靶点假说；通道功能阻断尚待验证。"),
("并将 StandardScaler() 严格嵌入 scikit-learn Pipeline 内部折叠中以杜绝特征缩放泄露：", "并将 StandardScaler() 嵌入 scikit-learn Pipeline 内部折叠中；由于 289 基因候选集本身由发现数据衍生，这一步是发现层排序，而非无偏性能估计："),
("我们在预设敏感性分析中将注释至 KEGG Cell cycle", "我们在敏感性分析中将注释至 KEGG Cell cycle"),
("Bulk 关联在两个对比中分别按预设的四变量组合逐项调整 CIBERSORT 细胞分数", "Bulk 关联在两个对比中分别按四变量组合逐项调整 CIBERSORT 细胞分数"),
("对 GSE89408 的 22 例 OA 滑膜活检样本进行共识聚类，将其清晰划分为 High_Inflam_RA_like_KOA（n = 12）与 Low_Inflam_KOA（n = 10）两个亚群（图 1D）。",
 "对 GSE89408 的 22 例 OA 滑膜活检样本进行共识聚类，将其清晰划分为 High_Inflam_RA_like_KOA（n = 12）与 Low_Inflam_KOA（n = 10）两个亚群（图 1D）。将同一流程应用于 20 例发现期芯片 OA 样本，得到 19 例低炎症、1 例高炎症，提示该二元高炎症亚型为 GSE89408 RNA-seq 队列所特有；跨队列比较因此采用连续 shared-immune 评分。"),
("在无泄露 10 折交叉验证框架下", "在发现层 10 折交叉验证框架下"),
("因此在本工具变量集所能达到的分辨率下，RA 共享多基因易感性被排除为滑膜开关的解释；反向前向（原发 KOA 易感性指向 RA）仍为正值",
 "因此在本工具变量集所能达到的分辨率下，未检出 RA 遗传易感性对原发性 KOA 的因果效应；共享多基因结构未检验，不能据此排除；反向前向（原发 KOA 易感性指向 RA）仍为正值"),
("在单细胞层面，RA 的 FLS（AUC = 0.34，P < 0.001）与 T 细胞（AUC = 0.44，P < 0.001）中 NFIC 低于 KOA，而 RA 巨噬细胞中 SLC39A8 高于 KOA（AUC = 0.69，P < 0.001），FLS 中则略低（AUC = 0.49）（图 5D）。可见这些关联除构成变化外还包含细胞内在成分。",
 "在细胞水平上，RA 的 FLS（AUC = 0.34，细胞水平 P < 0.001）与 T 细胞（AUC = 0.44，P < 0.001）中 NFIC 低于 KOA，而 RA 巨噬细胞中 SLC39A8 高于 KOA（AUC = 0.69，P < 0.001）（图 5D）。由于细胞水平检验将细胞视为独立样本，且 RA 与 KOA 分别仅来自 2 与 3 名供体，这些结果只能说明谱系内表达差异，不能作为供体水平重复的证据；对同一 5 名供体的供体水平敏感性分析显示，FLS NFIC 与巨噬细胞 SLC39A8/S100A9 方向一致但统计效能不足，T 细胞 NFIC 则不一致。"),
("三种配体均维持结合状态，但仅 Tasquinimod 持续占据前庭门控。", "三种配体均维持结合状态，但 Tasquinimod 的门控占据率最高且最持久。"),
("在前 5 ns 为 0.93 nm，在最后 5 ns 向外漂移至 1.16 nm", "在前 5 ns 为 1.04 nm，在最后 5 ns 向外漂移至 1.12 nm"),
("且唯有 Tasquinimod 同时具备这两种能力。", "且 Tasquinimod 的门控占据率最高。"),
("3.10 预测先于检验写下，其中包括一条未通过的预测", "3.10 预测与结果，其中包括一条未获支持的预测"),
("双臂模型给出了一组本可以失败的预测。六条得到确认：", "双臂模型给出了一组本可以失败的预测。六条得到支持："),
("区分模拟候选物的应是门控占据而非静态亲和力。", "区分模拟候选物的应是门控占据而非静态相互作用能。"),
("第七条预测——2 基因分类器可跨队列诊断迁移——被否定，相应结论已撤回。", "第七条预测——2 基因分类器可跨队列诊断迁移——未获支持，相应结论已撤回。"),
("表 5. 预设预测、检验所用数据与结果。", "表 5. 预测检验与结果。"),
("从概念上看，慢性炎症关节中继发的 KOA 并非源于共享的系统性多基因遗传，而更可能是当", "从概念上看，在不能排除共享系统性多基因结构的前提下，慢性炎症关节中继发的 KOA 更可能是当"),
("S100A9 在本研究无泄露机器学习筛选中独立高居总榜第 2", "S100A9 在本研究发现层机器学习筛选中独立高居总榜第 2"),
("因此，真正将三者区隔开来的不是静态亲和力，而是对开放门控的滞留占据能力。", "因此，动态轨迹支持将开放门控的滞留占据能力作为区分三者的特征；静态 Vina 打分本身并不报告这种滞留。"),
("二者共同作为同一上游炎症信号的平行效应臂，汇聚于相同的软骨基质降解程序。", "这些数据与同一上游炎症信号下的平行效应臂一致，二者汇聚于相同的软骨基质降解程序；但 NFIC 臂仍为模型，因为 NFIC 本身尚未被功能性扰动。"),
("本研究在严格防信息泄露的验证规则下，整合了", "本研究整合了"),
("进一步的 2 × 20 ns 显式膜分子动力学模拟证实，在所测试的三个代表性化合物中，唯有 Tasquinimod 能够持续维持门控占据；", "进一步的 2 × 20 ns 显式膜分子动力学模拟显示，在所测试的三个代表性化合物中，Tasquinimod 的门控占据率最高且最持久；"),
("因此，动态门控占据率而非静态相互作用能支持优先推进 Tasquinimod 开展后续实验验证", "因此，动态门控占据率支持优先推进 Tasquinimod 开展后续实验验证"),
("由于 Tasquinimod 本身即为 S100A9 拮抗剂，而 S100A9 在无泄露筛选中位列第二，同一分子可同时实现巨噬细胞方向的抗炎作用与 SLC39A8 门控占据，属双靶点老药新用候选，而非纯结构命中。", "由于 Tasquinimod 本身即为 S100A9 拮抗剂，而 S100A9 在发现层筛选中位列第二，同一分子被提出可同时实现巨噬细胞方向的抗炎作用与 SLC39A8 门控占据，属双靶点老药新用假说，而非纯结构命中。"),
("按预设方案剔除上述细胞周期基因后", "剔除上述细胞周期基因后"),
]

def apply(path, repl, tag, backup_name):
    shutil.copy2(path, os.path.join(VER, backup_name))
    d = Document(path)
    unmatched = []
    count = 0
    for old, new in repl:
        hit = False
        for p in d.paragraphs:
            if replace_in_paragraph(p, old, new):
                hit = True; count += 1; break
        if not hit:
            unmatched.append(old[:100])
    d.save(path)
    print(tag, "replacements applied", count, "/", len(repl), "unmatched", len(unmatched))
    for u in unmatched: print("  MISS:", u)
    return unmatched

en_path = os.path.join(PKG, "Manuscript_EN_JTM_v18.docx")
zh_path = os.path.join(PKG, "Manuscript_ZH_v16.docx")
u1 = apply(en_path, EN, "EN", "Manuscript_EN_JTM_v18_pre_logic.docx")
u2 = apply(zh_path, ZH, "ZH", "Manuscript_ZH_v16_pre_logic.docx")
shutil.copy2(en_path, os.path.join(ROOT, "manuscript_polished_EN_v18.docx"))
shutil.copy2(zh_path, os.path.join(ROOT, "manuscript_polished_ZH_v16.docx"))
print("done")
