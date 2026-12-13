import copy
from docx import Document
from docx.text.paragraph import Paragraph

doc = Document("manuscript_polished_ZH_v10.docx")
paras = doc.paragraphs

def find(sub):
    for p in paras:
        if sub in p.text:
            return p
    raise KeyError(sub)

def set_text(p, text):
    runs = p.runs
    if not runs:
        p.add_run(text); return
    runs[0].text = text
    for r in runs[1:]:
        r._element.getparent().remove(r._element)

def insert_after(p, text):
    new_p = copy.deepcopy(p._p)
    p._p.addnext(new_p)
    q = Paragraph(new_p, p._parent)
    set_text(q, text)
    return q

title = find("NFIC 缺失与 SLC39A8（ZIP8）激活分层炎症驱动型膝骨关节炎")
block = [
 "[作者 1]¹，[作者 2]¹，[作者 3]²，[作者 4]¹，*",
 "¹ [科室/学院，单位，城市，国家]",
 "² [科室/学院，单位，城市，国家]",
 "* 通讯作者：[姓名]，[科室/学院，单位，城市，邮编，国家]。电子邮箱：[email@institution]。ORCID：[0000-0000-0000-0000]",
 "短标题：门控占据优先提名 Tasquinimod 用于炎症驱动型 KOA",
 "正文词数：[待补]；图 7 幅；表 5 张；补充图 S1–S12；补充表 S1–S25。",
]
cur = title
for line in block:
    cur = insert_after(cur, line)

before_concl = find("这些边界恰好定义了可用于检验模型的实验")
h = insert_after(before_concl, "4.7 Tasquinimod 的转化前景：临床历程、给药方式与下一步实验")
p1 = insert_after(h,
 "Tasquinimod 最初以口服喹啉-3-甲酰胺类化合物进入临床，其机制是结合 S100A9，该机制在肿瘤学试验之前已在自身免疫模型中被确立[53]。在症状轻微的转移性去势抵抗性前列腺癌中，一项随机 II 期试验报告中位无进展生存 7.6 个月，安慰剂为 3.3 个月（6 个月无进展比例 69% 对 37%）[51]。确证性 III 期试验（n = 1,245）重现了影像学无进展生存获益（7.0 对 4.4 个月；HR 0.64，P < 0.001），但未观察到总生存获益（21.3 对 24.0 个月；HR 1.10，95% CI 0.94–1.28，P = 0.25），且 3 级及以上不良事件更多（42.8% 对 33.6%）[52]。Tasquinimod 因此未获批准，这段临床记录对本研究提出两点启示。")
p2 = insert_after(p1,
 "第一，S100A9 臂是经临床检验的一端，而 SLC39A8 孔道臂仍属结构预测，因此未来试验应以关节局部终点而非生存期来设计。第二，其毒性谱不支持长期全身给药。两点共同指向局部或短程给药：Tasquinimod 为 406 Da 的口服可及小分子，关节腔内注射后具备滑膜滞留的可能性，但目前尚无关节腔制剂或关节药代动力学数据。由表 5 直接衍生的实验因此是：（i）在大动物或尸体关节中开展关节腔药代与耐受性研究；（ii）以 IL-1β 刺激的人软骨外植体加 Tasquinimod，读出 MMP3、MMP13、ADAMTS5、COL2A1 与 ACAN；（iii）SLC39A8 敲低或门控残基突变，以判定孔道占据是否在 S100A9 拮抗之外另有贡献。在上述数据出现之前，Tasquinimod 应表述为经优先排序的重定位候选物，而非治疗药物。")

legends = find("图注说明")
idx = paras.index(legends)
prev = paras[idx - 1]
decl = [
 "声明",
 "伦理批准与参与同意",
 "不适用。本研究仅分析公开、去标识化的人体数据集，不涉及新的受试者、人体组织或动物。",
 "发表同意",
 "不适用。",
 "数据与材料可用性",
 "本文分析的全部数据均可公开获取，具体编号、登录号与分析脚本见上文“数据与代码可用性”。",
 "利益冲突",
 "作者声明不存在利益冲突。",
 "基金资助",
 "[待补：基金来源与项目编号。]",
 "作者贡献",
 "[姓名缩写]：研究构思、方法学、形式分析、初稿撰写。[姓名缩写]：数据整理与可视化。[姓名缩写]：监督指导、经费获取、文稿审阅与修改。全体作者阅读并同意最终稿。",
 "致谢",
 "[待补：不满足作者资格的贡献者、计算资源。]",
 "缩略语表",
 "3D，三维；ADAMTS5，含血小板反应蛋白基序的去整合素金属蛋白酶 5；COL2A1，II 型胶原 α1 链；DIA，数据非依赖采集；DPT，扩散拟时序；eQTL，表达数量性状位点；FLS，成纤维样滑膜细胞；GWAS，全基因组关联研究；IDR，固有无序区；KOA，膝骨关节炎；LCM，激光显微切割；MD，分子动力学；MR，孟德尔随机化；pLDDT，预测局部距离差异检验；RA，类风湿关节炎；scRNA-seq，单细胞 RNA 测序；SMR，基于汇总数据的孟德尔随机化；ZIP8/SLC39A8，溶质载体家族 39 成员 8。",
]
cur = prev
for line in decl:
    cur = insert_after(cur, line)

ref50 = find("50. Gao H")
refs = [
 "51. Pili R, Häggman M, Stadler WM, Gingrich JR, Assikis VJ, Björk A, Nordle O, Forsberg G, Carducci MA, Armstrong AJ. Phase II randomized, double-blind, placebo-controlled study of tasquinimod in men with minimally symptomatic metastatic castrate-resistant prostate cancer. Journal of Clinical Oncology. 2011;29(30):4022–4028. doi:10.1200/JCO.2011.35.6295 (PMID: 21931019).",
 "52. Sternberg C, Armstrong A, Pili R, Ng S, Huddart R, Agarwal N, et al. Randomized, double-blind, placebo-controlled phase III study of tasquinimod in men with metastatic castration-resistant prostate cancer. Journal of Clinical Oncology. 2016;34(22):2636–2643. doi:10.1200/JCO.2016.66.9697 (PMID: 27298414).",
 "53. Björk P, Björk A, Vogl T, Stenström M, Liberg D, Olsson A, Roth J, Ivars F, Leanderson T. Identification of human S100A9 as a novel target for treatment of autoimmune disease via binding to quinoline-3-carboxamides. PLoS Biology. 2009;7(4):e97. doi:10.1371/journal.pbio.1000097 (PMID: 19402754).",
]
cur = ref50
for line in refs:
    cur = insert_after(cur, line)

doc.save("manuscript_polished_ZH_v11.docx")
print("saved ZH v11", len(doc.paragraphs))
