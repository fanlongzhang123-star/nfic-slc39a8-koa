
# -*- coding: utf-8 -*-
import re
from docx import Document

EN = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
ZH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v15.docx"
de = Document(EN); pe = de.paragraphs
start_en = next(i for i, p in enumerate(pe) if p.text.strip() == "References")
en_refs = [p.text.strip() for p in pe[start_en+1:] if re.match(r"^\d+\.\s", p.text.strip())]

d = Document(ZH); ps = d.paragraphs

def setp(i, t):
    p = ps[i]
    if p.runs:
        p.runs[0].text = t
        for r in p.runs[1:]:
            r._element.getparent().remove(r._element)
    else:
        p.add_run(t)

def sub(i, old, new):
    t = ps[i].text
    if old not in t:
        print("MISS P%03d: %s" % (i, old[:40])); return 0
    setp(i, t.replace(old, new)); return 1

ok = 0
ok += sub(5, "正文词数：[待补]", "正文词数：12,380（英文版正文，Introduction–Conclusions）")
ok += sub(15, "其 95% 置信区间可排除大于 1.04 的因果优势比", "其随机效应 95% 置信区间可排除大于 1.04 的因果优势比")
ok += sub(35, "（Garcia-Alonso et al., 2019；stage3_upstream_regulators.py）", "（Garcia-Alonso et al., 2019；Han et al., 2018；stage3_upstream_regulators.py）")
ok += sub(52, "：GSE104782、GSE104795（腺病毒", "：GSE104795（腺病毒")
ok += sub(69, "其经审校的 119 个 DoRothEA/TRRUST 调控子靶基因直接涵盖软骨与基质稳态基因，包括 MATN1、COL1A1、COL18A1、ITGA5、KLF4、PDGFRA 与 CCL2",
              "其经审校的 113 个人类 DoRothEA/TRRUST 调控子靶基因（其中 99 个可在滑膜表达背景中检出）直接涵盖软骨与基质稳态基因，包括 MATN1、COL1A1、COL18A1、ITGA5 与 CCL2")
ok += sub(87, "以及外部 GPL570 滑膜验证系列（GSE77298 + GSE82107，n = 40：NFIC 与共享免疫 Z 分数 r = −0.773，P = 5.10 × 10-9 [仅在 GSE82107 KOA 滑膜内部亦达 r = −0.501，P = 0.0407]；SLC39A8 r = +0.399，P = 0.0107）中均得到独立复现。",
              "以及（以较弱、斜率衰减的形式）外部 GPL570 滑膜验证系列（GSE77298 + GSE82107，n = 40：NFIC 与队列内共享免疫 Z 分数 r = −0.639，P = 9.4 × 10-6；SLC39A8 r = +0.334，P = 0.035；仅在 GSE82107 内部相关减弱为 NFIC r = −0.475，P = 0.054、SLC39A8 r = +0.262，P = 0.31）中均得到独立复现。")
ok += sub(89, "——这正是阶跃拐点模型的预期结果：GSE82107 活检样本整体处于低基线免疫浸润状态（共享免疫 Z 分数均值 +0.126 vs. 正常组 −0.180），而在跨越滑膜炎症阈值之前，Low_Inflam_KOA 的 NFIC 与 SLC39A8 本就与正常滑膜无异。",
              "——这正是阶跃拐点模型的预期结果：未分层的 GSE82107 KOA 滑膜相对其自身正常对照仅有轻度且不显著的免疫评分升高（Δz = 0.71，Welch P = 0.069），两个基因在组水平也几乎无偏移（NFIC Δz = 0.03；SLC39A8 Δz = −0.29），因此以低炎症至高炎症阶跃为判据的 2 基因分类器没有可利用的组间信号。换言之，组水平区分依赖炎症分层而非疾病标签，这正是阶跃拐点模型的预测。")
ok += sub(91, "在其六跨膜螺旋结构域", "在其有序跨膜支架")
ok += sub(93, "深嵌于 HEXPH 门控区", "深嵌于 HEXPH 门控区（即以 His314 为中心的 HExxH 型锌结合基序）")
ok += sub(104, "在 GSE104782、GSE104795（Ad-Zip8", "在 GSE104795（Ad-Zip8")
ok += sub(110, "仅在截短 TM_core 构建体的六条核心螺旋上取平均", "仅在截短 TM_core 构建体的核心跨膜螺旋上取平均")
ok += sub(111, "仅 4 个略有变差（Celastrol +2.55、Celecoxib +0.74、Deferasirox +0.39、Methotrexate +0.03",
               "仅 6 个略有变差（Celastrol +2.55、Icariin +2.12、Minocycline +1.55、Celecoxib +0.74、Deferasirox +0.39、Methotrexate +0.03")
ok += sub(122, "（界值 1.03）", "（随机效应界值 1.04）")
ok += sub(132, "NFIC r = −0.41 至 −0.63", "NFIC r = −0.44 至 −0.63")
ok += sub(132, "（r = −0.41 至 −0.63）", "（r = −0.44 至 −0.63）")

# methods sentence appended to 2.2
t32 = ps[32].text
if "stage21_external_immune_coupling.py" not in t32:
    setp(32, t32.rstrip() + " 我们以完全相同设置在两个外部 GPL570 队列中重算了同一套 11 项 ssGSEA 特征，按队列内 z 分数标准化后取均值作为共享免疫评分，并与队列内标准化后的 NFIC、SLC39A8 表达做 Pearson 相关（stage21_external_immune_coupling.py；逐样本与逐检验结果存于 results/stage5/external_immune_coupling_*.csv）。")
    ok += 1

# Fig S3 / Table S14b citations
t87 = ps[87].text
if "附图 S3A–D" not in t87 and t87.rstrip().endswith("（图 5B）。"):
    setp(87, t87.rstrip()[:-1] + "；软骨相关性背后的患者水平回归见附图 S3A–D。")
    ok += 1
t92 = ps[92].text
if "附图 S3E–F" not in t92:
    t92n = t92.replace("（图 6A 与图 S9B，表 4）", "（图 6A、附图 S9B、附图 S3E–F，表 4）", 1)
    if t92n != t92:
        setp(92, t92n); ok += 1
t75 = ps[75].text
if "附表 S14b" not in t75 and "离群" in t75:
    t75n = re.sub(r"未检测到离群 SNP。", "未检测到离群 SNP；68 个工具变量见附表 S14b。", t75, count=1)
    if t75n != t75:
        setp(75, t75n); ok += 1

# authors' contributions
setp(163, "【作者 1】（第一作者）：研究构思、方法学、形式分析、调查、可视化、初稿撰写。【作者 2】：数据整理、软件、验证、可视化。【作者 3】：形式分析、资源、初稿撰写、审阅与修改。【作者 4】（通讯作者）：研究构思、监督指导、项目管理、经费获取、撰写与修改。全体作者阅读并同意最终稿。")
ok += 1

# merged data availability
merged = ("本研究分析的全部公开转录组、单细胞、遗传学、蛋白质组与扰动数据集均可从以下登录号自由获取："
          "GEO（GSE55235、GSE55457、GSE89408、GSE77298、GSE82107、GSE114007、GSE200815、GSE152805、GSE104782、GSE104795、GSE104793）、"
          "BioProject（PRJNA413833、PRJNA413832）、GWAS Catalog（GCST90132223、GCST90132222、GCST90566800、GCST90134290、GCST90476383、GCST90018962、GCST90018967、GCST90018968）、"
          "eQTL Catalogue（QTD000356、QTD000021、QTD000006、QTD000001、QTD000216）、PRIDE（PXD062696、PXD014666）、AlphaFold DB（Q9C0K1、P08651）及 PubChem（CID 编号见表 4 与附表 S21）。"
          "可重复分析流程、绘图脚本及派生汇总表已归档于 [投稿前填入 GitHub/Zenodo 仓库链接与 DOI]，按相对路径组织于 scripts/（stage1_preprocess.py 至 stage21_external_immune_coupling.py，以及 stage4_smr_coloc_cis_mr.py、stage6_perturbation_validation.py、stage10_hardening.py、run_slc39a8_docking.py、analyze_docking_interactions.py、generate_manuscript_figures.py、generate_supplementary_figures.py 与 build_supplementary_tables.py）、"
          "results/（包括 results/stage5/external_immune_coupling_tests.csv、results/docking/slc39a8_vina_screening_results.csv、results/docking/slc39a8_3d_interactions.csv、results/docking_full/redock_scores.csv、results/docking_full/pose_localisation.csv、results/perturbation/Table_S23_core_gene_perturbation.csv、results/perturbation/Table_S23b_module_gsea_and_cellcycle_sensitivity.csv、results/md/analysis/ligand_retention_summary.csv、results/md/analysis/mm_energy_summary.csv、results/md/analysis/contact_occupancy_statistics.csv、results/md/analysis/ligand_pore_distance.csv、results/md/analysis/replica_comparison.csv 与 results/verified_manuscript_stats_summary.txt），"
          "以及 supplementary_materials/Supplementary_Tables_S1_to_S25.xlsx。分子动力学轨迹（每体系约 1.5 GB）可向通讯作者合理索取。")
setp(157, merged); ok += 1
for idx in (177, 176):
    el = ps[idx]._element
    el.getparent().remove(el)

d.save(ZH)
print("ZH content edits applied:", ok, "| paras now:", len(Document(ZH).paragraphs))
