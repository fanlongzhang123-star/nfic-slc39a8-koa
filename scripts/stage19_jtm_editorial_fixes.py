"""Stage 19: JTM editorial polish across EN (v17), ZH (v15), Supplementary Information DOCX/MD,
Cover Letter, and Checklist (addressing items 1-5 while keeping Table 7 in main text per item 6)."""
import os
import shutil
from docx import Document

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PKG = os.path.join(ROOT, "submission_package")
SUB_JTM = os.path.join(ROOT, "submission_JTM")
SUPP_DIR = os.path.join(ROOT, "supplementary_materials")

EN_TITLE = ("NFIC loss and SLC39A8 activation in inflammation-driven knee osteoarthritis: "
            "an integrative multi-omics and structure-based target prioritization study")


def set_para_text(p, text):
    runs = p.runs
    if not runs:
        p.add_run(text)
        return
    runs[0].text = text
    for r in runs[1:]:
        r._element.getparent().remove(r._element)


def set_cell_text(cell, text):
    for p in cell.paragraphs:
        if p.text.strip():
            set_para_text(p, text)
            return
    if cell.paragraphs:
        set_para_text(cell.paragraphs[0], text)


def patch_en_manuscript(path):
    doc = Document(path)
    paras = doc.paragraphs

    # 1. Table 1 (doc.tables[0]) - replace ROC & DCA external validation with null-calibrated classifier audit
    t0 = doc.tables[0]
    for row in t0.rows:
        c_acc = row.cells[1].text.strip()
        c_use = row.cells[5].text.strip()
        if c_acc == "GSE77298" and "ROC & DCA" in c_use:
            set_cell_text(row.cells[5], "Single-gene transfer & null-calibrated classifier audit")
        elif c_acc == "GSE114007" and "ROC & DCA" in c_use:
            set_cell_text(row.cells[5], "Cartilage ECM coupling & null-calibrated classifier audit")

    # 2. Paragraph replacements
    for p in paras:
        t = p.text
        if not t.strip():
            continue
        orig = t

        # Item 3.1: Graphical Abstract caption (P8)
        if t.startswith("Graphical abstract. (1) The synovial inflammation switch:"):
            t = t.replace(
                "the intrinsically disordered SLC39A8 224–296 gate is the druggable site;",
                "the juxtamembrane/intracellular intrinsically disordered SLC39A8 224–296 gate (schematically depicted at the pore entrance) is the druggable site;"
            )

        # Item 3.1: Section 2.6 (P48)
        if "identified a low-confidence disordered intracellular segment (residues 224–296" in t:
            t = t.replace(
                "identified a low-confidence disordered intracellular segment (residues 224–296, with its lowest-confidence core spanning residues 254–262, pLDDT < 42) intruding into the transmembrane cavity.",
                "identified a low-confidence juxtamembrane/intracellular disordered segment (residues 224–296, with its lowest-confidence core spanning residues 254–262, pLDDT < 42) projecting into the central transmembrane permeation vestibule (schematically depicted at the pore entrance in the Graphical Abstract)."
            )

        # Item 2: Section 2.9 atom count (65,608–65,645 -> 65,608–65,654)
        if "65,608–65,645 atoms" in t:
            t = t.replace("65,608–65,645 atoms", "65,608–65,654 atoms")

        # Item 3.2: Section 3.5 Figure 5C P-value alignment (P < 0.001 -> P < 10-15)
        if "In RA vs. Normal the coefficients attenuated by 16% (NFIC) and 28% (SLC39A8) but remained significant at P < 0.001." in t:
            t = t.replace(
                "remained significant at P < 0.001.",
                "remained highly significant (P < 10-15; Figure 5C)."
            )

        # Item 2: Section 3.9 distance stride clarification (1.08/1.06 on 1,000 frames vs 1.09/1.05 on 200 block-averaged frames)
        if "1.08 nm for Meloxicam (1.05 nm; drifting outward from 0.93 nm" in t:
            t = t.replace(
                "1.08 nm for Meloxicam (1.05 nm; drifting outward from 0.93 nm over the first 5 ns to 1.16 nm over the last 5 ns), and 1.28 nm for Deferasirox (1.33 nm)",
                "1.08 nm for Meloxicam (1.06 nm across all 1,000 frames [20 ps stride], or 1.09 / 1.05 nm on the 200-frame [100 ps stride] block-averaged set in Figure 6D; drifting outward from 0.93 nm over the first 5 ns to 1.16 nm over the last 5 ns), and 1.28 nm for Deferasirox (1.33 nm; 1.27 / 1.33 nm on the 200-frame set)"
            )
        if "(0.5% vs. 2.8% with ≥2 contacts; mean distance 1.05 vs. 1.08 nm)" in t:
            t = t.replace(
                "(0.5% vs. 2.8% with ≥2 contacts; mean distance 1.05 vs. 1.08 nm)",
                "(0.5% vs. 2.8% with ≥2 contacts; mean distance 1.06 vs. 1.08 nm across 1,000 frames [1.05 vs. 1.09 nm on the 200-frame set])"
            )

        # Item 5.2: Section 4.7 citation style unification ([53], [51], [52] -> Author-Year [PMID])
        if "before oncology testing [53]." in t:
            t = t.replace(
                "before oncology testing [53].",
                "before oncology testing (Björk et al., 2009 [PMID: 19402754])."
            ).replace(
                "69% versus 37%) [51].",
                "69% versus 37%; Pili et al., 2011 [PMID: 21931019])."
            ).replace(
                "(42.8% versus 33.6%) [52].",
                "(42.8% versus 33.6%; Sternberg et al., 2016 [PMID: 27298414])."
            )

        # Item 3.3: Figure 7 legend note on array-wide BH-FDR vs nominal P = 0.0105 for Nfic
        if "Figure 7. Cross-species perturbation validation dissociates the two effector arms." in t and "nominal P = 0.0105" not in t:
            t = t.replace(
                "Asterisks, BH-FDR * P < 0.05, ** P < 0.01, *** P < 0.001; ns, not significant.",
                "Asterisks denote array-wide BH-FDR (* < 0.05, ** < 0.01, *** < 0.001; ns, array-wide FDR ≥ 0.05); in panel B, IL-1β represses Nfic with nominal P = 0.0105 (array-wide FDR = 0.071 at n = 3 per arm)."
            )

        # Item 5.1 & 5.3: Declarations -> Availability of data and materials & Data and Code Availability repository placeholder
        if t.strip() == "All datasets analysed here are publicly available; identifiers, accessions and analysis scripts are listed under Data and Code Availability.":
            t = ("All public transcriptomic, single-cell, genetic, and proteomic datasets analysed in this study are freely available under the accession numbers listed in Data and Code Availability (GEO, BioProject, GWAS Catalog, eQTL Catalogue, PRIDE, AlphaFold DB, and PubChem). "
                 "All reproducible analysis scripts, derived summary tables, and input configurations are archived in the public repository ([GitHub/Zenodo URL and DOI to be inserted prior to submission]) and are also detailed under Data and Code Availability.")

        if "Reproducible analysis pipelines, figure scripts, and summary outputs are archived within the project repository under relative paths scripts/" in t:
            t = t.replace(
                "Reproducible analysis pipelines, figure scripts, and summary outputs are archived within the project repository under relative paths scripts/",
                "Reproducible analysis pipelines, figure scripts, and summary outputs are publicly archived at [GitHub/Zenodo repository URL and DOI to be inserted prior to submission], organized under relative paths scripts/"
            )

        if t != orig:
            set_para_text(p, t)

    doc.save(path)
    print("Patched EN manuscript:", path)


def patch_zh_manuscript(path):
    doc = Document(path)
    paras = doc.paragraphs

    # 1. Table 1 (doc.tables[0])
    t0 = doc.tables[0]
    for row in t0.rows:
        c_acc = row.cells[1].text.strip()
        c_use = row.cells[5].text.strip()
        if c_acc == "GSE77298" and "ROC" in c_use:
            set_cell_text(row.cells[5], "单基因迁移与零分布校准分类器审计")
        elif c_acc == "GSE114007" and "ROC" in c_use:
            set_cell_text(row.cells[5], "软骨 ECM 偶联与零分布校准分类器审计")

    # 2. Paragraph replacements
    for p in paras:
        t = p.text
        if not t.strip():
            continue
        orig = t

        # Item 3.1: Graphical Abstract caption (P8)
        if t.startswith("图文摘要。（1）滑膜炎症开关："):
            t = t.replace(
                "SLC39A8 内在无序的 224–296 门控区是可成药位点；",
                "SLC39A8 近膜/胞内内在无序的 224–296 门控区（示意图中简化描绘于孔道入口处）是可成药位点；"
            )

        # Item 3.1: Section 2.6 (P48)
        if "发现 SLC39A8 存在一段低置信度无序胞内区段（第 224–296 位残基" in t:
            t = t.replace(
                "发现 SLC39A8 存在一段低置信度无序胞内区段（第 224–296 位残基，其最低置信核心为 254–262 位残基，pLDDT < 42）侵入跨膜空腔；",
                "发现 SLC39A8 存在一段低置信度近膜/胞内无序区段（第 224–296 位残基，其最低置信核心为 254–262 位残基，pLDDT < 42）伸入中央跨膜渗透前庭（图文摘要中示意性描绘于孔道入口处）；"
            )

        # Item 2: Section 2.9 atom count (65,608–65,645 -> 65,608–65,654)
        if "65,608–65,645 个原子" in t:
            t = t.replace("65,608–65,645 个原子", "65,608–65,654 个原子")

        # Item 1/3.2: Section 3.5 heading & Figure 5C P-value alignment
        if t.strip() == "3.5 阶跃式拐点切换、双室软骨偶联与零泄露外部验证":
            t = "3.5 阶跃式拐点切换、双室软骨偶联与构成校正后的稳健性"
        if "RA vs. Normal 对比中，两基因系数分别衰减 16%（NFIC）与 28%（SLC39A8），但仍显著（P < 0.001）。" in t:
            t = t.replace(
                "但仍显著（P < 0.001）。",
                "但仍高度显著（P < 10-15；图 5C）。"
            )

        # Item 2: Section 3.9 distance stride clarification
        if "Meloxicam 1.08 nm（1.05 nm；在前 5 ns 为 0.93 nm" in t:
            t = t.replace(
                "Meloxicam 1.08 nm（1.05 nm；在前 5 ns 为 0.93 nm，在最后 5 ns 向外漂移至 1.16 nm）以及 Deferasirox 1.28 nm（1.33 nm）",
                "Meloxicam 1.08 nm（全 1,000 帧 [20 ps 步长] 下重复轨迹为 1.06 nm，图 6D 的 200 帧 [100 ps 步长] 分块平均集下为 1.09 / 1.05 nm；在前 5 ns 为 0.93 nm，在最后 5 ns 向外漂移至 1.16 nm）以及 Deferasirox 1.28 nm（1.33 nm；200 帧集下为 1.27 / 1.33 nm）"
            )
        if "（≥2 个接触 0.5% vs. R1 2.8%；平均距离 1.05 vs. 1.08 nm）" in t:
            t = t.replace(
                "（≥2 个接触 0.5% vs. R1 2.8%；平均距离 1.05 vs. 1.08 nm）",
                "（≥2 个接触 0.5% vs. R1 2.8%；全 1,000 帧平均距离 1.06 vs. 1.08 nm [200 帧集下为 1.05 vs. 1.09 nm]）"
            )

        # Item 5.2: Section 4.7 citation style unification
        if "在肿瘤学试验之前已在自身免疫模型中被确立[53]。" in t:
            t = t.replace(
                "在肿瘤学试验之前已在自身免疫模型中被确立[53]。",
                "在肿瘤学试验之前已在自身免疫模型中被确立（Björk et al., 2009 [PMID: 19402754]）。"
            ).replace(
                "69% 对 37%）[51]。",
                "69% 对 37%；Pili et al., 2011 [PMID: 21931019]）。"
            ).replace(
                "（42.8% 对 33.6%）[52]。",
                "（42.8% 对 33.6%；Sternberg et al., 2016 [PMID: 27298414]）。"
            )

        # Item 3.3: Figure 7 legend note
        if "图 7. 跨物种扰动验证区分两条效应臂。" in t and "名义 P = 0.0105" not in t:
            t = t.replace(
                "星号表示 BH-FDR：* P < 0.05，** P < 0.01，*** P < 0.001；ns 为不显著。",
                "星号表示全芯片范围 BH-FDR（* < 0.05，** < 0.01，*** < 0.001；ns 表示全芯片 FDR ≥ 0.05）；面板 B 中 IL-1β 对 Nfic 的抑制具有名义显著性 P = 0.0105（每组 n = 3 下全芯片 FDR = 0.071）。"
            )

        # Item 5.1 & 5.3: Declarations & Data and Code Availability repository placeholder
        if t.strip() == "本文分析的全部数据均可公开获取，具体编号、登录号与分析脚本见上文“数据与代码可用性”。":
            t = ("本研究分析的全部公开转录组、单细胞、遗传学与蛋白质组数据集均可按“数据与代码可用性”一节所列登录号自由获取（GEO、BioProject、GWAS Catalog、eQTL Catalogue、PRIDE、AlphaFold DB 与 PubChem）。"
                 "全部可重复分析脚本、汇总结果表及参数配置均已归档于公共代码仓库（[投稿前填入 GitHub/Zenodo 链接与 DOI]），并详述于“数据与代码可用性”一节。")

        if "可重复分析流程、绘图脚本及汇总输出均已归档于项目仓库的相对路径 scripts/" in t:
            t = t.replace(
                "可重复分析流程、绘图脚本及汇总输出均已归档于项目仓库的相对路径 scripts/",
                "可重复分析流程、绘图脚本及汇总输出已公开归档于 [投稿前填入 GitHub/Zenodo 仓库链接与 DOI]，按相对路径组织于 scripts/"
            )

        if t != orig:
            set_para_text(p, t)

    doc.save(path)
    print("Patched ZH manuscript:", path)


def patch_supplementary_docx(path):
    doc = Document(path)
    paras = doc.paragraphs

    for p in paras:
        t = p.text
        if not t.strip():
            continue
        orig = t

        # Item 4: Update title and companion manuscript line on front page
        if t.startswith("Manuscript Title:"):
            t = f"Manuscript Title: {EN_TITLE}"
        elif t.startswith("Companion Main Manuscript:"):
            t = "Companion Main Manuscript: Manuscript_EN_JTM_v17.docx"

        # Item 1: Note S1 remove residual ROC/DCA & diagnostic model phrasing
        elif "prior to downstream correlation and ROC/DCA testing." in t:
            t = t.replace(
                "prior to downstream correlation and ROC/DCA testing.",
                "prior to downstream correlation and exploratory transfer-model null calibration (Figure S12)."
            )
        elif "and is excluded from feature selection and coefficient fitting of both frozen diagnostic models." in t:
            t = t.replace(
                "and is excluded from feature selection and coefficient fitting of both frozen diagnostic models.",
                "and is excluded from feature selection and coefficient fitting of both frozen exploratory transfer models (which were subsequently audited against random-pair and permutation nulls in Figure S12 and withdrawn from any diagnostic claim)."
            )

        # Item 2: Note S7 clarify two replicas instead of "Each system is a single 20 ns replica"
        elif "Each system is a single 20 ns replica in one force field." in t:
            t = t.replace(
                "Each system is a single 20 ns replica in one force field.",
                "Each system was simulated across two independent 20 ns velocity-seeded replicas (R1 and R2) in one force field."
            )

        if t != orig:
            set_para_text(p, t)

    doc.save(path)
    print("Patched Supplementary DOCX:", path)


def patch_supplementary_md(path):
    if not os.path.exists(path):
        return
    txt = open(path, "r", encoding="utf-8").read()
    txt = txt.replace(
        "**Manuscript Title:** Multi-Omics, Single-Cell, and Genetic Triangulation Identifies `NFIC` and the Druggable Transmembrane Metal Channel `SLC39A8` as Molecular Gatekeepers of Inflammatory Rheumatoid Arthritis-Like Knee Osteoarthritis Progression",
        f"**Manuscript Title:** {EN_TITLE}"
    ).replace(
        "**Companion Main Manuscript:** `Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.md`",
        "**Companion Main Manuscript:** `Manuscript_EN_JTM_v17.docx`"
    ).replace(
        "prior to downstream correlation and ROC/DCA testing.",
        "prior to downstream correlation and exploratory transfer-model null calibration (Figure S12)."
    ).replace(
        "and is excluded from feature selection and coefficient fitting of both frozen diagnostic models.",
        "and is excluded from feature selection and coefficient fitting of both frozen exploratory transfer models (audited against random-pair and permutation nulls in Figure S12 and withdrawn from any diagnostic claim)."
    ).replace(
        "Each system is a single 20 ns replica in one force field.",
        "Each system was simulated across two independent 20 ns velocity-seeded replicas (R1 and R2) in one force field."
    )
    open(path, "w", encoding="utf-8").write(txt)
    print("Patched Supplementary MD:", path)


if __name__ == "__main__":
    # 1. Patch EN manuscripts
    en_root = os.path.join(ROOT, "manuscript_polished_EN_v17.docx")
    en_pkg = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v17.docx")
    en_sub = os.path.join(SUB_JTM, "01_Manuscript_EN_JTM.docx")
    patch_en_manuscript(en_pkg)
    shutil.copy2(en_pkg, en_root)
    shutil.copy2(en_pkg, en_sub)

    # 2. Patch ZH manuscripts
    zh_root = os.path.join(ROOT, "manuscript_polished_ZH_v15.docx")
    zh_pkg = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v15.docx")
    zh_sub = os.path.join(SUB_JTM, "01b_Manuscript_ZH.docx")
    patch_zh_manuscript(zh_pkg)
    shutil.copy2(zh_pkg, zh_root)
    shutil.copy2(zh_pkg, zh_sub)

    # 3. Patch Supplementary Information DOCX & MD
    supp_pkg = os.path.join(PKG, "03_Supplementary", "Supplementary_Information.docx")
    supp_dir_docx = os.path.join(SUPP_DIR, "Supplementary_Information_OptionA_RA_KOA.docx")
    supp_sub_docx = os.path.join(SUB_JTM, "03_Supplementary", "Supplementary_Information_OptionA_RA_KOA.docx")
    patch_supplementary_docx(supp_pkg)
    shutil.copy2(supp_pkg, supp_dir_docx)
    shutil.copy2(supp_pkg, supp_sub_docx)
    patch_supplementary_md(os.path.join(SUPP_DIR, "Supplementary_Information_OptionA_RA_KOA.md"))

    # 4. Update Submission_Checklist.txt to include the repository link item
    chk_path = os.path.join(PKG, "04_Documents", "Submission_Checklist.txt")
    chk = open(chk_path, "r", encoding="utf-8").read()
    if "[ ] Insert public GitHub/Zenodo URL and DOI" not in chk:
        chk = chk.replace(
            "  [ ] Competing interests (currently \"none\")\n",
            "  [ ] Competing interests (currently \"none\")\n  [ ] Insert public GitHub/Zenodo URL and DOI in Availability of data and materials & Data and Code Availability\n"
        )
        open(chk_path, "w", encoding="utf-8").write(chk)
        print("Updated checklist:", chk_path)
