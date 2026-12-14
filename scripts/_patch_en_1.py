
# -*- coding: utf-8 -*-
import re
from docx import Document

PATH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(PATH)
ps = d.paragraphs
applied = []

def rep(old, new, count=1, expect=None):
    hits = 0
    for p in ps:
        if old in p.text:
            t = p.text.replace(old, new)
            hits += p.text.count(old)
            p.runs[0].text = t
            for r in p.runs[1:]:
                r._element.getparent().remove(r._element)
    applied.append((old[:50], hits))
    return hits

def rep_para(idx, new_text):
    p = ps[idx]
    p.runs[0].text = new_text
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)

# 1. abstract CI wording
rep("the 95% CI excluded causal odds ratios above 1.04",
    "the random-effects 95% CI excluded causal odds ratios above 1.04")

# 2. en dash in Tables S19-S22
rep("Tables S19-S22", "Tables S19\u2013S22")

# 3. remove GSE104782 from perturbation dataset list
rep(": GSE104782, GSE104795 (adenoviral Ad-Zip8", ": GSE104795 (adenoviral Ad-Zip8")

# 4. regulon size + mouse-only targets
rep("its curated 119-gene DoRothEA/TRRUST regulon directly encompasses cartilage and stromal matrix-homeostasis genes including MATN1, COL1A1, COL18A1, ITGA5, KLF4, PDGFRA, and CCL2",
    "its curated 113-gene human DoRothEA/TRRUST regulon, 99 of whose targets are measurable in the synovial background, directly encompasses cartilage and stromal matrix-homeostasis genes including MATN1, COL1A1, COL18A1, ITGA5, and CCL2")

# 5. TRRUST citation at first mention
rep("(Garcia-Alonso et al., 2019; stage3_upstream_regulators.py)",
    "(Garcia-Alonso et al., 2019; Han et al., 2018; stage3_upstream_regulators.py)")

# 6. external cohort sentence (recomputed)
rep("and across the external GPL570 synovial validation series (GSE77298 + GSE82107, n = 40: NFIC vs. shared immune Z-score r = \u22120.773, P = 5.10 \u00d7 10-9 [within GSE82107 KOA synovium alone r = \u22120.501, P = 0.0407]; SLC39A8 r = +0.399, P = 0.0107).",
    "and, more weakly and with an attenuated slope, across the external GPL570 synovial series (GSE77298 + GSE82107, n = 40: NFIC vs. the within-cohort shared immune Z-score r = \u22120.639, P = 9.4 \u00d7 10-6; SLC39A8 r = +0.334, P = 0.035; within GSE82107 alone the correlation attenuated to NFIC r = \u22120.475, P = 0.054 and SLC39A8 r = +0.262, P = 0.31).")

# 7. GSE82107 chance-AUC explanation, now data-driven
rep("\u2014an expected consequence of our step-inflection model, because unstratified GSE82107 biopsies exhibit low baseline immune infiltration (mean shared immune Z = +0.126 vs. \u22120.180 in Normal) and Low_Inflam_KOA does not diverge from Normal in either NFIC or SLC39A8 until the synovial inflammatory threshold is crossed.",
    "\u2014an expected consequence of our step-inflection model: unstratified GSE82107 KOA synovium shows only a modest and non-significant immune-score elevation over its own normal controls (\u0394z = 0.71, Welch P = 0.069) and essentially no shift in either gene at the group level (NFIC \u0394z = 0.03; SLC39A8 \u0394z = \u22120.29), so a two-gene classifier keyed to the low-to-high-inflammation step has no between-group signal to exploit. Group-level separation therefore requires inflammatory stratification rather than the disease label, which is what the step-inflection model predicts.")

# 8. six-helix -> unordered description
rep("across its six-helix transmembrane domain",
    "across its ordered transmembrane scaffold")
rep("averaged over the six core helices alone",
    "averaged over the core transmembrane helices alone")

# 9. HEXPH definition
rep("packing deeply into the HEXPH gate",
    "packing deeply into the HEXPH gate (the HExxH-type zinc-binding motif centred on His314)")

# 10. four -> six worsening compounds
rep("only four worsening (Celastrol +2.55, Celecoxib +0.74, Deferasirox +0.39, Methotrexate +0.03",
    "only six worsening (Celastrol +2.55, Icariin +2.12, Minocycline +1.55, Celecoxib +0.74, Deferasirox +0.39, Methotrexate +0.03")

# 11. power bound consistency
rep("(bound 1.03)", "(random-effects bound 1.04)")

# 12. NFIC correlation range (synovial features only)
rep("NFIC r = \u22120.41 to \u22120.63", "NFIC r = \u22120.44 to \u22120.63")
rep("(r = \u22120.41 to \u22120.63)", "(r = \u22120.44 to \u22120.63)")

# 13. Figure 5 legend bullet
if not ps[173].text.startswith("\u2022"):
    rep_para(173, "\u2022 " + ps[173].text)

# 14. Figure S3 / Table S14b citations
rep("(Figure 5B). Within independent GSE114007 knee cartilage (n = 38)",
    "(Figure 5B). Within independent GSE114007 knee cartilage (n = 38)")
rep("(Figure 5B).", "(Figure 5B); patient-level regressions underlying the cartilage correlations are shown in Figure S3A\u2013D.")
rep("with no evidence of directional pleiotropy (MR-Egger intercept P = 0.8927), non-significant heterogeneity (Cochran's Q P = 0.0926), and no detected outlier SNPs.",
    "with no evidence of directional pleiotropy (MR-Egger intercept P = 0.8927), non-significant heterogeneity (Cochran's Q P = 0.0926), and no detected outlier SNPs; the 68 individual instruments are listed in Table S14b.")
rep("(Figure 6A, Figure S9B, Tables 4 and 7)",
    "(Figure 6A, Figure S9B, Figure S3E\u2013F, Tables 4 and 7)")

# 15. external-coupling methods sentence (append to 2.2 paragraph 032)
p32 = ps[32].text
if "stage21_external_immune_coupling.py" not in p32:
    rep_para(32, p32.rstrip() + " The same 11 ssGSEA features were recomputed in the two external GPL570 cohorts with identical settings, z-scored within cohort, averaged into a shared immune score, and correlated (Pearson) with within-cohort z-scored NFIC and SLC39A8 expression (stage21_external_immune_coupling.py; per-sample and per-test values are deposited as results/stage5/external_immune_coupling_*.csv).")

# 16. authors' contributions (four authors, one corresponding)
rep_para(163, "[Author 1] (first author): conceptualisation, methodology, formal analysis, investigation, visualisation, writing of the original draft. [Author 2]: data curation, software, validation, visualisation. [Author 3]: formal analysis, resources, writing, review and editing. [Author 4] (corresponding author): conceptualisation, supervision, project administration, funding acquisition, writing, review and editing. All authors read and approved the final manuscript.")

# 17. merge data availability: replace 157 text, drop 176/177
merged = ("All public transcriptomic, single-cell, genetic, proteomic and perturbation datasets analysed in this study are freely available under the accessions listed here: GEO (GSE55235, GSE55457, GSE89408, GSE77298, GSE82107, GSE114007, GSE200815, GSE152805, GSE104782, GSE104795, GSE104793), BioProject (PRJNA413833, PRJNA413832), GWAS Catalog (GCST90132223, GCST90132222, GCST90566800, GCST90134290, GCST90476383, GCST90018962, GCST90018967, GCST90018968), eQTL Catalogue (QTD000356, QTD000021, QTD000006, QTD000001, QTD000216), PRIDE (PXD062696, PXD014666), AlphaFold DB (Q9C0K1, P08651) and PubChem (CIDs listed in Table 4 and Table S21). "
          "Reproducible analysis pipelines, figure scripts and derived summary tables are archived at [GitHub/Zenodo repository URL and DOI to be inserted prior to submission], organized as scripts/ (stage1_preprocess.py through stage21_external_immune_coupling.py, plus stage4_smr_coloc_cis_mr.py, stage6_perturbation_validation.py, stage10_hardening.py, run_slc39a8_docking.py, analyze_docking_interactions.py, generate_manuscript_figures.py, generate_supplementary_figures.py and build_supplementary_tables.py), results/ (including results/stage5/external_immune_coupling_tests.csv, results/docking/slc39a8_vina_screening_results.csv, results/docking/slc39a8_3d_interactions.csv, results/docking_full/redock_scores.csv, results/docking_full/pose_localisation.csv, results/perturbation/Table_S23_core_gene_perturbation.csv, results/perturbation/Table_S23b_module_gsea_and_cellcycle_sensitivity.csv, results/md/analysis/ligand_retention_summary.csv, results/md/analysis/mm_energy_summary.csv, results/md/analysis/contact_occupancy_statistics.csv, results/md/analysis/ligand_pore_distance.csv, results/md/analysis/replica_comparison.csv and results/verified_manuscript_stats_summary.txt), and supplementary_materials/Supplementary_Tables_S1_to_S25.xlsx. "
          "Molecular-dynamics trajectories (~1.5 GB per system) are available from the authors upon reasonable request.")
rep_para(157, merged)
for idx in (177, 176):
    el = ps[idx]._element
    el.getparent().remove(el)

# 18. table cells
def set_cell(cell, text):
    p = cell.paragraphs[0]
    if p.runs:
        p.runs[0].text = text
        for r in p.runs[1:]:
            r._element.getparent().remove(r._element)
    else:
        p.add_run(text)
    for extra in cell.paragraphs[1:]:
        extra._element.getparent().remove(extra._element)

tbl_edits = 0
for tb in d.tables:
    for row in tb.rows:
        for cell in row.cells:
            t = cell.text.strip()
            if "GSE104782 / GSE104795" in t:
                set_cell(cell, t.replace("GSE104782 / GSE104795", "GSE104795")); tbl_edits += 1
            elif "excludes OR > 1.04" in t:
                set_cell(cell, t.replace("excludes OR > 1.04", "random-effects bound 1.040")); tbl_edits += 1

d.save(PATH)

# report
for old, hits in applied:
    if hits == 0:
        print("MISS:", old)
print("table cell edits:", tbl_edits)

# word counts
def wc(text):
    return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*", text))
d2 = Document(PATH)
pp = d2.paragraphs
main = " ".join(p.text for p in pp[19:151])
print("main text words:", wc(main))
abstract = " ".join(p.text for p in pp[10:18])
print("abstract words:", wc(abstract))
print("paras:", len(pp))
