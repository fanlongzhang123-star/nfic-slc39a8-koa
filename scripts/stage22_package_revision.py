
# -*- coding: utf-8 -*-
import os, re, shutil
from docx import Document

ROOT = os.path.abspath("ra_koa_study")
PKG = os.path.join(ROOT, "submission_package")
JTM = os.path.join(ROOT, "submission_JTM")
VER = os.path.join(ROOT, "_versions")
os.makedirs(VER, exist_ok=True)

en_old = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v17.docx")
zh_old = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v15.docx")
en_new = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v18.docx")
zh_new = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v16.docx")

# archive the pre-edit originals kept at the project root
for src, dst in [(os.path.join(ROOT, "manuscript_polished_EN_v17.docx"), os.path.join(VER, "manuscript_polished_EN_v17.docx")),
                 (os.path.join(ROOT, "manuscript_polished_ZH_v15.docx"), os.path.join(VER, "manuscript_polished_ZH_v15.docx"))]:
    if os.path.exists(src) and not os.path.exists(dst):
        shutil.copy2(src, dst)
        print("archived", os.path.basename(dst))

os.replace(en_old, en_new)
os.replace(zh_old, zh_new)
shutil.copy2(en_new, os.path.join(ROOT, "manuscript_polished_EN_v18.docx"))
shutil.copy2(zh_new, os.path.join(ROOT, "manuscript_polished_ZH_v16.docx"))
shutil.copy2(en_new, os.path.join(JTM, "01_Manuscript_EN_JTM.docx"))
shutil.copy2(zh_new, os.path.join(JTM, "01b_Manuscript_ZH.docx"))
print("renamed and propagated")

# supplementary companion line
supp = os.path.join(PKG, "03_Supplementary", "Supplementary_Information.docx")
d = Document(supp); nfix = 0
for p in d.paragraphs:
    if p.text.strip().startswith("Companion Main Manuscript:"):
        p.runs[0].text = "Companion Main Manuscript: Manuscript_EN_JTM_v18.docx (English) / Manuscript_ZH_v16.docx (Chinese)"
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
        nfix += 1
d.save(supp)
shutil.copy2(supp, os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.docx"))
shutil.copy2(supp, os.path.join(JTM, "03_Supplementary", "Supplementary_Information_OptionA_RA_KOA.docx"))
print("supp companion updated:", nfix)

# rename figure carrying the internal code
fig_old = os.path.join(PKG, "02_Figures", "Figure5_OptionA_Trajectory_ECM_ExternalVal.tif")
fig_new = os.path.join(PKG, "02_Figures", "Figure5_Trajectory_ECM_ExternalVal.tif")
if os.path.exists(fig_old):
    os.replace(fig_old, fig_new)
    print("figure renamed")

# README
readme = """Submission package (prepared 2026-12-13; revised 2026-12-13 evening)
======================================================================
Open first: 01_Manuscript/Manuscript_EN_JTM_v18.docx
Chinese version: 01_Manuscript/Manuscript_ZH_v16.docx

01_Manuscript      final manuscripts (EN v18, ZH v16); Vancouver numbered citations (54 references);
                   author page and declarations use [placeholders]
02_Figures         Figure 1-7 as 300 dpi LZW TIF, graphical abstract, supplementary S11 and S12 as PNG
03_Supplementary   Supplementary Information DOCX (Notes S1-S7, Figures S1-S12) and the supplementary
                   workbook (25 numbered tables S1-S25 plus S14b and S23b, i.e. 27 table worksheets
                   plus a README sheet)
04_Documents       cover letter draft and the completion checklist

Placeholders are marked with square brackets and are listed in the checklist.
"""
open(os.path.join(PKG, "README.txt"), "w", encoding="utf-8").write(readme)

# Checklist
chk_path = os.path.join(PKG, "04_Documents", "Submission_Checklist.txt")
chk = open(chk_path, encoding="utf-8").read()
chk = chk.replace("  [x] Table 6 (sensitivity across five layers) and Table 7 (42-compound library) added to the main text",
                  "  [x] Table 6 (sensitivity across all analytical layers) and Table 7 (42-compound library) added to the main text")
chk = chk.replace("  [x] References 51-53 verified against PubMed/Europe PMC records",
                  "  [x] All 54 references checked against PubMed/Crossref (titles, journals, years, DOIs/PMIDs)\n"
                  "  [x] Citation style converted to Vancouver numbered references; PMID tags removed from the body\n"
                  "  [x] Supplementary Table S25 regenerated with the corrected MM interaction energies\n"
                  "  [x] Internal workflow labels (Option A) removed from table names and figure filenames")
chk = chk.replace("  [ ] Word count of the main text; confirm Figures 7 / Tables 7",
                  "  [ ] Confirm the word count printed on the title page (12,369) and Figures 7 / Tables 7")
open(chk_path, "w", encoding="utf-8").write(chk)

# Cover letter
cl = os.path.join(PKG, "04_Documents", "Cover_Letter_JTM.docx")
d = Document(cl); n = 0
for p in d.paragraphs:
    if "All datasets and analysis scripts are publicly available" in p.text:
        p.runs[0].text = ("This manuscript is not under consideration elsewhere, all authors have approved the submission, "
                          "and the authors declare no competing interests. All datasets are publicly available under the "
                          "accessions listed in the Data and Code Availability section, and the analysis code and derived "
                          "summary tables accompany the submission.")
        for r in p.runs[1:]: r._element.getparent().remove(r._element)
        n += 1
d.save(cl)
print("cover letter fixed:", n)
