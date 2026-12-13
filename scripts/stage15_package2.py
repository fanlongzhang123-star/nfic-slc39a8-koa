import os, glob, shutil
from docx import Document
from docx.shared import Pt

# 1 grammar fix
d = Document("manuscript_polished_EN_v14.docx")
n = 0
for p in d.paragraphs:
    if "2.0 x 10-5" in p.text or ". the 95% CI excluded" in p.text:
        t = p.text.replace("2.0 x 10-5", "2.0 × 10-5").replace(". the 95% CI excluded", ". The 95% CI still excluded")
        runs = p.runs
        if runs:
            runs[0].text = t
            for r in runs[1:]:
                r._element.getparent().remove(r._element)
        n += 1
d.save("manuscript_polished_EN_v14.docx")
print("grammar fixes", n)

# 2 copies
PKG = "submission_package"
shutil.copy2("manuscript_polished_EN_v14.docx", os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v14.docx"))
shutil.copy2("manuscript_polished_ZH_v12.docx", os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v12.docx"))
os.remove(os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v13.docx"))
os.remove(os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v11.docx"))
shutil.copy2("manuscript_polished_EN_v14.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v12.docx", "submission_JTM/01b_Manuscript_ZH.docx")

# 3 cover letter with new title
TITLE = ("NFIC Loss and SLC39A8 (ZIP8) Activation Mark an RA-Like Inflammatory Subtype of "
         "Knee Osteoarthritis: Gate Occupancy Prioritizes Tasquinimod")
doc = Document()
st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
lines = [
 "[Date]", "", "The Editor-in-Chief", "Journal of Translational Medicine", "",
 "Dear Editor,", "",
 "We submit the manuscript “" + TITLE + "” for consideration as a Research article.", "",
 "Knee osteoarthritis that arises in chronically inflamed joints is still managed as a mechanical disease, and whether it reflects shared genetic susceptibility with rheumatoid arthritis or a local synovial-to-cartilage circuit has not been resolved. We address this question with human patient tissue at five molecular levels: six public synovial and cartilage cohorts (n = 359), 17,625 single cells, bidirectional Mendelian randomization with fine-mapped colocalization, two public chondrocyte perturbation transcriptomes, structure-based screening of a 42-compound library, and explicit-membrane molecular dynamics. Two findings are new. First, a well-powered forward MR estimate excludes any material effect of RA liability on primary KOA (OR 1.007, 95% CI 0.986-1.029), which turns the widely assumed shared-polygenic-liability model into a rejected hypothesis. Second, NFIC loss and SLC39A8 (ZIP8) induction behave as parallel effector arms: forced Zip8 overexpression drives the catabolic programme without altering Nfic, whereas IL-1beta moves both. At the protein level, NFIC and S100A9 show the predicted opposing gradients across the lining and sublining layers of human RA synovium, while SLC39A8 lies below proteomic detection.", "",
 "We are explicit about what this study is and is not. All primary evidence derives from public human tissue; two mouse chondrocyte datasets are used only to separate the two arms. No new specimens were collected, no diagnostic or prognostic claim is made, and Tasquinimod is nominated for experimental testing rather than asserted to be effective. The manuscript reports a pre-specified prediction table (Table 5) in which six predictions were confirmed and one, the transportability of a 2-gene classifier, was rejected and the corresponding claim withdrawn. Table 6 collects the sensitivity analyses for every layer, and Table 7 lists the complete 42-compound docking library.", "",
 "We believe the work fits the journal’s translational and computational modelling scope because it converts a common clinical observation, inflammatory conversion of the osteoarthritic joint, into a testable two-arm mechanism and a structural criterion for drug prioritisation, with each step anchored in independent human data.", "",
 "This manuscript is not under consideration elsewhere, all authors have approved the submission, and the authors declare no competing interests. All datasets and analysis scripts are publicly available as stated in the Data and Code Availability section.", "",
 "Yours sincerely,", "", "[Corresponding author name]", "[Affiliation]", "[E-mail]", "[ORCID]", "on behalf of all authors",
]
for line in lines:
    doc.add_paragraph(line)
doc.save(os.path.join(PKG, "04_Documents", "Cover_Letter_JTM.docx"))

# 4 checklist and readme
checklist = """JTM submission package checklist
================================
Files are complete; the following items must be completed by the corresponding author.

A. Manuscript front page (both languages)
  [ ] Author names in order, superscript affiliations
  [ ] Department, institution, city, postcode, country for every affiliation
  [ ] Corresponding author name, e-mail, ORCID
  [ ] Word count of the main text; confirm Figures 7 / Tables 7
  (Short title has been removed by request; only the main title remains.)

B. Declarations section (both languages)
  [ ] Funding source and grant number
  [ ] Acknowledgements (non-author contributors, computing resources)
  [ ] Author contribution initials mapped to CRediT roles
  [ ] Competing interests (currently "none")

C. Cover letter
  [ ] Date
  [ ] Corresponding author block and signature

D. Journal system
  [ ] Article type: Research
  [ ] Suggested reviewers (optional, 3-5)
  [ ] Confirm APC (JTM GBP 3,050 / USD 4,090 / EUR 3,350)
  [ ] Confirm ORCID linked to the submitting account
  [ ] Upload order: manuscript, figures (TIF), supplementary DOCX, supplementary XLSX, cover letter

E. Consistency checks already done
  [x] EN and ZH versions structurally identical (232 paragraphs each, 7 tables)
  [x] Table 6 (sensitivity across five layers) and Table 7 (42-compound library) added to the main text
  [x] Figure 5 panels C/D replaced by composition-adjusted and single-cell panels
  [x] Supplementary figures S11 and S12 embedded in the supplementary DOCX
  [x] References 51-53 verified against PubMed/Europe PMC records
"""
open(os.path.join(PKG, "04_Documents", "Submission_Checklist.txt"), "w", encoding="utf-8").write(checklist)

readme = """Submission package (prepared 2026-12-12)
=====================================
Open first: 01_Manuscript/Manuscript_EN_JTM_v14.docx
Chinese version: 01_Manuscript/Manuscript_ZH_v12.docx

01_Manuscript      final manuscripts (EN v14, ZH v12); author page and declarations use [placeholders]
02_Figures         Figure 1-7 as 300 dpi LZW TIF, graphical abstract, supplementary S11 and S12 as PNG
03_Supplementary   Supplementary Information DOCX (Notes S1-S7, Figures S1-S12) and the 27-table workbook
04_Documents       cover letter draft and the completion checklist

Placeholders are marked with square brackets and are listed in the checklist.
"""
open(os.path.join(PKG, "README.txt"), "w", encoding="utf-8").write(readme)

# 5 archive superseded versions
ARCH = "_versions"
for f in ["manuscript_polished_EN_v13.docx", "manuscript_polished_ZH_v11.docx"]:
    if os.path.exists(f):
        shutil.move(f, os.path.join(ARCH, f))
print("package refreshed")
