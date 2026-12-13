import os, shutil, glob
from PIL import Image
from docx import Document
from docx.shared import Pt

ROOT = os.path.abspath(".")
FIG = os.path.join(ROOT, "manuscript_figures")
SUB = os.path.join(ROOT, "submission_JTM")
PKG = os.path.join(ROOT, "submission_package")
ARCH = os.path.join(ROOT, "_versions")
for d in [PKG, os.path.join(PKG, "01_Manuscript"), os.path.join(PKG, "02_Figures"),
          os.path.join(PKG, "03_Supplementary"), os.path.join(PKG, "04_Documents"), ARCH]:
    os.makedirs(d, exist_ok=True)

# 1. refresh Figure 5 TIF
src = os.path.join(FIG, "Figure5_OptionA_Trajectory_ECM_ExternalVal.png")
im = Image.open(src).convert("RGB")
im.save(os.path.join(SUB, "02_Main_Figures", "Figure5_OptionA_Trajectory_ECM_ExternalVal.tif"),
        format="TIFF", compression="tiff_lzw", dpi=(300, 300))

# 2. manuscripts
shutil.copy2("manuscript_polished_EN_v13.docx", os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v13.docx"))
shutil.copy2("manuscript_polished_ZH_v11.docx", os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v11.docx"))

# 3. figures
for f in sorted(glob.glob(os.path.join(SUB, "02_Main_Figures", "*.tif"))):
    shutil.copy2(f, os.path.join(PKG, "02_Figures", os.path.basename(f)))
shutil.copy2(os.path.join(SUB, "graphical_abstract.png"), os.path.join(PKG, "02_Figures", "GraphicalAbstract.png"))
for f in ["FigureS11_Protein_Spatial_Validation.png", "FigureS12_Classifier_Null_Calibration.png"]:
    shutil.copy2(os.path.join(FIG, f), os.path.join(PKG, "02_Figures", f))

# 4. supplementary
shutil.copy2(os.path.join(SUB, "03_Supplementary", "Supplementary_Information_OptionA_RA_KOA.docx"),
             os.path.join(PKG, "03_Supplementary", "Supplementary_Information.docx"))
shutil.copy2(os.path.join(SUB, "03_Supplementary", "Supplementary_Tables_S1_to_S25.xlsx"),
             os.path.join(PKG, "03_Supplementary", "Supplementary_Tables_S1_to_S25.xlsx"))

# 5. cover letter
doc = Document()
style = doc.styles["Normal"]
style.font.name = "Times New Roman"
style.font.size = Pt(11)
lines = [
 "[Date]",
 "",
 "The Editor-in-Chief",
 "Journal of Translational Medicine",
 "",
 "Dear Editor,",
 "",
 "We submit the manuscript “NFIC Loss and SLC39A8 (ZIP8) Activation Stratify Inflammation-Driven Knee Osteoarthritis and Prioritize Tasquinimod as a Gate-Occupying Lead” for consideration as a Research article.",
 "",
 "Knee osteoarthritis that arises in chronically inflamed joints is still managed as a mechanical disease, and whether it reflects shared genetic susceptibility with rheumatoid arthritis or a local synovial-to-cartilage circuit has not been resolved. We address this question with human patient tissue at five molecular levels: six public synovial and cartilage cohorts (n = 359), 17,625 single cells, bidirectional Mendelian randomization with fine-mapped colocalization, two public chondrocyte perturbation transcriptomes, structure-based screening of a 42-compound library, and explicit-membrane molecular dynamics. Two findings are new. First, a well-powered forward MR estimate excludes any material effect of RA liability on primary KOA (OR 1.007, 95% CI 0.986-1.029), which turns the widely assumed shared-polygenic-liability model into a rejected hypothesis. Second, NFIC loss and SLC39A8 (ZIP8) induction behave as parallel effector arms: forced Zip8 overexpression drives the catabolic programme without altering Nfic, whereas IL-1beta moves both. At the protein level, NFIC and S100A9 show the predicted opposing gradients across the lining and sublining layers of human RA synovium, while SLC39A8 lies below proteomic detection.",
 "",
 "We are explicit about what this study is and is not. All primary evidence derives from public human tissue; two mouse chondrocyte datasets are used only to separate the two arms. No new specimens were collected, no diagnostic or prognostic claim is made, and Tasquinimod is nominated for experimental testing rather than asserted to be effective. The manuscript reports a pre-specified prediction table (Table 5) in which six predictions were confirmed and one, the transportability of a 2-gene classifier, was rejected and the corresponding claim withdrawn.",
 "",
 "We believe the work fits the journal’s translational and computational modelling scope because it converts a common clinical observation, inflammatory conversion of the osteoarthritic joint, into a testable two-arm mechanism and a structural criterion for drug prioritisation, with each step anchored in independent human data.",
 "",
 "This manuscript is not under consideration elsewhere, all authors have approved the submission, and the authors declare no competing interests. All datasets and analysis scripts are publicly available as stated in the Data and Code Availability section.",
 "",
 "Yours sincerely,",
 "",
 "[Corresponding author name]",
 "[Affiliation]",
 "[E-mail]",
 "[ORCID]",
 "on behalf of all authors",
]
for line in lines:
    doc.add_paragraph(line)
doc.save(os.path.join(PKG, "04_Documents", "Cover_Letter_JTM.docx"))

# 6. checklist
checklist = """JTM submission package checklist
================================
Files are complete; the following items must be completed by the corresponding author.

A. Manuscript front page (both languages)
  [ ] Author names in order, superscript affiliations
  [ ] Department, institution, city, postcode, country for every affiliation
  [ ] Corresponding author name, e-mail, ORCID (0000-0000-0000-0000)
  [ ] Short title (<= 60 characters recommended)
  [ ] Word count of the main text; confirm Figures 7 / Tables 5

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
  [x] EN and ZH versions structurally identical (229 paragraphs each, 5 tables)
  [x] Figure 5 panels C/D replaced by composition-adjusted and single-cell panels
  [x] Supplementary figures S11 and S12 embedded in the supplementary DOCX
  [x] References 51-53 verified against PubMed/Europe PMC records
"""
open(os.path.join(PKG, "04_Documents", "Submission_Checklist.txt"), "w", encoding="utf-8").write(checklist)

readme = """Submission package (prepared 2026-12-12)
=====================================
Open first: 01_Manuscript/Manuscript_EN_JTM_v13.docx
Chinese version: 01_Manuscript/Manuscript_ZH_v11.docx

01_Manuscript      final manuscripts (EN v13, ZH v11), author page and declarations use [placeholders]
02_Figures         Figure 1-7 as 300 dpi LZW TIF, graphical abstract, supplementary S11 and S12 as PNG
03_Supplementary   Supplementary Information DOCX (Notes S1-S7, Figures S1-S12) and the 27-table workbook
04_Documents       cover letter draft and the completion checklist

Placeholders are marked with square brackets and are listed in the checklist.
"""
open(os.path.join(PKG, "README.txt"), "w", encoding="utf-8").write(readme)

# 7. archive process versions
moved = []
for f in glob.glob("manuscript_polished_*_v*.docx"):
    base = os.path.basename(f)
    if base in ("manuscript_polished_EN_v13.docx", "manuscript_polished_ZH_v11.docx"):
        continue
    shutil.move(f, os.path.join(ARCH, base))
    moved.append(base)
print("package built; archived", len(moved), "process versions")
print(sorted(os.listdir(PKG)))
