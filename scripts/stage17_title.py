import os, shutil
from docx import Document
from docx.shared import Pt

EN_NEW = ("Multi-omics and structure-based analysis of inflammation-driven knee osteoarthritis "
          "identifies NFIC loss and SLC39A8 activation as parallel effector arms and prioritizes Tasquinimod")
ZH_NEW = ("炎症驱动型膝骨关节炎的多组学与结构分析：NFIC 缺失与 SLC39A8 激活构成两条平行效应臂，"
          "优先提名 Tasquinimod")

def retitle(src, dst, text):
    d = Document(src)
    p = d.paragraphs[0]
    runs = p.runs
    if runs:
        runs[0].text = text
        for r in runs[1:]:
            r._element.getparent().remove(r._element)
    else:
        p.add_run(text)
    d.save(dst)

retitle("manuscript_polished_EN_v15.docx", "manuscript_polished_EN_v16.docx", EN_NEW)
retitle("manuscript_polished_ZH_v13.docx", "manuscript_polished_ZH_v14.docx", ZH_NEW)
print("EN words", len(EN_NEW.split()))

PKG = "submission_package"
shutil.copy2("manuscript_polished_EN_v16.docx", os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v16.docx"))
shutil.copy2("manuscript_polished_ZH_v14.docx", os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v14.docx"))
for old in ["Manuscript_EN_JTM_v15.docx", "Manuscript_ZH_v13.docx"]:
    fp = os.path.join(PKG, "01_Manuscript", old)
    if os.path.exists(fp):
        os.remove(fp)
shutil.copy2("manuscript_polished_EN_v16.docx", "submission_JTM/01_Manuscript_EN_JTM.docx")
shutil.copy2("manuscript_polished_ZH_v14.docx", "submission_JTM/01b_Manuscript_ZH.docx")

doc = Document()
st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
lines = [
 "[Date]", "", "The Editor-in-Chief", "Journal of Translational Medicine", "",
 "Dear Editor,", "",
 "We submit the manuscript “" + EN_NEW + "” for consideration as a Research article.", "",
 "Knee osteoarthritis that arises in chronically inflamed joints is still managed as a mechanical disease, and whether it reflects shared genetic susceptibility with rheumatoid arthritis or a local synovial-to-cartilage circuit has not been resolved. We address this question with human patient tissue at five molecular levels: six public synovial and cartilage cohorts (n = 359), 17,625 single cells, bidirectional Mendelian randomization with fine-mapped colocalization, two public chondrocyte perturbation transcriptomes, structure-based screening of a 42-compound library, and explicit-membrane molecular dynamics. Two findings are new. First, a well-powered forward MR estimate excludes any material effect of RA liability on primary KOA (OR 1.007, 95% CI 0.986-1.029). Second, NFIC loss and SLC39A8 (ZIP8) induction behave as parallel effector arms: forced Zip8 overexpression drives the catabolic programme without altering Nfic, whereas IL-1beta moves both. At the protein level, NFIC and S100A9 show the predicted opposing gradients across the lining and sublining layers of human RA synovium, while SLC39A8 lies below proteomic detection.", "",
 "We are explicit about what this study is and is not. All primary evidence derives from public human tissue; two mouse chondrocyte datasets are used only to separate the two arms. No new specimens were collected, no diagnostic or prognostic claim is made, and Tasquinimod is nominated for experimental testing rather than asserted to be effective. The manuscript reports a pre-specified prediction table (Table 5) in which six predictions were confirmed and one, the transportability of a 2-gene classifier, was rejected and the corresponding claim withdrawn. Table 6 collects the sensitivity analyses for every layer, and Table 7 lists the complete 42-compound docking library.", "",
 "We believe the work fits the journal’s translational and computational modelling scope because it converts a common clinical observation, inflammatory conversion of the osteoarthritic joint, into a testable two-arm mechanism and a structural criterion for drug prioritisation, with each step anchored in independent human data.", "",
 "This manuscript is not under consideration elsewhere, all authors have approved the submission, and the authors declare no competing interests. All datasets and analysis scripts are publicly available as stated in the Data and Code Availability section.", "",
 "Yours sincerely,", "", "[Corresponding author name]", "[Affiliation]", "[E-mail]", "[ORCID]", "on behalf of all authors",
]
for line in lines:
    doc.add_paragraph(line)
doc.save(os.path.join(PKG, "04_Documents", "Cover_Letter_JTM.docx"))

readme = """Submission package (prepared 2026-12-12)
=====================================
Open first: 01_Manuscript/Manuscript_EN_JTM_v16.docx
Chinese version: 01_Manuscript/Manuscript_ZH_v14.docx

01_Manuscript      final manuscripts (EN v16, ZH v14); author page and declarations use [placeholders]
02_Figures         Figure 1-7 as 300 dpi LZW TIF, graphical abstract, supplementary S11 and S12 as PNG
03_Supplementary   Supplementary Information DOCX (Notes S1-S7, Figures S1-S12) and the 27-table workbook
04_Documents       cover letter draft and the completion checklist

Placeholders are marked with square brackets and are listed in the checklist.
"""
open(os.path.join(PKG, "README.txt"), "w", encoding="utf-8").write(readme)
for f in ["manuscript_polished_EN_v15.docx", "manuscript_polished_ZH_v13.docx"]:
    if os.path.exists(f):
        shutil.move(f, os.path.join("_versions", f))
print("done")
