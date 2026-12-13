import copy
from docx import Document
from docx.text.paragraph import Paragraph

doc = Document("manuscript_polished_EN_v12.docx")
paras = doc.paragraphs

def find(sub):
    for i, p in enumerate(paras):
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

# ---- title page block ----
title = find("NFIC Loss and SLC39A8 (ZIP8) Activation Stratify")
block = [
 "[Author 1]¹, [Author 2]¹, [Author 3]², [Author 4]¹, *",
 "¹ [Department, Institution, City, Country]",
 "² [Department, Institution, City, Country]",
 "* Corresponding author: [Full name], [Department, Institution, City, Postcode, Country]. E-mail: [email@institution]. ORCID: [0000-0000-0000-0000]",
 "Short title: Gate occupancy prioritizes Tasquinimod in inflammation-driven knee osteoarthritis",
 "Word count (main text): [to be completed]; Figures: 7; Tables: 5; Supplementary Figures: S1-S12; Supplementary Tables: S1-S25.",
]
cur = title
for line in block:
    cur = insert_after(cur, line)

# ---- Discussion 4.7 ----
before_concl = find("These boundaries define the experiments that would test the model")
h = insert_after(before_concl, "4.7 Translational Outlook for Tasquinimod: Clinical History, Delivery, and the Next Experiments")
p1 = insert_after(h,
 "Tasquinimod entered the clinic as an orally available quinoline-3-carboxamide that binds S100A9, a mechanism established in autoimmune models before oncology testing [53]. In minimally symptomatic metastatic castration-resistant prostate cancer, a randomized phase II trial reported median progression-free survival of 7.6 versus 3.3 months with placebo (six-month progression-free proportions 69% versus 37%) [51]. The confirmatory phase III trial (n = 1,245) reproduced the radiographic progression-free survival benefit (7.0 versus 4.4 months; HR 0.64, P < 0.001) but found no overall survival benefit (21.3 versus 24.0 months; HR 1.10, 95% CI 0.94-1.28, P = 0.25), with more grade 3 or higher adverse events (42.8% versus 33.6%) [52]. Tasquinimod was therefore not approved, and its clinical record carries two lessons for the present proposal.")
p2 = insert_after(p1,
 "First, the S100A9 arm is the clinically tested one, whereas the SLC39A8 pore arm remains a structural prediction, so any future trial should be designed around a joint-specific endpoint rather than survival. Second, the toxicity profile argues against chronic systemic dosing. Both considerations favour local or short-course delivery: tasquinimod is a 406 Da orally bioavailable molecule, so synovial residence after intra-articular injection is plausible, although no intra-articular formulation or joint pharmacokinetic data exist. The experiments that follow from Table 5 are therefore (i) an intra-articular pharmacokinetic and tolerability study in a large-animal or cadaveric joint; (ii) IL-1beta-stimulated human cartilage explants treated with Tasquinimod, read out on MMP3, MMP13, ADAMTS5, COL2A1 and ACAN; and (iii) SLC39A8 knockdown or gate-residue mutation to establish whether pore occupancy contributes beyond S100A9 antagonism. Until such data exist, Tasquinimod should be described as a prioritized repurposing candidate rather than a therapeutic.")

# ---- Declarations ----
before_legends = find("Figure Legends")
decl = [
 "Declarations",
 "Ethics approval and consent to participate",
 "Not applicable. This study analysed only publicly available, de-identified human datasets; no new human participants, human tissue, or animals were involved.",
 "Consent for publication",
 "Not applicable.",
 "Availability of data and materials",
 "All datasets analysed here are publicly available; identifiers, accessions and analysis scripts are listed under Data and Code Availability.",
 "Competing interests",
 "The authors declare that they have no competing interests.",
 "Funding",
 "[Funding source and grant number to be completed.]",
 "Authors' contributions",
 "[Initials]: conceptualisation, methodology, formal analysis, writing of the original draft. [Initials]: data curation and visualisation. [Initials]: supervision, funding acquisition, review and editing. All authors read and approved the final manuscript.",
 "Acknowledgements",
 "[To be completed: contributors who do not meet authorship criteria; computing resources.]",
 "List of abbreviations",
 "3D, three-dimensional; ADAMTS5, a disintegrin and metalloproteinase with thrombospondin motifs 5; COL2A1, collagen type II alpha 1; DIA, data-independent acquisition; DPT, diffusion pseudotime; eQTL, expression quantitative trait locus; FLS, fibroblast-like synoviocytes; GWAS, genome-wide association study; IDR, intrinsically disordered region; KOA, knee osteoarthritis; LCM, laser capture microdissection; MD, molecular dynamics; MR, Mendelian randomization; pLDDT, predicted local distance difference test; RA, rheumatoid arthritis; scRNA-seq, single-cell RNA sequencing; SMR, summary-data-based Mendelian randomization; ZIP8/SLC39A8, solute carrier family 39 member 8.",
]
cur = before_concl if False else before_legends
# insert before legends: anchor on the paragraph preceding it
idx = paras.index(before_legends)
prev = paras[idx - 1]
cur = prev
for line in decl:
    cur = insert_after(cur, line)

# ---- references 51-53 ----
ref50 = find("50. Gao H, Gan X, He J, He C.")
refs = [
 "51. Pili R, Häggman M, Stadler WM, Gingrich JR, Assikis VJ, Björk A, Nordle O, Forsberg G, Carducci MA, Armstrong AJ. Phase II randomized, double-blind, placebo-controlled study of tasquinimod in men with minimally symptomatic metastatic castrate-resistant prostate cancer. Journal of Clinical Oncology. 2011;29(30):4022–4028. doi:10.1200/JCO.2011.35.6295 (PMID: 21931019).",
 "52. Sternberg C, Armstrong A, Pili R, Ng S, Huddart R, Agarwal N, et al. Randomized, double-blind, placebo-controlled phase III study of tasquinimod in men with metastatic castration-resistant prostate cancer. Journal of Clinical Oncology. 2016;34(22):2636–2643. doi:10.1200/JCO.2016.66.9697 (PMID: 27298414).",
 "53. Björk P, Björk A, Vogl T, Stenström M, Liberg D, Olsson A, Roth J, Ivars F, Leanderson T. Identification of human S100A9 as a novel target for treatment of autoimmune disease via binding to quinoline-3-carboxamides. PLoS Biology. 2009;7(4):e97. doi:10.1371/journal.pbio.1000097 (PMID: 19402754).",
]
cur = ref50
for line in refs:
    cur = insert_after(cur, line)

doc.save("manuscript_polished_EN_v13.docx")
print("saved EN v13", len(doc.paragraphs))
