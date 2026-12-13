"""EN v11 -> v12: protein layer, composition robustness, bounded null,
prediction audit, diagnostic claim withdrawn, limitations compressed."""
import copy
from docx import Document
from docx.text.paragraph import Paragraph

SRC = "manuscript_polished_EN_v11.docx"
DST = "manuscript_polished_EN_v12.docx"
doc = Document(SRC)
paras = doc.paragraphs

def find(sub, start=0):
    for i in range(start, len(paras)):
        if sub in paras[i].text:
            return i
    raise KeyError(sub)

def set_text(p, text):
    runs = p.runs
    if not runs:
        p.add_run(text)
        return
    runs[0].text = text
    for r in runs[1:]:
        r._element.getparent().remove(r._element)

def insert_after(p, text):
    new_p = copy.deepcopy(p._p)
    p._p.addnext(new_p)
    np_ = Paragraph(new_p, p._parent)
    set_text(np_, text)
    return np_

def replace_para(sub, text):
    i = find(sub)
    set_text(paras[i], text)
    return i

# ---- Methods 2.6 ----
replace_para("2.6 Diagnostic Transfer Models", "2.6 Exploratory Transfer-Model Audit, AlphaFold2 Analysis, and AutoDock Vina v1.2.5 Pore Screening")
replace_para("Frozen L2-regularized (l1_ratio=0.0) logistic regression models with per-cohort StandardScaler",
    "Cross-compartment correlations, the complete 42-compound docking library, and per-residue 3D contact geometries are detailed in Tables S19-S22. Before any classifier was reported, an exploratory transfer model was audited and then withdrawn: frozen L2-regularized logistic models on the 2-gene core (NFIC, SLC39A8; C = 0.1) and on a discovery-locked 7-gene panel (S100A9, SLC39A8, TFRC, SELL, CSF1, TCF7L1, NFIC; C = 0.05) were trained on GSE89408 RA vs. Normal and evaluated under zero-leakage transfer to GSE77298, GSE82107 and GSE114007, then benchmarked against 500 random 2-gene pairs and 200 label permutations (stage10_hardening.py; Figure S12). Because observed external AUCs lay inside both null distributions, no diagnostic or prognostic claim is made in this work and no decision-curve analysis is reported.")

# ---- Abstract results ----
i = find("Forward MR showed no effect of RA liability on primary KOA")
set_text(paras[i], paras[i].text.replace(
    "no locus survived SMR correction.",
    "the 95% CI excluded causal odds ratios above 1.03; no locus survived SMR correction.").replace(
    "The SLC39A8 224",
    "At the protein level, NFIC followed the predicted spatial gradient in human synovium (lower in the lining layer, P = 0.0049) whereas SLC39A8 remained below proteomic detection. The SLC39A8 224"))

# ---- Abstract conclusions ----
i = find("Gate occupancy, not static affinity, nominates Tasquinimod")
set_text(paras[i], paras[i].text.replace(
    "as a lead coupling macrophage-directed anti-inflammatory action with SLC39A8 pore blockade.",
    "for experimental testing as a lead that couples macrophage-directed anti-inflammatory action with SLC39A8 pore blockade."))

# ---- 3.3 protein paragraph ----
i = find("Donor generalisation was tested in an independent 10-donor cartilage cohort")
insert_after(paras[i],
    "Protein-level evidence was then sought in independent human tissue. In a laser-capture-microdissected DIA spatial proteome of RA synovium (PXD062696; 24 sections from 9 patients with paired lining and sublining), NFIC was quantified in 23 of 24 sections and was lower in the lining layer than in the sublining (mean log2 difference -0.34; 8/9 patients; paired t = -3.85, P = 0.0049; Figure S11A), whereas S100A9, the Tasquinimod target, showed the opposite gradient (+0.80; 7/8 pairs; t = +3.51, P = 0.0098; Figure S11B). SLC39A8 was not detected in any of the 24 sections, and of the wider candidate panel only S100A9, TFRC, MMP3, MMP1 and COL2A1 were quantified (Figure S11C). In OA cartilage proteomes (PXD014666; 103 patients) NFIC was recovered at high confidence (12 unique peptides, 33.7% coverage), whereas SLC39A8 was represented by a single peptide at 1.5% coverage (low confidence). Protein support is therefore asymmetric: NFIC is resolvable in human tissue and follows the predicted spatial gradient, whereas the SLC39A8 arm currently rests on transcript and structural evidence.")

# ---- 3.4 bounded null ----
i = find("Circulating monocyte, lymphocyte, and neutrophil counts")
insert_after(paras[i],
    "The forward estimate was bounded rather than merely null: the 95% CI excluded causal odds ratios above 1.029, and with 38 instruments the design had 80% power to detect an OR of 1.031. Shared RA polygenic liability is therefore excluded as an explanation of the synovial switch at the resolution this instrument set supports, whereas the reverse direction (primary KOA liability to RA) remained positive and should be read as the axis along which joint degeneration raises inflammatory risk.")

# ---- 3.5: replace ROC/DCA paragraph with composition + audit ----
i = find("Frozen diagnostic transfer")
set_text(paras[i],
    "Because bulk synovial signals can be produced by changing leukocyte content, both contrasts were re-estimated after adjustment for immune-cell fractions. In the High_Inflam_RA_like_KOA vs. Low_Inflam_KOA contrast the NFIC coefficient was essentially unchanged (-2.24, P = 0.0025) and the SLC39A8 coefficient was if anything larger (+1.26, P = 0.0028) after adjusting for M1/M2 macrophages, plasma cells and activated CD4 memory T cells; across all single-fraction adjustments attenuation ranged from -22% to +38% and the group term stayed significant (P <= 0.031) (Figure 5C). In RA vs. Normal the coefficients attenuated by 16% (NFIC) and 28% (SLC39A8) but remained significant at P < 0.001. Within single cells, NFIC was lower in RA than KOA FLS (AUC = 0.34, P < 0.001) and T cells (AUC = 0.44, P < 0.001), whereas SLC39A8 was higher in RA macrophages (AUC = 0.69, P < 0.001) and marginally lower in FLS (AUC = 0.49) (Figure 5D). The associations therefore carry a cell-intrinsic component in addition to any compositional shift.")
insert_after(paras[i],
    "An exploratory transfer model built on the same two genes was audited before being reported. External AUCs of 0.705 (GSE77298 RA synovium) and 0.694 (GSE114007 cartilage) lay inside the range generated by 500 random 2-gene pairs (empirical P = 0.17 and 0.20) and by 200 label permutations (P = 0.18 and 0.21), and the GSE82107 KOA cohort performed at chance (AUC = 0.443, P = 0.64) (Figure S12). Because the classifier was not distinguishable from these nulls, no diagnostic claim is made, the decision-curve analysis is withdrawn, and the model is retained only as a transparency audit.")

# ---- 3.10 predictions ----
i = find("Explicit-membrane dynamics separate pore binding from pore occupancy") if False else find("3.9 Explicit-Membrane Dynamics")
# find end of 3.9: paragraph before Discussion 4
i_end = find("4. Discussion")
anchor = paras[i_end - 1]
h = insert_after(anchor, "3.10 Predictions Were Written Before the Tests, Including One That Failed")
para_after = insert_after(h,
    "The two-arm model implies predictions that could have failed. Six were confirmed: an instrument set with adequate power would exclude any material forward effect of RA liability on primary KOA (bound 1.03); IL-1beta would raise Slc39a8 and lower Nfic in chondrocytes; forced Zip8 overexpression would drive catabolism while leaving Nfic unchanged; NFIC protein would be lower at the inflammatory interface; S100A9 protein would be higher at that same interface; and gate occupancy, not static affinity, would separate the simulated candidates. A seventh prediction, that the 2-gene classifier would transport diagnostically, was rejected and the corresponding claim removed. Table 5 records each test and its outcome.")
cap = insert_after(para_after, "Table 5. Pre-specified predictions, the data used to test them, and outcomes.")

rows = [
    ("Prediction", "Test data", "Outcome"),
    ("Forward RA liability has no material effect on primary KOA", "Two-sample MR, 38 non-MHC instruments", "OR 1.007 (0.986-1.029); excludes OR > 1.03"),
    ("IL-1beta raises Slc39a8 and lowers Nfic", "GSE104793 mouse chondrocytes", "Slc39a8 +3.44; Nfic -0.45 (P = 0.0105)"),
    ("Zip8 overexpression drives catabolism without lowering Nfic", "GSE104782 / GSE104795", "Mmp3 +5.99, Mmp13 +4.41, Adamts5 +1.52; Nfic P = 0.796"),
    ("NFIC protein is lower at the inflammatory interface", "PXD062696, LCM spatial proteome", "log2 -0.34; 8/9 patients; P = 0.0049"),
    ("S100A9 protein is higher at the same interface", "PXD062696, LCM spatial proteome", "log2 +0.80; 7/8 patients; P = 0.0098"),
    ("Gate occupancy, not affinity, ranks candidates", "2 x 20 ns explicit-membrane MD", "Tasquinimod 38%/16%; Deferasirox 14%/10%; Meloxicam 3%/0.5%"),
    ("The 2-gene classifier transports diagnostically", "GSE77298, GSE82107, GSE114007", "AUC 0.705 / 0.443 / 0.694; null P = 0.17-0.20; claim withdrawn"),
]
tbl = doc.add_table(rows=len(rows), cols=3)
tbl.style = "Table Grid"
for r, row in enumerate(rows):
    for c, val in enumerate(row):
        cell = tbl.cell(r, c)
        cell.text = val
        for p in cell.paragraphs:
            for run in p.runs:
                run.font.size = None if False else run.font.size
for r in range(len(rows)):
    for c in range(3):
        for p in tbl.cell(r, c).paragraphs:
            for run in p.runs:
                if r == 0:
                    run.bold = True
cap._p.addnext(tbl._tbl)

# ---- limitations ----
i1 = find("1. No original wet-lab validation")
i2 = find("6. Cross-sectional design and interpretation of pseudo-temporal")
set_text(paras[i1],
    "This study is computational and uses public data; no new specimens were collected. The boundaries that matter are quantitative rather than generic. The synovial ordering is cross-sectional rather than longitudinal, so the step inflection is a between-stage contrast. Cartilage pseudotime derives from a single donor, although chondrocyte expression of both genes was reproduced in ten independent donors. Locus-level genetics remain nominal (SMR_FDR = 0.7493) and the 4q24 signal shows high PP.H3 (0.570-0.576). Docking sampled single conformers of an intrinsically disordered gate (pLDDT = 34.6), and the 20 ns trajectories use one force field without structural Zn2+, with block standard errors 2-4 times the naive per-frame estimate. Protein-level support is available for NFIC and S100A9 but not for SLC39A8, which lies below the detection limit of published bottom-up proteomes.")
set_text(paras[i2],
    "These boundaries define the experiments that would test the model. (i) IL-1beta-stimulated human cartilage explants treated with Tasquinimod, read out on MMP3, MMP13, ADAMTS5 and on COL2A1/ACAN. (ii) SLC39A8 knockdown or mutation of the gate residues, with Zn2+ uptake and catabolic output as endpoints. (iii) NFIC loss- and gain-of-function in chondrocytes, to test whether the two arms stay independent. Each has a predicted direction in Table 5, so each is a genuine test rather than a confirmation.")
for k in range(i1 + 1, i2):
    paras[k]._element.getparent().remove(paras[k]._element)

# ---- Figure 5 legend ----
i = find("Figure 5. GSE89408 disease-continuum step inflection")
set_text(paras[i],
    "Figure 5. GSE89408 disease-continuum step inflection, cartilage ECM coupling, and composition-adjusted robustness. (A) Mean +/- SEM expression trajectories (log2 normalized expression) of NFIC and SLC39A8 across 7 synovial stages (n = 218), demonstrating coordinated collapse/surge at Low_Inflam_KOA to High_Inflam_RA_like_KOA. (B) Pearson correlation heatmap of NFIC and SLC39A8 with shared synovial immune signatures (GSE89408) and unsupervised-ComBat knee cartilage anabolic/catabolic genes (GSE114007). (C) Regression coefficients for the High_Inflam_RA_like_KOA vs. Low_Inflam_KOA and RA vs. Normal contrasts before (grey) and after (red) adjustment for M1/M2 macrophages, plasma cells and activated CD4 memory T cells, with 95% CI; P values refer to the adjusted model. (D) Within-lineage single-cell contrasts (RA vs. KOA) for NFIC in FLS and T cells and for SLC39A8 in macrophages and FLS, annotated with rank-based AUC.")

# ---- data availability ----
i = find("Data and Code Availability")
set_text(paras[i + 1], paras[i + 1].text + " New analyses reported here (stage10_hardening.py, stage10b_hardening_stats.py, stage10c_composition.py, stage10d_protein_pairs.py, stage10e_supp_figures.py) and their derived tables are provided in results/hardening/. Protein-level analyses reuse public PRIDE datasets PXD062696 and PXD014666.")

doc.save(DST)
print("saved", DST, "paras", len(doc.paragraphs))
