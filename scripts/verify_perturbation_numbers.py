"""Numeric consistency audit for the Stage 6 perturbation integration.

Every figure quoted in the manuscript 3.7 / Methods 2.7 / Note S5 / Figure S4 legend
is re-derived here from results/perturbation/*.csv and compared, so that the
manuscript, workbook and figure cannot drift apart.
"""
import os
import re
import sys
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PERT = os.path.join(ROOT, "results", "perturbation")
MD = os.path.join(ROOT, "Manuscript_OptionA_RA_secondary_KOA_NFIC_SLC39A8.md")
SUPP = os.path.join(ROOT, "supplementary_materials", "Supplementary_Information_OptionA_RA_KOA.md")

core = pd.read_csv(os.path.join(PERT, "Table_S23_core_gene_perturbation.csv"))
gsea = pd.read_csv(os.path.join(PERT, "Table_S23b_module_gsea_and_cellcycle_sensitivity.csv"))

A = "Ad-Zip8 vs Ad-null"
I = "IL-1beta vs untreated"


def g(contrast, gene, col):
    return float(core[(core.Contrast == contrast) & (core.Gene == gene)][col].iloc[0])


def ns(contrast, term, analysis, col="NES"):
    return float(gsea[(gsea.Contrast == contrast) & (gsea.Gene_Set == term) &
                      (gsea.Analysis == analysis)][col].iloc[0])


md = open(MD, encoding="utf-8").read()
supp = open(SUPP, encoding="utf-8").read()
hay = md + "\n" + supp

checks = []


def expect(label, actual, expected, tol=5e-3):
    ok = abs(actual - expected) <= tol
    checks.append((label, expected, actual, ok))


# --- core-gene values quoted in the text -------------------------------------
expect("Ad-Zip8 Slc39a8 log2FC", g(A, "SLC39A8", "log2FC"), 4.93)
expect("Ad-Zip8 Mmp3 log2FC", g(A, "MMP3", "log2FC"), 5.99)
expect("Ad-Zip8 Mmp13 log2FC", g(A, "MMP13", "log2FC"), 4.41)
expect("Ad-Zip8 Adamts5 log2FC", g(A, "ADAMTS5", "log2FC"), 1.52)
expect("Ad-Zip8 Acan log2FC", g(A, "ACAN", "log2FC"), -0.54)
expect("Ad-Zip8 Tcf7l1 log2FC", g(A, "TCF7L1", "log2FC"), -0.46)
expect("Ad-Zip8 Col2a1 log2FC", g(A, "COL2A1", "log2FC"), -0.22)
expect("Ad-Zip8 Sox9 log2FC", g(A, "SOX9", "log2FC"), -0.19)
expect("Ad-Zip8 Nfic log2FC", g(A, "NFIC", "log2FC"), -0.02)
expect("Ad-Zip8 Nfic P", g(A, "NFIC", "P_value"), 0.796, 2e-3)
expect("Ad-Zip8 Tlr4 log2FC", g(A, "TLR4", "log2FC"), 1.01)
expect("Ad-Zip8 Cebpb log2FC", g(A, "CEBPB", "log2FC"), 1.39)
expect("Ad-Zip8 Spp1 log2FC", g(A, "SPP1", "log2FC"), 1.82)
expect("Ad-Zip8 S100a9 P", g(A, "S100A9", "P_value"), 0.53, 5e-3)
expect("IL1b Slc39a8 log2FC", g(I, "SLC39A8", "log2FC"), 3.44)
expect("IL1b Nfic log2FC", g(I, "NFIC", "log2FC"), -0.45)
expect("IL1b Nfic P", g(I, "NFIC", "P_value"), 0.0105, 2e-4)
expect("IL1b Mmp3 log2FC", g(I, "MMP3", "log2FC"), 7.30)
expect("IL1b Mmp13 log2FC", g(I, "MMP13", "log2FC"), 4.46)
expect("IL1b Adamts5 log2FC", g(I, "ADAMTS5", "log2FC"), 3.50)
expect("IL1b Acan log2FC", g(I, "ACAN", "log2FC"), -1.24)
expect("IL1b Sox9 log2FC", g(I, "SOX9", "log2FC"), -0.60)
expect("IL1b Col2a1 log2FC", g(I, "COL2A1", "log2FC"), -0.51)
expect("IL1b Tcf7l1 log2FC", g(I, "TCF7L1", "log2FC"), -0.49)

# --- GSEA values quoted in the text ------------------------------------------
expect("Ad-Zip8 UP_191 full NES", ns(A, "Candidate_Set_1_UP_191", "Full module"), 2.58, 6e-3)
expect("Ad-Zip8 DOWN_98 full NES", ns(A, "Candidate_Set_1_DOWN_98", "Full module"), -1.32, 6e-3)
expect("Ad-Zip8 ALL_289 full NES", ns(A, "Candidate_Set_1_ALL_289", "Full module"), 2.11, 6e-3)
expect("Ad-Zip8 UP_191 FDR", ns(A, "Candidate_Set_1_UP_191", "Full module", "FDR_q"), 0.000, 5e-4)
expect("Ad-Zip8 DOWN_98 FDR", ns(A, "Candidate_Set_1_DOWN_98", "Full module", "FDR_q"), 0.030, 1.5e-3)
expect("IL1b UP_191 full NES", ns(I, "Candidate_Set_1_UP_191", "Full module"), -1.40, 6e-3)
expect("IL1b UP_191 full FDR", ns(I, "Candidate_Set_1_UP_191", "Full module", "FDR_q"), 0.024, 1.5e-3)
expect("IL1b UP_191 ccx NES", ns(I, "Candidate_Set_1_UP_191", "Cell-cycle depleted"), 1.23, 6e-3)
expect("IL1b UP_191 ccx FDR", ns(I, "Candidate_Set_1_UP_191", "Cell-cycle depleted", "FDR_q"), 0.159, 2e-3)
expect("IL1b ALL_289 ccx NES", ns(I, "Candidate_Set_1_ALL_289", "Cell-cycle depleted"), 1.33, 6e-3)
expect("IL1b ALL_289 ccx FDR", ns(I, "Candidate_Set_1_ALL_289", "Cell-cycle depleted", "FDR_q"), 0.142, 2e-3)
expect("Ad-Zip8 UP_191 ccx NES", ns(A, "Candidate_Set_1_UP_191", "Cell-cycle depleted"), 2.34, 6e-3)
expect("IL1b UP_191 full NES (ALL_289 full)", ns(I, "Candidate_Set_1_ALL_289", "Full module"), -1.28, 6e-3)

# --- structural facts ---------------------------------------------------------
n_cc = int(gsea[(gsea.Contrast == A) & (gsea.Gene_Set == "Candidate_Set_1_UP_191") &
                (gsea.Analysis == "Full module")]["N_CellCycle_Removed"].iloc[0])
checks.append(("UP_191 cell-cycle genes removed", 13, n_cc, n_cc == 13))
n_up = int(gsea[(gsea.Contrast == A) & (gsea.Gene_Set == "Candidate_Set_1_UP_191") &
                (gsea.Analysis == "Full module")]["N_Genes_in_Set"].iloc[0])
checks.append(("UP_191 ranked orthologues", 163, n_up, n_up == 163))
n_dn = int(gsea[(gsea.Contrast == A) & (gsea.Gene_Set == "Candidate_Set_1_DOWN_98") &
                (gsea.Analysis == "Full module")]["N_Genes_in_Set"].iloc[0])
checks.append(("DOWN_98 ranked orthologues", 94, n_dn, n_dn == 94))
n_all = int(gsea[(gsea.Contrast == A) & (gsea.Gene_Set == "Candidate_Set_1_ALL_289") &
                 (gsea.Analysis == "Full module")]["N_Genes_in_Set"].iloc[0])
checks.append(("ALL_289 ranked orthologues", 257, n_all, n_all == 257))

# --- text-string assertions ---------------------------------------------------
for s, label in [
    ("GSE104795", "GSE104795 cited"),
    ("GSE104793", "GSE104793 cited"),
    ("Table S23", "Table S23 cited"),
    ("Figure S4", "Figure S4 cited"),
    ("9.3 \u00d7 10\u207b\u00b9\u00b3", "cross-model r P-value cited"),
    ("+0.426", "cross-model r cited"),
]:
    checks.append((label, "present", "present" if s in hay else "MISSING", s in hay))

# plates
print(f"{'CHECK':44s} {'EXPECTED':>12s} {'ACTUAL':>12s}  OK")
print("-" * 84)
bad = 0
for label, exp, act, ok in checks:
    e = f"{exp:.4g}" if isinstance(exp, (int, float)) else str(exp)
    a = f"{act:.4g}" if isinstance(act, (int, float)) and not isinstance(act, bool) else str(act)
    print(f"{label:44s} {e:>12s} {a:>12s}  {'v' if ok else 'X'}")
    if not ok:
        bad += 1
print("-" * 84)
print(f"{len(checks) - bad}/{len(checks)} checks passed")
sys.exit(1 if bad else 0)
