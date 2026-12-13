import copy, math
import pandas as pd
from docx import Document
from docx.shared import Pt
from docx.text.paragraph import Paragraph

doc = Document("manuscript_polished_EN_v13.docx")
paras = doc.paragraphs

def find(sub):
    for p in paras:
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

def style_table(tbl, size=8):
    for r_i, row in enumerate(tbl.rows):
        for cell in row.cells:
            for p in cell.paragraphs:
                for run in p.runs:
                    run.font.size = Pt(size)
                    if r_i == 0:
                        run.bold = True

# 1 title
set_text(paras[0], "NFIC Loss and SLC39A8 (ZIP8) Activation Mark an RA-Like Inflammatory Subtype of Knee Osteoarthritis: Gate Occupancy Prioritizes Tasquinimod")

# 2 remove short title, update table count
short = find("Short title:")
short._element.getparent().remove(short._element)
tl = find("Word count (main text):")
set_text(tl, tl.text.replace("Tables: 5", "Tables: 7"))

# 3 methods 2.10
results_h = find("3. Results")
prev = paras[paras.index(results_h) - 1]
h = insert_after(prev, "2.10 Sensitivity and Robustness Analyses")
insert_after(h,
 "Every inferential layer was stress-tested and the results are collected in Table 6. For the forward MR we report fixed-effect and multiplicative random-effects estimates, the weighted median, the MR-Egger intercept, Cochran's Q, the leave-one-out range and an outlier-pruned estimate; the reverse direction is reported on the same panel. Locus-level SMR is reported with Benjamini-Hochberg FDR across all 140 tests, and colocalization only when PP.H3 + PP.H4 >= 0.50. Both bulk contrasts were repeated after adjustment for CIBERSORT fractions, either as a pre-specified four-covariate set or one fraction at a time, and the attenuation range is reported. Single-cell contrasts were computed within lineage. The exploratory transfer model was benchmarked against 500 random 2-gene pairs and 200 label permutations. Molecular-dynamics readouts were compared across two independent replicas, and protein detection was tabulated section by section. No layer is claimed beyond what its own sensitivity panel supports.")

# 4 heterogeneity sentence in 3.4
p34 = find("The forward estimate was bounded rather than merely null")
t = p34.text.replace("The forward estimate was bounded rather than merely null:",
    "The forward estimate was bounded rather than merely null. Heterogeneity was present (Cochran's Q P = 2.0 x 10-5), so a multiplicative random-effects estimate was also computed (OR 1.007, 95% CI 0.976-1.040) and remained null, as did the outlier-pruned estimate (OR 1.011, P = 0.238).")
set_text(p34, t)

# 5 docking text cites Table 7
pdk = find("AutoDock Vina v1.2.5 docking of all 42 library compounds")
set_text(pdk, pdk.text.replace("(Figure 6A and Figure S9B, Table 4)", "(Figure 6A, Figure S9B, Tables 4 and 7)"))

# 6 table 6
mr = pd.read_csv("results/stage4/ra_to_koa_mr_results.csv").iloc[0]
rev = pd.read_csv("results/option_a/koa_to_ra_reverse_mr.csv").iloc[0]
q = float(mr["cochran_Q"]); df = int(mr["n_snps"]) - 1
infl = math.sqrt(q / df) if q > df else 1.0
re_se = float(mr["ivw_se"]) * infl
re_lo = math.exp(float(mr["ivw_beta"]) - 1.96 * re_se)
re_hi = math.exp(float(mr["ivw_beta"]) + 1.96 * re_se)
loo_lo = math.exp(float(mr["loo_min_beta"])); loo_hi = math.exp(float(mr["loo_max_beta"]))
rows6 = [
 ("Layer", "Test", "Result", "Reading"),
 ("Forward MR (RA to KOA)", "IVW, fixed effect", "OR 1.007 (0.986-1.029), P = 0.502", "Null"),
 ("", "IVW, multiplicative random effects", "OR %.3f (%.3f-%.3f)" % (float(mr["ivw_or"]), re_lo, re_hi), "Null after heterogeneity inflation"),
 ("", "Weighted median", "OR %.3f, P = %.3f" % (float(mr["wm_or"]), float(mr["wm_p"])), "Concordant"),
 ("", "MR-Egger intercept", "P = %.3f" % float(mr["egger_intercept_p"]), "No directional pleiotropy"),
 ("", "Cochran's Q", "P = %.1e" % float(mr["cochran_Q_p"]), "Heterogeneity present"),
 ("", "Outlier-pruned IVW", "OR %.3f, P = %.3f (%d outlier)" % (float(mr["ivw_outlier_pruned_or"]), float(mr["ivw_outlier_pruned_p"]), int(mr["n_outliers"])), "Null retained"),
 ("", "Leave-one-out beta range", "OR %.3f-%.3f" % (loo_lo, loo_hi), "No single instrument drives the effect"),
 ("Reverse MR (KOA to RA)", "IVW; Q; Egger intercept", "OR %.3f (%.3f-%.3f), P = %.4f; Q P = %.3f; Egger P = %.3f" % (float(rev["ivw_or"]), float(rev["ivw_or_l95"]), float(rev["ivw_or_u95"]), float(rev["ivw_p"]), float(rev["cochran_Q_p"]), float(rev["egger_intercept_p"])), "Positive, no pleiotropy"),
 ("cis-SMR", "140 eQTL x GWAS tests, BH-FDR", "Minimum FDR 0.7493", "No locus survives"),
 ("Colocalization", "4q24 SLC39A8 loci", "PP.H3 0.570-0.576; gated PP.H4 0.016-0.017", "Linkage confounding"),
 ("Bulk association", "Immune-fraction adjustment", "NFIC -2.24 (P = 0.0025); SLC39A8 +1.26 (P = 0.0028)", "Survives composition"),
 ("Single cell", "Within-lineage RA vs KOA", "NFIC FLS AUC 0.34; SLC39A8 macrophage AUC 0.69", "Cell-intrinsic"),
 ("Transfer model", "500 random pairs; 200 permutations", "Empirical P = 0.17-0.20", "No diagnostic claim"),
 ("Molecular dynamics", "Two independent replicas", "Occupancy ordering reproduced; energy ordering not", "Occupancy is the readout"),
 ("Protein detection", "24 LCM sections", "NFIC 23/24; SLC39A8 0/24", "Asymmetric support"),
]
t5 = doc.tables[4]
cap6 = insert_after(paras[0], "Table 6. Sensitivity and robustness analyses across the five evidence layers.")
t5._tbl.addnext(cap6._p)
tbl6 = doc.add_table(rows=len(rows6), cols=4)
tbl6.style = "Table Grid"
for r_i, row in enumerate(rows6):
    for c_i, val in enumerate(row):
        tbl6.cell(r_i, c_i).text = val
style_table(tbl6)
cap6._p.addnext(tbl6._tbl)

# 7 table 7
vina = pd.read_csv("results/docking/slc39a8_vina_screening_results.csv").sort_values("Vina_Affinity_kcal").reset_index(drop=True)
sim = {"Tasquinimod": "R1 + R2", "Meloxicam": "R1 + R2", "Deferasirox": "R1 + R2"}
rows7 = [("Rank", "Compound", "Class", "MW", "QED", "Lipinski violations", "Vina (kcal/mol)", "Ligand efficiency", "Simulated")]
for i, r in vina.iterrows():
    rows7.append((str(i + 1), str(r["Name"]), str(r["Category"]).replace("_", " "), "%.1f" % r["MW"],
                  "%.3f" % r["QED"], str(int(r["Lipinski_Viol"])), "%.3f" % r["Vina_Affinity_kcal"],
                  "%.3f" % r["Ligand_Efficiency"], sim.get(str(r["Name"]), "-")))
cap7 = insert_after(cap6, "Table 7. Complete 42-compound docking library against the SLC39A8 pore vestibule, ranked by AutoDock Vina score.")
tbl6._tbl.addnext(cap7._p)
tbl7 = doc.add_table(rows=len(rows7), cols=9)
tbl7.style = "Table Grid"
for r_i, row in enumerate(rows7):
    for c_i, val in enumerate(row):
        tbl7.cell(r_i, c_i).text = val
style_table(tbl7)
cap7._p.addnext(tbl7._tbl)

doc.save("manuscript_polished_EN_v14.docx")
print("saved", len(doc.paragraphs), "paras", len(doc.tables), "tables")
print("RE OR %.3f (%.3f-%.3f)" % (float(mr["ivw_or"]), re_lo, re_hi))
