
import re
from docx import Document
PATH = "ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v17.docx"
d = Document(PATH)
ps = d.paragraphs

def rep_para(idx, new):
    p = ps[idx]
    p.runs[0].text = new
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)

def wc(t):
    return len(re.findall(r"[A-Za-z0-9\u00b5\u03bc%][A-Za-z0-9\-\u2013./%\u00b5\u03bc]*", t))

p11 = ps[11].text
p13 = ps[13].text
p15 = ps[15].text
p17 = ps[17].text

p11 = p11.replace("yet its relationship to rheumatoid arthritis (RA) remains unresolved", "yet its link to rheumatoid arthritis (RA) remains unresolved")
p11 = p11.replace("Whether this phenotype reflects", "Whether it reflects")

p13 = p13.replace("and were then tested by bidirectional", "then tested by bidirectional")
p13 = p13.replace("Two mouse chondrocyte perturbation datasets separated the effector arms;", "Two mouse chondrocyte perturbation datasets separated the arms;")
p13 = p13.replace("and 2 \u00d7 20 ns membrane simulations assessed druggability", "and 2 \u00d7 20 ns simulations assessed druggability")

p15 = p15.replace("(+5.99, +4.41 and +1.52 log2 units)", "(+5.99, +4.41, +1.52 log2 units)")
p15 = p15.replace("(P = 0.0033 and 0.0062)", "(P = 0.0033, 0.0062)")
p15 = p15.replace("(OR = 1.007, P = 0.50); the random-effects 95% CI excluded causal odds ratios above 1.04; no locus survived SMR correction.",
                  "(OR = 1.007, P = 0.50; random-effects 95% CI excluding ORs above 1.04); no locus survived SMR correction.")
p15 = p15.replace("At the protein level, NFIC followed the predicted spatial gradient", "NFIC protein followed the predicted spatial gradient")
p15 = p15.replace("and among three simulated candidates only Tasquinimod held gate occupancy", "and among three candidates only Tasquinimod held gate occupancy")
p15 = p15.replace("while Deferasirox bound most favourably yet sat farthest from the pore.", "while Deferasirox bound most favourably yet sat farthest.")

p17 = p17.replace("for experimental testing as a lead that couples macrophage-directed anti-inflammatory action with SLC39A8 pore blockade.",
                  "as a lead coupling macrophage-directed anti-inflammatory action with SLC39A8 pore blockade.")

rep_para(11, p11); rep_para(13, p13); rep_para(15, p15); rep_para(17, p17)
d.save(PATH)

d2 = Document(PATH)
abs_txt = " ".join(p.text for p in d2.paragraphs[10:18])
print("abstract words:", wc(abs_txt))
main_txt = " ".join(p.text for p in d2.paragraphs[19:151])
print("main words:", wc(main_txt))
