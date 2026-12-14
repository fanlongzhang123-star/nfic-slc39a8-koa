
import shutil, os
from copy import deepcopy
from docx import Document
from docx.text.paragraph import Paragraph

SRC = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx"
BAK = "ra_koa_study/results/_backup_Supplementary_Information.docx"
shutil.copy2(SRC, BAK)

doc = Document(SRC)
P = doc.paragraphs
changes = []

def set_text(par, new):
    runs = par.runs
    if not runs:
        par.add_run(new); return
    runs[0].text = new
    for r in runs[1:]:
        r._element.getparent().remove(r._element)

def rep(i, old, new):
    p = P[i]
    t = p.text
    if old not in t:
        changes.append(("MISS", i, old[:60])); return
    nt = t.replace(old, new)
    set_text(p, nt)
    changes.append(("OK", i, old[:60]))

# 1. Figure S9 revision history
rep(84, " (relocated from main Figure 6)", "")
rep(85, "Both panels were main Figure 6A–B in the previous version and are now supplementary, because the main figure prioritises the membrane-dynamics gate-occupancy readout.",
       "Complementary structural-confidence and ranking panels; the main figure prioritises the membrane-dynamics gate-occupancy readout.")

# 2. Note S5 LaTeX
rep(29, "sqrt{s^2(1/n_1+1/n_0)} + 0.1,s~", "sqrt(s²(1/n₁+1/n₀)) + 0.1·s̃")
rep(29, "where s~ is", "where s̃ is")
rep(30, "KEGG Cell cycle (union Reactome Cell Cycle, Cell Cycle, Mitotic)",
       "KEGG Cell cycle (union with Reactome Cell Cycle and Reactome Cell Cycle, Mitotic)")

# 3. Figure S10 per-donor
rep(89, "10 donors (160 per donor)", "10 donors (≤160 cells per donor, post-QC)")

# 4. OpenMM version in Note S7
rep(42, "Production used the OpenCL platform", "Production used OpenMM 8.6.1 on the OpenCL platform")

# 5. subsampling in Note S2
rep(15, "pct_counts_mt < 15%, 17,625 total cells", "pct_counts_mt < 15%, subsampled to ≤3,000 cells per sample, 17,625 total cells")

# 6. frame-set summary paragraph after para 81
anchor = P[81]
new_el = deepcopy(anchor._p)
for r in new_el.findall('.//{http://schemas.openxmlformats.org/wordprocessingml/2006/main}r'):
    new_el.remove(r)
anchor._p.addnext(new_el)
new_par = Paragraph(new_el, anchor._parent)
new_par.add_run("Frame-set summary. Occupancy percentages use the 1,000-frame set (20 ps stride); pore distances are block-averaged on the 200-frame set (100 ps stride); MM interaction energies use the 100-frame set (200 ps stride).")
changes.append(("INSERT", 81, "frame-set summary"))

# 7. docx table index: rename Option A sheets + notes
tbl = doc.tables[0]
def cell_rep(cell, old, new):
    done = False
    for para in cell.paragraphs:
        for run in para.runs:
            if old in run.text:
                run.text = run.text.replace(old, new); done = True
    if not done and old in cell.text:
        # fallback: rebuild first paragraph text, keep style
        para = cell.paragraphs[0]
        if para.runs:
            para.runs[0].text = cell.text.replace(old, new)
            for r in para.runs[1:]:
                r._element.getparent().remove(r._element)
            done = True
    return done

tchanges = []
for row in tbl.rows:
    c0 = row.cells[0]
    if "Table_S18_OptionA_GWAS_Rep" in c0.text:
        tchanges.append(("S18name", cell_rep(c0, "Table_S18_OptionA_GWAS_Rep", "Table_S18_GWAS_Replication")))
    if "Table_S19_OptionA_Compartment" in c0.text:
        tchanges.append(("S19name", cell_rep(c0, "Table_S19_OptionA_Compartment", "Table_S19_Compartment_Correlation")))
    c1 = row.cells[1]; c2 = row.cells[2]
    if "Table S14 " in c1.text or c1.text.strip() == "Table S14":
        tchanges.append(("S14desc", cell_rep(c2, "Complete harmonized SNP characteristics (beta, se, EAF, F_stat, mapped_genes)",
                                              "Complete harmonized SNP characteristics (beta, se, EAF where reported by the source GWAS, blank otherwise; F_stat, mapped_genes)")))
    if c1.text.strip() == "Table S14b":
        tchanges.append(("S14bdesc", cell_rep(c2, "Complete harmonized SNP characteristics (beta, se, EAF, F_stat, mapped_genes)",
                                               "Complete harmonized SNP characteristics (beta, se, EAF where reported by the source GWAS, blank otherwise; F_stat, mapped_genes)")))
    if c1.text.strip() == "Table S15":
        tchanges.append(("S15desc", cell_rep(c2, "gated on PP.H3 + PP.H4 ≥ 0.50",
                                              "gated on PP.H3 + PP.H4 ≥ 0.50; blank = gating not met (i.e., NA)")))

doc.save(SRC)
print("CHANGES", changes)
print("TCHANGES", tchanges)
