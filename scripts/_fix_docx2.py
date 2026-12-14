
from docx import Document
SRC = "ra_koa_study/submission_package/03_Supplementary/Supplementary_Information.docx"
doc = Document(SRC)
tbl = doc.tables[0]
log = []

def cell_rep(cell, old, new):
    done = False
    for para in cell.paragraphs:
        for run in para.runs:
            if old in run.text:
                run.text = run.text.replace(old, new); done = True
    if not done and old in cell.text:
        para = cell.paragraphs[0]
        if para.runs:
            para.runs[0].text = cell.text.replace(old, new)
            for r in para.runs[1:]:
                r._element.getparent().remove(r._element)
            done = True
    return done

for row in tbl.rows:
    name = row.cells[0].text.strip()
    desc = row.cells[2]
    if name.startswith("Table_S14_") or name.startswith("Table_S14b_"):
        log.append((name, cell_rep(desc,
            "Complete harmonized SNP characteristics (beta, se, EAF, F_stat, mapped_genes)",
            "Complete harmonized SNP characteristics (beta, se, EAF where reported by the source GWAS, blank otherwise; F_stat, mapped_genes)")))
    if name.startswith("Table_S15_"):
        log.append((name, cell_rep(desc,
            "gated on PP.H3 + PP.H4 ≥ 0.50",
            "gated on PP.H3 + PP.H4 ≥ 0.50; blank = gating not met (i.e., NA)")))
doc.save(SRC)
print("TABLE LOG", log)

# ---- verify by reopening ----
doc2 = Document(SRC)
P = doc2.paragraphs
checks = {
 "S9_no_relocated": "relocated" not in P[84].text,
 "S9_no_previous": "previous version" not in P[85].text,
 "S9_neutral_tail": "Complementary structural-confidence and ranking panels" in P[85].text,
 "S5_formula": "sqrt(s²(1/n₁+1/n₀)) + 0.1·s̃" in P[29].text,
 "S5_no_latex": "sqrt{s^2" not in P[29].text and ",s~" not in P[29].text,
 "S5_union": "union with Reactome Cell Cycle and Reactome Cell Cycle, Mitotic" in P[30].text,
 "S10_donor": "(≤160 cells per donor, post-QC)" in P[89].text,
 "S7_openmm": "OpenMM 8.6.1" in P[42].text,
 "S2_subsample": "subsampled to ≤3,000 cells per sample" in P[15].text,
 "frame_set": any("Occupancy percentages use the 1,000-frame set (20 ps stride)" in p.text for p in P),
}
for k, v in checks.items():
    print("CHECK", k, v)
print("n_paras", len(P))
# print changed paragraphs
for i in (15, 29, 30, 42, 81, 82, 83, 84, 85, 86, 89):
    print("P%03d| %s" % (i, P[i].text[:400]))
print("--- table rows S14/S14b/S15/S18/S19")
for row in doc2.tables[0].rows:
    n = row.cells[0].text.strip()
    if any(n.startswith(x) for x in ("Table_S14_", "Table_S14b_", "Table_S15_", "Table_S18_", "Table_S19_")):
        print(n, "|", row.cells[2].text[:260])
