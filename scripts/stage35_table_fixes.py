"""Stage 35: table/legend hard-error fixes (S4, S23b, S25, Table 3, S5/S11 legends)."""
import os, copy, shutil
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt

ROOT = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"
PKG = os.path.join(ROOT, "submission_package")
XL = os.path.join(PKG, "03_Supplementary", "Supplementary_Tables_S1_to_S27.xlsx")
SI = os.path.join(PKG, "03_Supplementary", "Supplementary_Information.docx")
EN = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v18.docx")
ZH = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v16.docx")
VER = os.path.join(ROOT, "_versions")
os.makedirs(VER, exist_ok=True)

def run_repl(p, old, new):
    if old in p.text:
        t = p.text.replace(old, new)
        # collapse runs into the first, preserving its formatting
        runs = p.runs
        if not runs: return False
        runs[0].text = t
        for r in runs[1:]:
            r._element.getparent().remove(r._element)
        return True
    return False

def doc_repl(doc, pairs, label):
    misses = []
    for old, new in pairs:
        hit = False
        for p in doc.paragraphs:
            if run_repl(p, old, new): hit = True
        for tb in doc.tables:
            for row in tb.rows:
                for c in row.cells:
                    for p in c.paragraphs:
                        if run_repl(p, old, new): hit = True
        if not hit: misses.append(old[:90])
    print(label, "misses:", misses)
    return misses

# ---------------- 1. main text ----------------
shutil.copy2(EN, os.path.join(VER, "Manuscript_EN_JTM_v18_pre_round5.docx"))
shutil.copy2(ZH, os.path.join(VER, "Manuscript_ZH_v16_pre_round5.docx"))
d = Document(EN)
doc_repl(d, [
 ("besides NFIC only S100A9, TFRC, MMP3, MMP1 and COL2A1 were quantified among the wider candidate panel (Figure S11C)",
  "besides NFIC only S100A9 (22/24), TFRC (18/24), MMP3 (19/24), MMP1 (10/24), ADAMTS5 (3/24, too few paired layers for testing) and COL2A1 (24/24) were quantified among the wider candidate panel (Figure S11C)"),
 ("≥1 contact in 50%, ≥2 in 14%; and no contact in half of all frames",
  "≥1 contact in 50.1%, ≥2 in 14.5% [10.5% in the independent replica]; and no contact in half of all frames"),
], "EN")
d.save(EN)

d = Document(ZH)
doc_repl(d, [
 ("除 NFIC 外，候选面板中仅 S100A9、TFRC、MMP3、MMP1 与 COL2A1 可定量（附图 S11C）",
  "除 NFIC 外，候选面板中仅 S100A9（22/24）、TFRC（18/24）、MMP3（19/24）、MMP1（10/24）、ADAMTS5（3/24，配对层数过少未做检验）与 COL2A1（24/24）可定量（附图 S11C）"),
 ("≥1 个接触占 50%，≥2 个接触占 14%，半数帧数无任何孔道接触",
  "≥1 个接触占 50.1%，≥2 个接触占 14.5%（独立重复中为 10.5%），半数帧数无任何孔道接触"),
], "ZH")
d.save(ZH)
print("main text done")
