
import sys, re
sys.stdout.reconfigure(encoding="utf-8")
import docx
from docx.shared import Pt

GENES = ["SLC39A8","ZIP8","NFIC","S100A9","TFRC","SELL","CSF1","TCF7L1","BATF","TLR4","CD44","ITGB1",
         "MMP13","MMP3","ADAMTS5","COL2A1","ACAN","SOX9","CD14","CCL5","SDC4","SDC1","MMP1","IGFBP6",
         "IGF2","ADM","RAMP3","MTF1","KLF4","CEBPB","SPP1","CD68","TNF","Mmp3","Mmp13","Adamts5",
         "Acan","Col2a1","Tcf7l1","Sox9","Nfic","Slc39a8"]
_pat = re.compile("(" + "|".join(sorted(set(GENES), key=len, reverse=True)) + ")")

def rebuild(p, text, size=10.5, ea=None):
    for r in list(p.runs):
        r._element.getparent().remove(r._element)
    parts = _pat.split(text)
    for part in parts:
        if not part:
            continue
        r = p.add_run(part)
        r.font.name = "Calibri"
        r.font.size = Pt(size)
        if ea:
            from docx.oxml.ns import qn
            r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), ea)
        if _pat.fullmatch(part):
            r.italic = True
    return p

def replace_runs(doc, pairs):
    misses = []
    for old, new in pairs:
        hit = False
        for p in doc.paragraphs:
            for r in p.runs:
                if old in r.text:
                    r.text = r.text.replace(old, new)
                    hit = True
                    break
            if hit:
                break
        if not hit:
            misses.append(old)
    return misses

EN_BODY = [
    ("Figure 6A", "Figure S9A"),
    ("Figure 6B–C", "Figure 6A and Figure S9B"),
    ("Figure 6C", "Figure 6A"),
    ("Figure 6D–E", "Figure 6B–C"),
    ("Figure 6E", "Figure 6C"),
    ("Figure S4", "Figure 7"),
    ("Figure 3D", "Figure 3D,E"),
    ("(Figure S6A–B)", "(Figure 6D and Figure S6A–B)"),
]
ZH_BODY = [
    ("图 6A", "图 S9A"),
    ("图 6B–C", "图 6A 与图 S9B"),
    ("图 6C", "图 6A"),
    ("图 6D–E", "图 6B–C"),
    ("图 6E", "图 6C"),
    ("图 S4", "图 7"),
    ("图 3D", "图 3D、E"),
    ("（图 S6A–B）", "（图 6D 与图 S6A–B）"),
]
open("scripts/_legend_texts.py","w",encoding="utf-8").write("PLACEHOLDER")
print("script ready")
