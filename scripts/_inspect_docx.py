
import sys, hashlib
sys.stdout.reconfigure(encoding="utf-8")
import docx
from docx.shared import Pt
for path in ["manuscript_polished_EN_v10.docx","manuscript_polished_ZH_v8.docx"]:
    print("=====", path)
    d = docx.Document(path)
    for i in range(0, 6):
        p = d.paragraphs[i]
        pf = p.paragraph_format
        print(f"[{i}] style={p.style.name} align={p.alignment} space_before={pf.space_before} space_after={pf.space_after} line={pf.line_spacing}")
        for r in p.runs[:6]:
            print("   run:", repr(r.text[:40]), "bold=",r.bold, "size=", r.font.size.pt if r.font.size else None, "name=", r.font.name, "eastasia=", r._element.rPr.rFonts.get(docx.oxml.ns.qn('w:eastAsia')) if r._element.rPr is not None and r._element.rPr.rFonts is not None else None)
    s = d.sections[0]
    print("page", s.page_width.cm, s.page_height.cm, "margins", s.left_margin.cm, s.right_margin.cm, s.top_margin.cm, s.bottom_margin.cm)
    print("styles avail:", [st.name for st in d.styles if st.type==1][:25])
print("=== hashes ===")
import os
for a,b in [("manuscript_polished_EN_v10.docx","submission_JTM/01_Manuscript_EN_JTM.docx"),("manuscript_polished_ZH_v8.docx","submission_JTM/01b_Manuscript_ZH.docx")]:
    ha=hashlib.sha256(open(a,'rb').read()).hexdigest(); hb=hashlib.sha256(open(b,'rb').read()).hexdigest()
    print(a, ha[:12], "|", b, hb[:12], "SAME" if ha==hb else "DIFF")
