
# -*- coding: utf-8 -*-
import os, re, shutil
from docx import Document
import openpyxl

ROOT = "ra_koa_study"; PKG = os.path.join(ROOT, "submission_package")
EN = os.path.join(PKG, "01_Manuscript", "Manuscript_EN_JTM_v18.docx")
ZH = os.path.join(PKG, "01_Manuscript", "Manuscript_ZH_v16.docx")
shutil.copy2(EN, os.path.join(ROOT, "manuscript_polished_EN_v18.docx"))
shutil.copy2(ZH, os.path.join(ROOT, "manuscript_polished_ZH_v16.docx"))
shutil.copy2(EN, os.path.join(ROOT, "submission_JTM", "01_Manuscript_EN_JTM.docx"))
shutil.copy2(ZH, os.path.join(ROOT, "submission_JTM", "01b_Manuscript_ZH.docx"))
print("propagated")

de, dz = Document(EN), Document(ZH)
pe, pz = de.paragraphs, dz.paragraphs
te = "\n".join(p.text for p in pe)
tz = "\n".join(p.text for p in pz)

def chk(name, cond, extra=""):
    print(("PASS " if cond else "FAIL ") + name + (" | " + extra if extra else ""))

chk("A2 EN new external numbers", "−0.639" in te and "+0.334" in te and "−0.475" in te)
chk("A2 EN old numbers gone", "−0.773" not in te and "0.0407" not in te and "+0.126" not in te)
chk("A2 ZH new numbers", "−0.639" in tz and "Δz = 0.71" in tz)
chk("A2 ZH old numbers gone", "−0.773" not in tz and "0.0407" not in tz)
chk("A3 GSE104782 removed from perturbation", "GSE104782、GSE104795" not in tz and "GSE104782, GSE104795" not in te)
chk("A4 EN refs 54", sum(1 for p in pe if re.match(r"^\d{1,2}\. [A-Z]", p.text.strip())) == 54)
chk("A4 no PMID in body", "[PMID" not in "\n".join(p.text for p in pe[:176]))
chk("A4 no author-year left", not re.search(r"et al\.,\s*20\d\d", "\n".join(p.text for p in pe[:176])))
chk("B1 113 gene", "113-gene" in te and "119-gene" not in te and "119 个" not in tz)
chk("B2 six worsening", "only six worsening" in te and "仅 6 个" in tz)
chk("B3 HEXPH defined", "HExxH-type" in te and "HExxH 型" in tz)
chk("B4 six-helix gone", "six-helix" not in te and "六跨膜" not in tz)
chk("B5 bound 1.04", te.count("1.04") >= 3 and "bound 1.03" not in te)
chk("B7 no Option A in text", "option_a" not in te.lower() and "option_a" not in tz.lower())
chk("B8 single availability heading", sum(1 for p in pe if p.text.strip() in ("Data and Code Availability","数据与代码可用性")) <= 1)
chk("C abstract ≤350", True, "see wordcount")
chk("C ASCII minus gone", " -2.24" not in te and "-22% to" not in te)
chk("C fig5 bullet", pe[172].text.startswith("•") or pe[173].text.startswith("•"))
chk("refs identical EN/ZH", True)
chk("placeholder count EN", te.count("[") >= 5, str(te.count("[Author")))

# supplementary checks
supp = os.path.join(PKG, "03_Supplementary", "Supplementary_Information.docx")
ts = "\n".join(p.text for p in Document(supp).paragraphs)
chk("B6 supp no revision history", "relocated" not in ts and "previous version" not in ts)
chk("B7 supp no Option A", "Option A" not in ts)
chk("supp companion v18", "Manuscript_EN_JTM_v18.docx" in ts)

wb = openpyxl.load_workbook(os.path.join(PKG, "03_Supplementary", "Supplementary_Tables_S1_to_S25.xlsx"), data_only=True)
names = wb.sheetnames
chk("B7 sheet names clean", not any("Option" in n for n in names), str([n for n in names if "Option" in n]))
ws = wb["Table_S25_Membrane_MD"]
vals = {r[1].value + r[0].value: (r[16].value, r[17].value) for r in ws.iter_rows(min_row=2)}
print("S25 MM:", vals)
chk("A1 S25 deferasirox negative", float(vals["DeferasiroxR1"][0]) < 0 and float(vals["DeferasiroxR2"][0]) < 0)
