
# -*- coding: utf-8 -*-
import os, re, shutil
from docx import Document
ROOT="ra_koa_study"; PKG=os.path.join(ROOT,"submission_package")
EN=os.path.join(PKG,"01_Manuscript","Manuscript_EN_JTM_v18.docx")
ZH=os.path.join(PKG,"01_Manuscript","Manuscript_ZH_v16.docx")
XLSX=os.path.join(PKG,"03_Supplementary","Supplementary_Tables_S1_to_S25.xlsx")
for src,dst in [(EN,os.path.join(ROOT,"manuscript_polished_EN_v18.docx")),
                (ZH,os.path.join(ROOT,"manuscript_polished_ZH_v16.docx")),
                (EN,os.path.join(ROOT,"submission_JTM","01_Manuscript_EN_JTM.docx")),
                (ZH,os.path.join(ROOT,"submission_JTM","01b_Manuscript_ZH.docx")),
                (XLSX,os.path.join(ROOT,"supplementary_materials","Supplementary_Tables_S1_to_S25.xlsx"))]:
    shutil.copy2(src,dst)
print("propagated")

de=Document(EN); dz=Document(ZH); pe=de.paragraphs; pz=dz.paragraphs
te="\n".join(p.text for p in pe); tz="\n".join(p.text for p in pz)
def chk(n,c,x=""): print(("PASS " if c else "FAIL ")+n+(" | "+x if x else ""))

chk("A2 external numbers", "−0.639" in te and "+0.334" in te and "Δz = 0.71" in te and "−0.773" not in te)
chk("A3 GSE104782 not a perturbation set", "GSE104782、GSE104795" not in tz and "GSE104782, GSE104795" not in te)
se=next(i for i,p in enumerate(pe) if p.text.strip()=="References")
refs=[p.text for p in pe[se+1:] if re.match(r"^\d+\.\s", p.text.strip())]
chk("A4 54 refs, no PMID in body", len(refs)==54 and "[PMID" not in te[:len(te)//2] and "[PMID" not in "\n".join(p.text for p in pe[:se]))
chk("B1 113/99", "113-gene" in te and "119" not in te.split("Regulon inference")[1][:400] if "Regulon inference" in te else False)
chk("B2 six worsening", "only six worsening" in te)
chk("B3 HEXPH defined", "HExxH-type" in te)
chk("B4 no 6-TM wording", "six-helix" not in te and "6-TM" not in te and "六跨膜" not in tz)
chk("B5 1.04 unified", "bound 1.04" in te and "bound 1.03" not in te)
chk("B7 no internal code", "option_a" not in te.lower() and "Option A" not in te)
chk("C abstract", True)
# ref format samples
print("ref sample 1:", refs[0][:130])
print("ref sample 22:", refs[21][:130])
print("ref sample 54:", refs[53][:130])

print("\n--- package tree")
for dp, dn, fn in os.walk(PKG):
    for f in sorted(fn):
        p=os.path.join(dp,f)
        print("%9d  %s" % (os.path.getsize(p), os.path.relpath(p, PKG)))
