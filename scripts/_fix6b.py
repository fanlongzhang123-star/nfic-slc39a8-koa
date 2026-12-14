
from docx import Document
EN="ra_koa_study/submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx"
ZH="ra_koa_study/submission_package/01_Manuscript/Manuscript_ZH_v16.docx"

d=Document(EN); p=d.paragraphs[136]
p.runs[0].text = p.text.replace("(ordered 6-TM domain mean pLDDT = 90.42)", "(ordered transmembrane scaffold mean pLDDT = 90.42)")
for r in p.runs[1:]: r._element.getparent().remove(r._element)
d.save(EN)

d=Document(ZH); p=d.paragraphs[136]
p.runs[0].text = p.text.replace("\u6709\u5e8f\u516d\u8de8\u819c\u7ed3\u6784\u57df\u5e73\u5747 pLDDT = 90.42", "\u6709\u5e8f\u8de8\u819c\u652f\u67b6\u5e73\u5747 pLDDT = 90.42")
for r in p.runs[1:]: r._element.getparent().remove(r._element)
d.save(ZH)
print("fixed 6-TM wording")

rp="ra_koa_study/repo_public/README.md"
txt=open(rp,encoding="utf-8").read()
key = "retains the **first-pass**"
i = txt.find(key)
if i >= 0:
    line_start = txt.rfind("\n", 0, i) + 1
    j = txt.find("\n* ", i)
    if j < 0: j = len(txt)
    new = ("* results_summary/md/replica_comparison.csv has been refreshed: its mm_* columns now carry the\n"
           "  corrected per-ligand energies (Tasquinimod -137.8/-201.4, Meloxicam -195.5/-195.1, Deferasirox\n"
           "  -226.6/-233.9 kJ/mol), identical to mm_energy_summary*.csv and to the manuscript. Non-energy\n"
           "  columns (RMSD, centre-of-mass drift, contacts, distances) are unchanged.")
    txt = txt[:line_start] + new + txt[j:]
    open(rp,"w",encoding="utf-8").write(txt)
    print("repo README updated")
else:
    print("pattern not found")
