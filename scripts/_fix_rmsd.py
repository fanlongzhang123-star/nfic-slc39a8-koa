
import sys
sys.stdout.reconfigure(encoding="utf-8")
import docx
EN_OLD = "with heavy atoms remaining within 2.03 Å RMSD of the equilibrated pose"
EN_NEW = "with a mean heavy-atom RMSD of 2.03 Å (maximum 4.95 Å) from the equilibrated pose"
ZH_OLD = "重原子相对于平衡起始构象的 RMSD 控制在 2.03 Å 以内"
ZH_NEW = "重原子相对于平衡起始构象的平均 RMSD 为 2.03 Å（最大 4.95 Å）"
for f, a, b in [("manuscript_polished_EN_v11.docx", EN_OLD, EN_NEW),
                ("submission_JTM/01_Manuscript_EN_JTM.docx", EN_OLD, EN_NEW),
                ("manuscript_polished_ZH_v9.docx", ZH_OLD, ZH_NEW),
                ("submission_JTM/01b_Manuscript_ZH.docx", ZH_OLD, ZH_NEW)]:
    d = docx.Document(f); hit = False
    for p in d.paragraphs:
        for r in p.runs:
            if a in r.text:
                r.text = r.text.replace(a, b); hit = True
    d.save(f); print(f, hit)
