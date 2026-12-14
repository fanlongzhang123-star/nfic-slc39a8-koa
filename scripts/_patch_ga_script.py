
import io, re, sys
p = "scripts/add_graphical_abstract.py"
s = open(p, encoding="utf-8").read()
s = s.replace('    abstract.paragraph_format.page_break_before = True\n', '')
s = s.replace('add_ga("manuscript_polished_EN_v10.docx", "manuscript_polished_EN_v11.docx"',
              'add_ga("manuscript_polished_EN_v10.docx", "submission_JTM/01_Manuscript_EN_JTM.docx"')
s = s.replace('add_ga("manuscript_polished_ZH_v8.docx", "manuscript_polished_ZH_v9.docx"',
              'add_ga("manuscript_polished_ZH_v8.docx", "submission_JTM/01b_Manuscript_ZH.docx"')
open(p, "w", encoding="utf-8").write(s)
print("patched")
