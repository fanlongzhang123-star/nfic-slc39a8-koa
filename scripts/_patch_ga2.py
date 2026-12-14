
p = "scripts/add_graphical_abstract.py"
s = open(p, encoding="utf-8").read()
tail = s[s.index('img = "submission_JTM/graphical_abstract.png"'):]
new_tail = '''img = "submission_JTM/graphical_abstract.png"
for dst in ["manuscript_polished_EN_v11.docx", "submission_JTM/01_Manuscript_EN_JTM.docx"]:
    add_ga("manuscript_polished_EN_v10.docx", dst, img, "Graphical Abstract", EN_CAP, None)
for dst in ["manuscript_polished_ZH_v9.docx", "submission_JTM/01b_Manuscript_ZH.docx"]:
    add_ga("manuscript_polished_ZH_v8.docx", dst, img, "图文摘要", ZH_CAP, "Microsoft YaHei")
'''
open(p, "w", encoding="utf-8").write(s.replace(tail, new_tail))
print("ok")
