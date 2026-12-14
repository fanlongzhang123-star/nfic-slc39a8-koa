p = "generate_manuscript_figures.py"
s = open(p, encoding="utf-8").read()
anchor = s.index("Association Survives Immune-Composition Adjustment")
old = 'ax3.legend(loc="lower right"'
j = s.index(old, anchor)
s = s[:j] + 'ax3.legend(loc="lower left"' + s[j + len(old):]
open(p, "w", encoding="utf-8").write(s)
print("legend moved at", j)
