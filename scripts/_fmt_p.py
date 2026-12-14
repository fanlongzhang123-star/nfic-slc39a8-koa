p = "generate_manuscript_figures.py"
s = open(p, encoding="utf-8").read()
old = 'ax3.text(x_hi + 0.12, yp, "P = " + format(r.p_adj4, ".3g"), va="center", fontsize=7.6, color="#7F1D1D")'
new = 'ax3.text(x_hi + 0.12, yp, ("P < 1e-15" if r.p_adj4 < 1e-15 else "P = " + format(r.p_adj4, ".3g")), va="center", fontsize=7.6, color="#7F1D1D")'
assert old in s
open(p, "w", encoding="utf-8").write(s.replace(old, new))
print("formatted")
