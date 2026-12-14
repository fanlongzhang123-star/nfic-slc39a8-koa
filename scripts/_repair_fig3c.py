
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
lines = open(P, encoding="utf-8").read().split("\n")
i = 462
assert lines[i].rstrip().endswith('(lo+hi)/2, "'), lines[i]
assert lines[i+1].lstrip().startswith('".join(textwrap.wrap(t, 30))'), lines[i+1]
nl = chr(92) + "n"
fixed = '        axs.text(xt1+0.012, (lo+hi)/2, "' + nl + '".join(textwrap.wrap(t, 30)), ha="left", va="center", fontsize=8.0, color="#0F172A")'
lines[i:i+2] = [fixed]
open(P, "w", encoding="utf-8").write("\n".join(lines))
print("repaired:", fixed)
import ast
ast.parse(open(P, encoding="utf-8").read())
print("syntax OK")
