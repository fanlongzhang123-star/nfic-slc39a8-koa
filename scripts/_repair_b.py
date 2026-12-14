
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
lines = open(P, encoding="utf-8").read().split("\n")
idx = None
for i, l in enumerate(lines):
    if l.rstrip().endswith('axs.text(x2 + 0.030, 0.5, "Damaged'):
        idx = i; break
print("found at", idx, "| next:", lines[idx+1][:80])
nl = chr(92) + "n"
fixed = '    axs.text(x2 + 0.030, 0.5, "Damaged' + nl + 'chondrocyte", ha="left", va="center", fontsize=8.4,'
lines[idx:idx+2] = [fixed]
open(P, "w", encoding="utf-8").write("\n".join(lines))
import ast; ast.parse(open(P, encoding="utf-8").read()); print("syntax OK")
