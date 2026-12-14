
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
s = open(P, encoding="utf-8").read()
s = s.replace('sub = slot.subgridspec(1, 3, width_ratios=[2.30, 1.00, 0.30], wspace=0.30)',
              'sub = slot.subgridspec(1, 3, width_ratios=[1.85, 1.00, 0.28], wspace=0.26)')
s = s.replace('    gap = 0.008\n    def _stack(w):', '    gap = 0.006\n    def _stack(w):')
s = s.replace('g_w = {g: 2.2 + sum(1 for t in terms if g in term_genes[t]) for g in genes}',
              'g_w = {g: 3.0 + sum(1 for t in terms if g in term_genes[t]) for g in genes}')
s = s.replace('axs.text(xg0-0.010, (lo+hi)/2, g, ha="right", va="center", fontsize=8.6,',
              'axs.text(xg0-0.010, (lo+hi)/2, g, ha="right", va="center", fontsize=8.2,')
open(P, "w", encoding="utf-8").write(s)
print("tuned")
import ast; ast.parse(open(P, encoding="utf-8").read()); print("syntax OK")
