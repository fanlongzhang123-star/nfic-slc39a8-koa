
P = "ra_koa_study/scripts/generate_manuscript_figures.py"
s = open(P, encoding="utf-8").read()
old = '''        axs.fill_between(xs, ys(ya0, yb0), ys(ya1, yb1), color=color, alpha=alpha, lw=0, zorder=2)'''
new = '''        from matplotlib.colors import to_rgba
        axs.fill_between(xs, ys(ya0, yb0), ys(ya1, yb1), facecolor=to_rgba(color, alpha),
                         edgecolor=(1, 1, 1, 0.85), linewidth=0.35, zorder=2)'''
assert old in s
s = s.replace(old, new)
open(P, "w", encoding="utf-8").write(s)
import ast; ast.parse(s); print("ribbon stroke added")
