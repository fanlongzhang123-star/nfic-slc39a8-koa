
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.text as mtext
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import nature_style as ns
import fig6 as F
captured = {}
orig = ns.save
def grab(fig, *a, **k):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    seen = []
    for t in fig.findobj(mtext.Text):
        s = t.get_text().strip()
        if not s or not t.get_visible():
            continue
        bb = t.get_window_extent(r)
        if bb.width <= 0:
            continue
        seen.append((s, bb.x0 / fig.bbox.width, bb.y0 / fig.bbox.height,
                     str(t.axes.get_position().bounds) if t.axes is not None else "none",
                     t.get_fontsize()))
    bad = [x for x in seen if 0.005 < x[1] < 0.03 and 0.005 < x[2] < 0.03]
    for x in bad[:10]:
        print(repr(x[0]), "%.3f %.3f" % (x[1], x[2]), x[3], x[4])
    import matplotlib.pyplot as plt; plt.close(fig)
ns.save = grab
F.ns.save = grab
F.make_figure6()
