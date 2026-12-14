
import os, sys, importlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.text as mtext

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import nature_style as ns

NAME = ["?"]
_seen = []

def _check(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    items = []
    for t in fig.findobj(mtext.Text):
        if not t.get_text().strip() or not t.get_visible() or t.axes is None:
            continue
        bb = t.get_window_extent(r)
        if bb.width <= 0 or bb.height <= 0:
            continue
        items.append((t, bb))
    bad = []
    for i, (a, ba) in enumerate(items):
        for b, bb in items[i + 1:]:
            if ba.overlaps(bb):
                bad.append(((a.get_text()[:26], ba.x0 / W, ba.y0 / H),
                            (b.get_text()[:26], bb.x0 / W, bb.y0 / H)))
    return bad

def _patched(fig, out_dir, stem, art_dir=None, tif_dir=None, dpi=600):
    bad = _check(fig)
    print("[%s] overlaps %d" % (NAME[0], len(bad)))
    for (ta, xa, ya), (tb, xb, yb) in bad[:8]:
        print("   %.3f,%.3f %-26r <> %.3f,%.3f %r" % (xa, ya, ta.encode("ascii", "replace").decode(), xb, yb, tb.encode("ascii", "replace").decode()))
    import matplotlib.pyplot as plt
    plt.close(fig)
    return None

ns.save = _patched
names = [("fig1", ["make_figure1"]), ("figures_v2", ["make_figure2", "make_figure5", "make_figure7"]),
         ("fig3", ["make_figure3"]), ("fig4", ["make_figure4"]), ("fig6", ["make_figure6"])]
for mod_name, fns in names:
    m = importlib.import_module(mod_name)
    m.ns.save = _patched
    for fn in fns:
        NAME[0] = mod_name + "." + fn
        try:
            getattr(m, fn)()
        except Exception:
            import traceback; traceback.print_exc()
