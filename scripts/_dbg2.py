
import os, sys, traceback
import matplotlib
matplotlib.use("Agg")
import matplotlib.text as mtext
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
_orig_init = mtext.Text.__init__
def _init(self, *a, **k):
    _orig_init(self, *a, **k)
    s = (self.get_text() or "").strip()
    if s in ("0.0", "1.0") and self.axes is None:
        print("CREATED", s)
        traceback.print_stack(limit=8)
mtext.Text.__init__ = _init
import nature_style as ns
import fig6 as F
def grab(fig, *a, **k):
    plt.close(fig)
F.ns.save = grab
F.make_figure6()
print("done")
