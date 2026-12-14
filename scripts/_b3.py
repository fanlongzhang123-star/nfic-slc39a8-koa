
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.abspath("scripts"))
import generate_manuscript_figures as g
g.make_figure3()
print("DONE3", flush=True)
