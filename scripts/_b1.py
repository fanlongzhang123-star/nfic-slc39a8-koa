
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.abspath("scripts"))
import generate_manuscript_figures as g
g.make_figure1()
print("DONE1")
