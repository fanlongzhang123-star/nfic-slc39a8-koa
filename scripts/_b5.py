
import sys, os
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.abspath("scripts"))
import generate_manuscript_figures as g
for fn in [g.make_figure5, g.make_figure6, g.make_figure7, g.make_supp_figure9]:
    try:
        fn(); print("OK", fn.__name__, flush=True)
    except Exception as e:
        import traceback; traceback.print_exc()
        print("[FAIL]", fn.__name__, type(e).__name__, e, flush=True)
print("DONE5", flush=True)
