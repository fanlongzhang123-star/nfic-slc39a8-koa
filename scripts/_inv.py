
import sys, os, glob
sys.stdout.reconfigure(encoding="utf-8")
print("== py packages ==")
for m in ["scanpy","anndata","harmonypy","sklearn","statsmodels","matplotlib","seaborn","pandas","numpy","adjustText"]:
    try:
        mod=__import__(m); print(" ok", m, getattr(mod,"__version__",""))
    except Exception as e: print(" NO", m, type(e).__name__)
print("\n== results/scrna ==")
for root,dirs,files in os.walk("results/scrna"):
    for f in files[:40]:
        p=os.path.join(root,f); print(f" {os.path.getsize(p):>10} {p}")
    if root.count(os.sep)>3: dirs[:] = []
print("\n== data dirs ==")
for d in ["data","data/scrna","data/geo","results/scrna/cache"]:
    if os.path.isdir(d):
        print(" ", d, len(os.listdir(d)), os.listdir(d)[:8])
