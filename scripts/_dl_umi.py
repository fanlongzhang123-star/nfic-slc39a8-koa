
import sys, os, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/"
f="GSE104782_allcells_UMI_count.txt.gz"
p=os.path.join("data/scrna/GSE104782", f)
if os.path.exists(p): os.remove(p)
with urllib.request.urlopen(base+f, timeout=120) as r, open(p,"wb") as out:
    while True:
        chunk=r.read(262144)
        if not chunk: break
        out.write(chunk)
print("done", os.path.getsize(p))
