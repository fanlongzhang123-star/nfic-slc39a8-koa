
import sys, os, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
os.makedirs("data/scrna/GSE104782", exist_ok=True)
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/"
files=["GSE104782_allcells_UMI_count.txt.gz","GSE104782_all_processed_data_barcode.txt.gz",
       "GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx"]
for f in files:
    p=os.path.join("data/scrna/GSE104782", f)
    need=True
    if os.path.exists(p):
        sz=os.path.getsize(p)
        print("existing", f, sz, flush=True)
        need = swallows = False
    if not need: continue
    with urllib.request.urlopen(base+f, timeout=120) as r, open(p,"wb") as out:
        while True:
            chunk=r.read(65536)
            if not chunk: break
            out.write(chunk)
    print("done", f, os.path.getsize(p), flush=True)
