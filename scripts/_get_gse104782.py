
import sys, os, urllib.request, gzip
sys.stdout.reconfigure(encoding="utf-8")
os.makedirs("data/scrna/GSE104782", exist_ok=True)
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/"
files=["GSE104782_allcells_UMI_count.txt.gz","GSE104782_all_processed_data_barcode.txt.gz",
       "GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx"]
for f in files:
    p=os.path.join("data/scrna/GSE104782", f)
    if os.path.exists(p) and os.path.getsize(p)>0:
        print("have", f, os.path.getsize(p)); continue
    urllib.request.urlretrieve(base+f, p)
    print("got", f, os.path.getsize(p))
# inspect
import pandas as pd
p="data/scrna/GSE104782/GSE104782_allcells_UMI_count.txt.gz"
with gzip.open(p,"rt",encoding="utf-8",errors="ignore") as fh:
    for i,l in zip(range(3), fh):
        print("LINE", i, l[:300].replace("\t"," | "))
b="data/scrna/GSE104782/GSE104782_all_processed_data_barcode.txt.gz"
with gzip.open(b,"rt",encoding="utf-8",errors="ignore") as fh:
    lines=[next(fh) for _ in range(5)]
print("BARCODES:", [x.strip() for x in lines])
