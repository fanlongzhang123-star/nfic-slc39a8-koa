
import sys, gzip
sys.stdout.reconfigure(encoding="utf-8")
p = "data/scrna/GSE104782/GSE104782_allcells_UMI_count.txt.gz"
with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as fh:
    head = fh.readline().rstrip("\n").split("\t")
    n = 1
    last = ""
    for line in fh:
        n += 1
        last = line
print("lines", n, "cols", len(head))
print("header:", head[:5])
print("first data:", last[:120])
