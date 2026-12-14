
import sys, os, time, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/GSE104782_allcells_UMI_count.txt.gz"
p="data/scrna/GSE104782/GSE104782_allcells_UMI_count.txt.gz"
TOTAL=10695479  # approx from HEAD (10.2 MB)
for attempt in range(40):
    have = os.path.getsize(p) if os.path.exists(p) else 0
    if have >= TOTAL - 2000:
        print("complete", have, flush=True); break
    req = urllib.request.Request(URL, headers={"Range": f"bytes={have}-"})
    try:
        with urllib.request.urlopen(req, timeout=45) as r, open(p, "ab") as out:
            while True:
                chunk = r.read(131072)
                if not chunk: break
                out.write(chunk)
        print("attempt", attempt, "size", os.path.getsize(p), flush=True)
    except Exception as e:
        print("retry", attempt, os.path.getsize(p), repr(e)[:80], flush=True)
        time.sleep(2)
print("final", os.path.getsize(p), flush=True)
