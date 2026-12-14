
import sys, time, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
def probe(url, nbytes=1_000_000, label=""):
    t0=time.time()
    try:
        req=urllib.request.Request(url, headers={"User-Agent":"python"})
        r=urllib.request.urlopen(req, timeout=20)
        got=0
        while got < nbytes:
            chunk=r.read(65536)
            if not chunk: break
            got += len(chunk)
        dt=time.time()-t0
        print(f"{label}: {got/1e6:.2f} MB in {dt:.1f}s = {got/1e6/dt:.2f} MB/s")
    except Exception as e:
        print(label, "FAIL", repr(e)[:120])
probe("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104782/suppl/GSE104782_allcells_UMI_count.txt.gz", 1_000_000, "GEO")
probe("https://pypi.org/simple/", 100_000, "PyPI")
