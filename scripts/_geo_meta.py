
import sys, json, urllib.request, re
sys.stdout.reconfigure(encoding="utf-8")
def esearch(q):
    u="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json&term="+urllib.parse.quote(q)
    return json.load(urllib.request.urlopen(u, timeout=30))["esearchresult"]["idlist"]
import urllib.parse
for gse in ["GSE104782","GSE169454"]:
    try:
        u=("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=brief" % gse)
        t=urllib.request.urlopen(u, timeout=40).read().decode("utf-8","ignore")
        for line in t.splitlines():
            if line.startswith("!Series_title") or line.startswith("!Series_summary") or line.startswith("!Series_sample_id") or line.startswith("!Series_platform_id"):
                print(gse, line[:200])
    except Exception as e:
        print(gse, "FAIL", repr(e))
    print()
