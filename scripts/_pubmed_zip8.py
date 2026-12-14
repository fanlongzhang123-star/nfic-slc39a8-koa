
import sys, json, urllib.request, urllib.parse
sys.stdout.reconfigure(encoding="utf-8")
def esearch(q, n=8):
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=%d&term=%s" % (n, urllib.parse.quote(q))
    return json.load(urllib.request.urlopen(u, timeout=30))["esearchresult"]["idlist"]
def abstracts(ids):
    if not ids: return ""
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=text&rettype=abstract&id=" + ",".join(ids)
    return urllib.request.urlopen(u, timeout=40).read().decode("utf-8","ignore")
for q in ['ZIP8 SLC39A8 structure transmembrane helices', 'ZIP8 cryo-EM structure zinc transport']:
    ids = esearch(q)
    print("\n#### QUERY:", q, ids)
    txt = abstracts(ids)
    print(txt[:3500])
