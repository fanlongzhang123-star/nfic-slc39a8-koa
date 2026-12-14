
import sys, json, urllib.request, urllib.parse
sys.stdout.reconfigure(encoding="utf-8")
def epmc(q, n=6):
    u = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%s&format=json&pageSize=%d&resultType=core"
         % (urllib.parse.quote(q), n))
    return json.load(urllib.request.urlopen(u, timeout=40))
for q in ['"ZIP8" AND (structure OR "transmembrane")', 'TITLE:"ZIP8" AND structure']:
    try:
        j = epmc(q)
        print("\n#### Q:", q, "hits", j.get("hitCount"))
        for r in j.get("resultList",{}).get("result",[]):
            print("-", r.get("pubYear"), r.get("title")[:150], "|", r.get("journalTitle"), "| PMID", r.get("pmid"))
            ab = (r.get("abstractText") or "")[:600]
            print("   ", ab.replace("\n"," "))
    except Exception as e:
        print("FAIL", q, repr(e))
