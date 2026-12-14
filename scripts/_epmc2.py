
import sys, json, urllib.request, urllib.parse
sys.stdout.reconfigure(encoding="utf-8")
def epmc(q, n=5):
    u = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%s&format=json&pageSize=%d&resultType=core"
         % (urllib.parse.quote(q), n))
    return json.load(urllib.request.urlopen(u, timeout=40))
j = epmc('EXT_ID:41232668')
for r in j.get("resultList",{}).get("result",[]):
    print("TITLE:", r.get("title"))
    print("JOURNAL:", r.get("journalTitle"), r.get("pubYear"))
    print("ABSTRACT:", (r.get("abstractText") or "")[:3000])
print("\n==== cryo-EM ====")
j2 = epmc('"ZIP8" AND ("cryo-EM" OR "cryo-electron")', 6)
for r in j2.get("resultList",{}).get("result",[]):
    print("-", r.get("pubYear"), r.get("title")[:160], "| PMID", r.get("pmid"))
    print("   ", (r.get("abstractText") or "")[:500].replace("\n"," "))
