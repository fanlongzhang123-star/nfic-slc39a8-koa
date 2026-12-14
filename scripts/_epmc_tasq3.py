import json, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query, n=6, tries=4):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize="
           + str(n) + "&query=" + urllib.parse.quote(query))
    last = None
    for _ in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception as e:
            last = e; time.sleep(3)
    raise last
j = q("EXT_ID:27298414", 1)
print("PHASE3 FULL:", (j["resultList"]["result"][0].get("abstractText") or "").replace(chr(10), " ")[1500:3000])
print()
j = q('TITLE:"tasquinimod"', 8)
print("TITLE HITS", j.get("hitCount"))
for r in j["resultList"]["result"]:
    print("-", r.get("pubYear"), "|", r.get("title")[:130], "|", (r.get("journalInfo") or {}).get("journal", {}).get("title"), "| PMID", r.get("pmid"))
print()
j = q('"S100A9" AND "quinoline-3-carboxamides"', 3)
print("S100A9 HITS", j.get("hitCount"))
for r in j["resultList"]["result"][:3]:
    print("-", r.get("pubYear"), "|", r.get("title")[:140], "|", (r.get("journalInfo") or {}).get("journal", {}).get("title"), "| PMID", r.get("pmid"), "|", r.get("doi"))
