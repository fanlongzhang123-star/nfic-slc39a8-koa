import json, ssl, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query, n=2):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize="
           + str(n) + "&query=" + urllib.parse.quote(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
for label, query in [
    ("PHASE3", "EXT_ID:27298414"),
    ("PHASE2", "EXT_ID:21931019"),
    ("MYELOMA", 'tasquinimod AND "multiple myeloma"'),
    ("PK", 'tasquinimod AND pharmacokinetic*'),
    ("S100A9", '"S100A9" AND "quinoline-3-carboxamides"'),
]:
    try:
        j = q(query)
    except Exception as e:
        print(label, "FAIL", type(e).__name__, str(e)[:120]); continue
    rs = j.get("resultList", {}).get("result", [])
    print("==", label, "hits", j.get("hitCount"))
    for r in rs[:2]:
        print(" title:", r.get("title"))
        print(" journal:", (r.get("journalInfo") or {}).get("journal", {}).get("title"), r.get("pubYear"),
              "PMID:", r.get("pmid"), "DOI:", r.get("doi"))
        print(" abstract:", (r.get("abstractText") or "")[:800].replace(chr(10), " "))
