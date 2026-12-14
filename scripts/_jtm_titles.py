import json, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query, n=15):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize="
           + str(n) + "&query=" + urllib.parse.quote(query))
    for _ in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception:
            time.sleep(3)
    return {}
j = q('JOURNAL:"Journal of Translational Medicine" AND (PUB_YEAR:2026) AND (osteoarthritis OR "rheumatoid arthritis" OR synovium OR cartilage)', 16)
print("hits", j.get("hitCount"))
for r in (j.get("resultList", {}).get("result") or []):
    t = r.get("title") or ""
    print(len(t.split()), "|", t[:170])
