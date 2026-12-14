import json, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query, n=10):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize="
           + str(n) + "&query=" + urllib.parse.quote(query))
    for _ in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception:
            time.sleep(3)
    return {}
J = 'JOURNAL:"Journal of Translational Medicine"'
Y = "(PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026)"
queries = [
  J + " AND " + Y + ' AND (osteoarthritis OR "rheumatoid arthritis")',
  J + " AND " + Y + ' AND ("multi-omics" OR "integrative analysis" OR "bioinformatics")',
]
seen = set()
for query in queries:
    j = q(query, 12)
    for r in (j.get("resultList", {}).get("result") or []):
        t = (r.get("title") or "").strip()
        if not t or t in seen:
            continue
        seen.add(t)
        ab = (r.get("abstractText") or "").replace("<h4>", " | ").replace("</h4>", ": ")
        ab = ab.replace("<p>", " ").replace("</p>", " ")
        print("TITLE:", t)
        print("  words", len(t.split()), "| colon", ":" in t)
        print("  ABS:", ab[:420])
        print()
