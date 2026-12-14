import json, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
def q(query, n=8, tries=4):
    url = (BASE + "?format=json&resultType=core&pageSize=" + str(n) + "&query=" + urllib.parse.quote(query))
    last = None
    for _ in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception as e:
            last = e; time.sleep(3)
    raise last
J = 'JOURNAL:"Journal of Translational Medicine"'
Y = "(PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026)"
topics = {
    "MR": '"Mendelian randomization"',
    "BIOINF": '(bioinformatics OR "integrative analysis")',
    "DOCK": '("molecular docking" OR "molecular dynamics")',
    "SC": '"single-cell RNA"',
}
for k, t in topics.items():
    try:
        j = q(J + " AND " + Y + " AND " + t)
    except Exception as e:
        print(k, "FAIL", e); continue
    print("==", k, "hits", j.get("hitCount"))
    for r in (j.get("resultList", {}).get("result") or [])[:8]:
        print("  ", r.get("pubYear"), "|", (r.get("title") or "")[:120], "| PMID", r.get("pmid"), "| PMCID", r.get("pmcid"))
