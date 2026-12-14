import json, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query, n=12):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize="
           + str(n) + "&query=" + urllib.parse.quote(query))
    for _ in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception as e:
            print("retry", type(e).__name__); time.sleep(3)
    return {}
J = 'JOURNAL:"Journal of Translational Medicine"'
Y = "(PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026)"
NO = (' NOT METHODS:"western blot" NOT METHODS:"qRT-PCR" NOT METHODS:"immunohistochemistry"'
      ' NOT METHODS:"cell transfection" NOT METHODS:"CCK-8" NOT METHODS:"flow cytometry" NOT METHODS:"ELISA"')
queries = {
 "GEO_no_wet": J + " AND " + Y + ' AND METHODS:"Gene Expression Omnibus"' + NO,
 "singlecell_no_wet": J + " AND " + Y + ' AND METHODS:"single-cell RNA"' + NO,
 "docking_no_wet": J + " AND " + Y + ' AND METHODS:"molecular docking"' + NO,
 "MR_no_wet": J + " AND " + Y + ' AND METHODS:"Mendelian randomization"' + NO,
}
for k, query in queries.items():
    j = q(query, 12)
    print("==", k, "hits", j.get("hitCount"))
    for r in (j.get("resultList", {}).get("result") or [])[:8]:
        print("  ", r.get("pubYear"), "|", (r.get("title") or "")[:120], "|", r.get("pmcid"))
