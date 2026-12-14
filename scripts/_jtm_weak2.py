import json, re, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query, n=30):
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
CAUSAL = ["drives", "promotes", "induces", "causes", "leads to", "contributes to", "regulates", "mediates", "facilitates", "orchestrates"]
WET = ["western blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "immunofluoresc", "cck-8", "transwell", "xenograft", "flow cytometry", "elisa", "knockdown", "transfect", "mice", "in vivo", "in vitro"]
for label, Q in [
 ("hub/immune", J + " AND " + Y + ' AND ("hub genes" OR "immune infiltration" OR "bioinformatics analysis")'),
 ("docking/network", J + " AND " + Y + ' AND ("network pharmacology" OR "molecular docking")'),
]:
    j = q(Q, 20)
    print("==", label, "hits", j.get("hitCount"))
    for r in (j.get("resultList", {}).get("result") or [])[:12]:
        title = r.get("title") or ""
        ab = r.get("abstractText") or ""
        ct = [c for c in CAUSAL if re.search(r"\b" + c, title, re.I)]
        wet = [w for w in WET if re.search(w, ab, re.I)]
        print(f" causalTitle={ct} wetInAbs={wet[:2]} | {title[:120]}")
