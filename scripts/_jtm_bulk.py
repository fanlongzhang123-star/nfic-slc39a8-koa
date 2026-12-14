import json, re, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
def q(query, n=12):
    url = (BASE + "search?format=json&resultType=core&pageSize=" + str(n) + "&query=" + urllib.parse.quote(query))
    for _ in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception:
            time.sleep(3)
    return {}
def get(url):
    for _ in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=90, context=ctx).read()
        except Exception:
            time.sleep(2)
    return b""
STRONG = ["western blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "cck-8", "transwell",
          "xenograft", "flow cytometry", "elisa", "luciferase", "haematoxylin", "cell transfection"]
J = 'JOURNAL:"Journal of Translational Medicine"'
Y = "(PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026)"
j = q(J + " AND " + Y + ' AND "Mendelian randomization"', 14)
rows = j.get("resultList", {}).get("result") or []
print("candidates", len(rows))
for r in rows:
    pmcid = r.get("pmcid")
    if not pmcid:
        continue
    raw = get(BASE + pmcid + "/fullTextXML")
    if not raw:
        print(pmcid, "FAIL"); continue
    txt = raw.decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt)
    body = re.sub(r"\s+", " ", body)
    methods_idx = body.find("Materials and methods")
    if methods_idx < 0:
        methods_idx = body.find("Methods")
    methods_txt = body[methods_idx:methods_idx + 60000] if methods_idx >= 0 else body
    strong = {w: len(re.findall(w, methods_txt, re.I)) for w in STRONG}
    strong = {k: v for k, v in strong.items() if v}
    gse = sorted(set(re.findall(r"GSE\d{4,6}", txt)))
    print("==", r.get("pubYear"), pmcid, "|", (r.get("title") or "")[:90])
    print("   GSE", len(gse), "| methods wet terms", strong if strong else "NONE")
