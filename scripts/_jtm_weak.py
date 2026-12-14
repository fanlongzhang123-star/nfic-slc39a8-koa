import json, re, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
def get(url, timeout=90):
    for _ in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=timeout, context=ctx).read()
        except Exception:
            time.sleep(2)
    return b""
def q(query, n=20):
    url = (BASE + "search?format=json&resultType=core&pageSize=" + str(n) + "&query=" + urllib.parse.quote(query))
    for _ in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception:
            time.sleep(3)
    return {}
J = 'JOURNAL:"Journal of Translational Medicine"'
Y = "(PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026)"
Q = J + " AND " + Y + ' AND ("hub genes" OR "immune infiltration" OR "bioinformatics analysis" OR "single-cell analysis")'
j = q(Q, 30)
print("hits", j.get("hitCount"))
CAUSAL = ["drives", "promotes", "induces", "causes", "leads to", "contributes to", "regulates", "mediates", "facilitates"]
WET = ["western blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "immunofluoresc", "cck-8", "transwell", "xenograft", "flow cytometry", "elisa", "knockdown", "overexpression in vitro", "cell transfection", "mice were"]
rows = []
for r in (j.get("resultList", {}).get("result") or []):
    pmcid = r.get("pmcid")
    title = r.get("title") or ""
    ab = (r.get("abstractText") or "")
    if not pmcid:
        continue
    raw = get(BASE + pmcid + "/fullTextXML")
    if not raw:
        continue
    txt = raw.decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt); body = re.sub(r"\s+", " ", body)
    m_idx = body.find("Materials and methods")
    if m_idx < 0:
        m_idx = body.find("Methods")
    methods = body[m_idx:m_idx + 50000] if m_idx >= 0 else body
    wet = sum(1 for w in WET if re.search(w, methods, re.I))
    causal_title = [c for c in CAUSAL if re.search(r"\b" + c, title, re.I)]
    causal_abs = [c for c in CAUSAL if re.search(r"\b" + c, ab, re.I)]
    gse = len(set(re.findall(r"GSE\d{4,6}", txt)))
    rows.append((wet, len(causal_title), len(causal_abs), gse, pmcid, title))
rows.sort(key=lambda x: (x[0], -x[1]))
for wet, ct, ca, gse, pmcid, title in rows[:16]:
    print(f"wet={wet} causalTitle={ct} causalAbs={ca} GSE={gse} {pmcid} | {title[:110]}")
