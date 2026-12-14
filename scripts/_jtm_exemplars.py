import json, re, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
def get(url, timeout=60):
    for _ in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=timeout, context=ctx).read()
        except Exception:
            time.sleep(2)
    return b""
def q(query, n=1):
    url = (BASE + "search?format=json&resultType=core&pageSize=" + str(n) + "&query=" + urllib.parse.quote(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
WET = ["western blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "immunofluoresc", "cck-8", "transwell", "xenograft", "flow cytometry", "elisa", "transfect", "mice were", "mouse model"]
targets = [
 ('TITLE:"CXCL12" AND JOURNAL:"Journal of Translational Medicine"', "CXCL12 IPF-COPD"),
 ('TITLE:"spatially segregated immune subsets"', "spatial immune subsets"),
 ('TITLE:"Ion channel gene signature"', "ion channel liver fibrosis"),
 ('TITLE:"Programmed cell death and risk of diabetic retinopathy"', "MR diabetic retinopathy"),
]
for query, label in targets:
    j = q(query)
    rs = j.get("resultList", {}).get("result") or []
    if not rs:
        print("==", label, "not found"); continue
    r = rs[0]
    pmcid = r.get("pmcid") or ""
    print("==", label, "|", r.get("pubYear"), "|", (r.get("title") or "")[:120])
    print("   abs:", (r.get("abstractText") or "").replace("<h4>", " ")[:420])
    if not pmcid:
        print("   no pmcid"); continue
    txt = get(BASE + pmcid + "/fullTextXML").decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt); body = re.sub(r"\s+", " ", body)
    m_idx = body.find("Materials and methods")
    if m_idx < 0:
        m_idx = body.find("Methods")
    methods = body[m_idx:m_idx + 45000] if m_idx >= 0 else body
    wet = sorted(set(w for w in WET if re.search(w, methods, re.I)))
    print("   wet-lab in methods:", wet[:6] if wet else "NONE")
