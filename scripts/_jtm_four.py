import re, ssl, time, urllib.request, json
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
WET = ["western blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "immunofluoresc", "cck-8", "transwell",
       "xenograft", "flow cytometry", "elisa", "transfect", "mice were", "mouse model", "cell culture"]
CAUSAL = ["drives", "promotes", "induces", "causes", "leads to", "contributes to", "regulates", "mediates", "orchestrates"]
def q(query):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize=1&query="
           + urllib.parse.quote(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
def get(url):
    for _ in range(2):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=70, context=ctx).read()
        except Exception:
            time.sleep(2)
    return b""
targets = ["PMC13681811", "PMC13656440", "PMC13508398", "PMC13584501"]
for pmcid in targets:
    raw = get(BASE + pmcid + "/fullTextXML")
    if not raw:
        print(pmcid, "FAIL"); continue
    txt = raw.decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt); body = re.sub(r"\s+", " ", body)
    title = (re.search(r"<article-title>(.*?)</article-title>", txt, re.S) or [None, ""])[1]
    title = re.sub(r"<[^>]+>", "", title)[:150]
    m = body.find("Materials and methods")
    if m < 0:
        m = body.find("Methods")
    methods = body[m:m + 50000] if m >= 0 else body
    wet_m = sorted(set(w for w in WET if re.search(w, methods, re.I)))
    wet_all = sorted(set(w for w in WET if re.search(w, body, re.I)))
    secs = [re.sub(r"<[^>]+>", "", s).strip()[:45] for s in re.findall(r"<title>([^<]{3,80})</title>", txt)]
    abs_m = re.search(r"<abstract>(.*?)</abstract>", txt, re.S)
    ab = re.sub(r"<[^>]+>", " ", abs_m.group(1)) if abs_m else ""
    ab = re.sub(r"\s+", " ", ab)[:600]
    print("==", pmcid, "|", title)
    print("   words", len(body.split()), "| GSE", len(set(re.findall(r"GSE\d{4,6}", txt))), "| wet in methods:", wet_m if wet_m else "NONE")
    print("   wet anywhere:", wet_all[:5])
    print("   methods subsections:", [s for s in secs if len(s) > 8][:12])
    print("   abstract:", ab)
    print()
