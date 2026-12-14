import json, re, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
def get(url):
    for _ in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=90, context=ctx).read()
        except Exception:
            time.sleep(2)
    return b""
def q(query, n=1):
    url = (BASE + "search?format=json&resultType=idlist&pageSize=" + str(n) + "&query=" + urllib.parse.quote(query))
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
J = 'JOURNAL:"Journal of Translational Medicine"'
for label, query in [("total 2024-2026", J + " AND (PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026)"),
                     ("MR", J + ' AND (PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026) AND "Mendelian randomization"'),
                     ("single-cell", J + ' AND (PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026) AND "single-cell"'),
                     ("docking", J + ' AND (PUB_YEAR:2024 OR PUB_YEAR:2025 OR PUB_YEAR:2026) AND "molecular docking"')]:
    try:
        print(label, q(query).get("hitCount"))
    except Exception as e:
        print(label, "ERR", e)
print()
for pmcid, label in [("PMC13355338", "Cross-trait IBD-SpA"),
                     ("PMC13483683", "Multimodal myCAF"),
                     ("PMC13474854", "Meta-ERS osteoporosis"),
                     ("PMC13041394", "MR diabetic retinopathy")]:
    raw = get(BASE + pmcid + "/fullTextXML")
    if not raw:
        print(pmcid, "FAIL"); continue
    txt = raw.decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt); body = re.sub(r"\s+", " ", body)
    secs = [s.strip() for s in re.findall(r"<title>([^<]{3,90})</title>", txt)]
    print("==", label, pmcid, "| words", len(body.split()))
    print("  sections:", " / ".join(secs[:22]))
    nums = re.findall(r"(\d[\d,]{2,})\s*(?:cells|samples|patients|participants|individuals|SNPs|genes)", body)
    print("  scale mentions:", sorted(set(nums), key=lambda x: -int(x.replace(",", "")))[:8])
