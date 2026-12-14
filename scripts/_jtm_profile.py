import json, re, ssl, time, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
IDS = {
 "PMC13041394": "MR diabetic retinopathy",
 "PMC13011563": "MR intervertebral disc herniation",
 "PMC13818169": "Genetic prioritisation VTE",
 "PMC13849639": "Multi-omics AKI-to-CKD + structure",
 "PMC13825709": "Praziquantel ESR1 network",
 "PMC13584501": "Acidosis signature breast cancer",
}
WET = ["western blot", "western-blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "immunofluoresc",
       "cck-8", "cell counting kit", "would healing", "wound healing", "transwell", "xenograft",
       "flow cytometry", "elisa", "haematoxylin", "hematoxylin", "knockdown", "transfect",
       "overexpress", "cell culture", "in vivo", "in vitro", "mice", "mouse model", "patient samples"]
def get(url):
    for _ in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(req, timeout=90, context=ctx).read()
        except Exception:
            time.sleep(3)
    return b""
for pmcid, label in IDS.items():
    raw = get(BASE + pmcid + "/fullTextXML")
    if not raw:
        print(label, "FETCH FAIL"); continue
    txt = raw.decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt)
    body = re.sub(r"\s+", " ", body)
    gse = sorted(set(re.findall(r"GSE\d{4,6}", txt)))
    prj = sorted(set(re.findall(r"PRJ[NE][AB]\d{5,8}", txt)))
    figs = len(re.findall(r"<fig\b", txt))
    tabs = len(re.findall(r"<table-wrap\b", txt))
    secs = re.findall(r"<title>([^<]{3,90})</title>", txt)
    wet_hits = {w: len(re.findall(w, body, re.I)) for w in WET}
    wet_pos = sorted([(v, k) for k, v in wet_hits.items() if v > 0], reverse=True)[:6]
    print("==", label, pmcid)
    print("  words", len(body.split()), "| figs", figs, "| tables", tabs, "| GSE", len(gse), gse[:6], "| PRJ", prj)
    print("  sections:", [s.strip()[:40] for s in secs[:14]])
    print("  wet-ish terms:", wet_pos)
    print()
