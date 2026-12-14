import re, ssl, time, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
WET = ["western blot", "qrt-pcr", "rt-qpcr", "immunohistochem", "immunofluoresc", "cck-8", "transwell",
       "xenograft", "flow cytometry", "elisa", "transfect", "mice were", "mouse model", "cell culture", "in vitro"]
for pmcid, label in [("PMC13584501", "Acidosis signature breast cancer"),
                     ("PMC12888239", "Cystatin C diabetic retinopathy"),
                     ("PMC13483683", "Multimodal myCAF")]:
    try:
        req = urllib.request.Request(BASE + pmcid + "/fullTextXML", headers={"User-Agent": "Mozilla/5.0"})
        txt = urllib.request.urlopen(req, timeout=70, context=ctx).read().decode("utf-8", "ignore")
    except Exception as e:
        print(label, "FETCH FAIL", type(e).__name__); continue
    body = re.sub(r"<[^>]+>", " ", txt); body = re.sub(r"\s+", " ", body)
    m = body.find("Materials and methods")
    if m < 0:
        m = body.find("Methods")
    methods = body[m:m + 50000] if m >= 0 else body
    wet = sorted(set(w for w in WET if re.search(w, methods, re.I)))
    secs = [s.strip()[:40] for s in re.findall(r"<title>([^<]{3,80})</title>", txt)]
    print("==", label, "| words", len(body.split()), "| GSE", len(set(re.findall(r"GSE\d{4,6}", txt))))
    print("   wet in methods:", wet if wet else "NONE")
    print("   methods subsections:", [s for s in secs if len(s) > 6][:14])
    print()
