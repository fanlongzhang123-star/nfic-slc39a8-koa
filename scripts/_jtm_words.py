import re, ssl, time, urllib.request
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
for pmcid, label in [("PMC13041394", "MR diabetic retinopathy"),
                     ("PMC13355338", "Cross-trait IBD-SpA"),
                     ("PMC13474854", "Meta-ERS osteoporosis")]:
    txt = get(BASE + pmcid + "/fullTextXML").decode("utf-8", "ignore")
    body = re.sub(r"<[^>]+>", " ", txt); body = re.sub(r"\s+", " ", body)
    for key in ["Conclusion", "Conclusion and perspectives", "Limitations"]:
        i = body.find(key)
        if i > 0:
            print("==", label, "|", key)
            print(body[i:i + 900])
            print()
            break
