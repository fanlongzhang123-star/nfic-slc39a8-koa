import ssl, json, urllib.request, time
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
files = json.loads(urllib.request.urlopen(urllib.request.Request(
    "https://www.ebi.ac.uk/pride/ws/archive/v3/projects/PXD062696/files",
    headers={"User-Agent": "Mozilla/5.0"}), timeout=40, context=ctx).read())
u = None
for f in files:
    if f.get("fileName", "").endswith("pg_matrix.tsv"):
        for loc in f.get("publicFileLocations", []):
            v = loc.get("value", "")
            if v.startswith("ftp://"):
                u = "https://ftp.pride.ebi.ac.uk/" + v.split("ftp.pride.ebi.ac.uk/", 1)[1]
print("URL", u)
for attempt in range(3):
    try:
        req = urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"})
        raw = urllib.request.urlopen(req, timeout=180, context=ctx).read()
        print("OK", len(raw))
        open("results/hardening/_pg_matrix.tsv", "wb").write(raw)
        break
    except Exception as e:
        print("attempt", attempt, type(e).__name__, str(e)[:200])
        time.sleep(3)
