import json, ssl, time, urllib.parse, urllib.request
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def q(query):
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize=1&query="
           + urllib.parse.quote(query))
    for _ in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            return json.loads(urllib.request.urlopen(req, timeout=60, context=ctx).read())
        except Exception:
            time.sleep(3)
    return {}
for pid in ["21931019", "27298414", "19402754"]:
    j = q("EXT_ID:" + pid)
    r = (j.get("resultList", {}).get("result") or [{}])[0]
    print(pid, "|", r.get("title"))
    print("  authors:", r.get("authorString"))
    print("  journal:", (r.get("journalInfo") or {}).get("journal", {}).get("title"), r.get("pubYear"),
          (r.get("journalInfo") or {}).get("volume"), (r.get("journalInfo") or {}).get("issue"),
          r.get("pageInfo"), "| DOI", r.get("doi"))
