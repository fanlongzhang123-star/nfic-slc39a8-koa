
import sys, json, urllib.request
sys.stdout.reconfigure(encoding="utf-8")
url = "https://rest.uniprot.org/uniprotkb/Q9C0K1.json?fields=ft_topo_dom,ft_transmem,ft_signal"
try:
    req = urllib.request.Request(url, headers={"User-Agent":"dsh"})
    j = json.load(urllib.request.urlopen(req, timeout=30))
    for f in j.get("features", []):
        if f["type"] in ("Transmembrane","Topological domain"):
            print(f["type"], f["location"]["start"]["value"], "-", f["location"]["end"]["value"], "|", f.get("description",""))
except Exception as e:
    print("FAIL", repr(e))
