import requests
import re

gses = [
    "GSE55235", "GSE55457", "GSE89408",
    "GSE77298", "GSE82107", "GSE114007",
    "GSE152805", "GSE200815", "GSE216651"
]

def gse_prefix(gse):
    num = gse[3:]
    if len(num) <= 3:
        return "GSEnnn"
    return "GSE" + num[:-3] + "nnn"

for gse in gses:
    pref = gse_prefix(gse)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}"
    print(f"=== {gse} ===")
    for sub in ["matrix/", "suppl/"]:
        url = f"{base}/{sub}"
        try:
            r = requests.get(url, timeout=15)
            if r.status_code == 200:
                links = re.findall(r'href="([^"]+)"', r.text)
                files = [l for l in links if not l.startswith('?') and not l.startswith('/')]
                print(f"  {sub}: {files[:10]}")
            else:
                print(f"  {sub}: HTTP {r.status_code}")
        except Exception as e:
            print(f"  {sub}: ERR {e}")

# Check genetic APIs
print("\n=== Genetic APIs ===")
endpoints = {
    "EBI_eQTL_Catalogue": "https://www.ebi.ac.uk/eqtl/api/v2/datasets?size=5",
    "GTEx_v2": "https://gtexportal.org/api/v2/dataset/tissueSiteDetail",
    "EBI_GWAS_Catalog": "https://www.ebi.ac.uk/gwas/summary-statistics/api/studies?size=3",
    "OpenGWAS": "https://api.opengwas.io/api/gwasinfo/ebi-a-GCST90013534",
    "Enrichr": "https://maayanlab.cloud/Enrichr/datasetStatistics",
}
for name, url in endpoints.items():
    try:
        r = requests.get(url, timeout=15)
        print(f"  {name}: HTTP {r.status_code}, len={len(r.text)}")
    except Exception as e:
        print(f"  {name}: ERR {e}")
