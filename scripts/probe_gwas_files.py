import requests
import re

urls = [
    ("RA_GCST90132223", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/"),
    ("RA_GCST90132223_harm", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/"),
    ("KOA_GCST007090", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007090/"),
    ("KOA_GCST007090_harm", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007090/harmonised/"),
    ("KOA_GCST90566800", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/"),
    ("Immune_GCST90001391", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90001001-GCST90002000/GCST90001391/"),
]

for name, u in urls:
    r = requests.get(u, timeout=15)
    print(f"=== {name}: HTTP {r.status_code} ===")
    if r.status_code == 200:
        for line in r.text.splitlines():
            if "href=" in line and not "Parent Directory" in line and not "Name</a>" in line:
                print(" ", re.sub(r"<[^>]+>", " ", line).strip())

# Test GTEx v2 singleTissueEqtl
print("\n=== GTEx v2 singleTissueEqtl test (S100A9 = ENSG00000163220.10) ===")
r = requests.get("https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000163220.10&tissueSiteDetailId=Whole_Blood&itemsPerPage=5", timeout=15)
print(r.status_code, r.text[:400])

# Test eQTL Catalogue credible sets
print("\n=== eQTL Catalogue Credible Sets ===")
for qts, qtd, lbl in [
    ("QTS000001", "QTD000001", "Alasoo_Macro_Naive"),
    ("QTS000001", "QTD000006", "Alasoo_Macro_IFNg"),
    ("QTS000002", "QTD000021", "BLUEPRINT_Monocyte"),
    ("QTS000015", "QTD000356", "GTEx_Blood"),
]:
    u = f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/credible_sets/{qtd}.purity_filtered.tsv.gz"
    r = requests.head(u, timeout=15)
    print(lbl, u, r.status_code, r.headers.get("Content-Length"))
