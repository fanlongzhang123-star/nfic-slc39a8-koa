import requests
import json
import pandas as pd
import io

print("=== 1. EBI GWAS Catalog V2 Studies ===")
for q in ["rheumatoid arthritis", "knee osteoarthritis"]:
    url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies?disease_trait={requests.utils.quote(q)}&full_pvalue_set=true&size=15"
    r = requests.get(url, timeout=20)
    data = r.json()
    studies = data.get("_embedded", {}).get("studies", [])
    print(f"\nQuery '{q}': {len(studies)} studies")
    if studies:
        print("  Keys sample:", list(studies[0].keys()))
    for s in studies[:10]:
        print(" ", s.get("accession_id"), "|", s.get("initial_sample_size", "")[:80], "|", s.get("full_pvalue_set"), "|", s.get("pubmed_id"))

print("\n=== 2. Check EBI GWAS Catalog V2 Associations for Candidate Genes ===")
cand_genes = ["S100A9", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "TCF7L2", "NFIC", "NFIX", "BATF", "STAT2", "TLR4", "CD14"]
for g in cand_genes[:6]:
    u = f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?mapped_gene={g}&size=10"
    r = requests.get(u, timeout=15)
    print(f"Gene {g} GWAS assoc: HTTP {r.status_code}, len={len(r.text)}")
    if r.status_code == 200:
        assocs = r.json().get("_embedded", {}).get("associations", [])
        print(f"  count={len(assocs)}")

print("\n=== 3. Check GTEx v2 API for eQTLs ===")
u_gtex = "https://gtexportal.org/api/v2/reference/gene?geneId=S100A9"
rg = requests.get(u_gtex, timeout=15)
print("GTEx gene lookup:", rg.status_code, rg.text[:300])

print("\n=== 4. Check eQTL Catalogue FTP & HTTP ===")
r_eq = requests.get("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv", timeout=20)
eqtl_df = pd.read_csv(io.StringIO(r_eq.text), sep="\t")
hits = eqtl_df[(eqtl_df["quant_method"] == "ge") & (eqtl_df["tissue_label"].str.contains("macrophage|monocyte|blood|fibroblast", case=False, na=False))]
print(hits[["study_label", "dataset_id", "sample_group", "tissue_label", "sample_size", "ftp_path"]].head(10).to_string(index=False))

print("\n=== 5. Check HTTP mirror of ftp.ebi.ac.uk ===")
try:
    r_http = requests.get("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/", timeout=15)
    print("HTTP ftp.ebi.ac.uk:", r_http.status_code, r_http.text[:250])
except Exception as e:
    print("HTTP ftp.ebi.ac.uk err:", e)
