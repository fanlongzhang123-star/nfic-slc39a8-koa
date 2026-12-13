import os
import io
import json
import requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
from tabix_http import download_small_file, TabixIndex, read_header_http, query_tabix_http

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
os.makedirs(LOCI_DIR, exist_ok=True)

# Clean any 0-byte failed files
for fn in os.listdir(GWAS_DIR):
    fp = os.path.join(GWAS_DIR, fn)
    if os.path.isfile(fp) and os.path.getsize(fp) == 0:
        os.remove(fp)

# 1. Finish downloading core eQTL Catalogue credible sets
print("=== 1. Downloading Core eQTL Catalogue Credible Sets ===")
cs_urls = {
    "QTD000001_Alasoo_Macro_Naive": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000001/QTD000001/QTD000001.credible_sets.tsv.gz",
    "QTD000006_Alasoo_Macro_IFNg": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000001/QTD000006/QTD000006.credible_sets.tsv.gz",
    "QTD000021_BLUEPRINT_Monocyte": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000021/QTD000021.credible_sets.tsv.gz",
    "QTD000031_BLUEPRINT_Tcell": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000002/QTD000031/QTD000031.credible_sets.tsv.gz",
    "QTD000216_GTEx_Fibroblast": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000216/QTD000216.credible_sets.tsv.gz",
    "QTD000356_GTEx_WholeBlood": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000356/QTD000356.credible_sets.tsv.gz",
}
for label, url in cs_urls.items():
    out = os.path.join(GWAS_DIR, f"{label}_cs.tsv.gz")
    download_small_file(url, out)
    print(f"  OK {label}: {os.path.getsize(out)} bytes")

# 2. Ensembl GRCh38 coordinates for candidate genes
cand_genes = [
    "S100A9", "S100A8", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "TCF7L2",
    "NFIC", "NFIX", "PTPRS", "ZFHX3", "NOL3", "HSPB6", "HPS5", "FANCI", "SPCS3",
    "BATF", "STAT2", "CEBPB", "KLF4", "RXRA", "PRDM14",
    "TLR4", "CD14", "SPP1", "CD44", "ITGB1", "MMP1", "IL18"
]
print("\n=== 2. Looking up GRCh38 Gene Coordinates via Ensembl ===")
gene_meta_path = os.path.join(GWAS_DIR, "candidate_genes_grch38.json")
if os.path.exists(gene_meta_path) and os.path.getsize(gene_meta_path) > 100:
    gene_meta = json.load(open(gene_meta_path))
else:
    r_ens = requests.post(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        json={"symbols": cand_genes},
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        timeout=30,
    )
    r_ens.raise_for_status()
    gene_meta = r_ens.json()
    json.dump(gene_meta, open(gene_meta_path, "w"), indent=2)
print(f"  Resolved {len(gene_meta)} genes")

# 3. Fetch EBI GWAS Catalog V2 RA Associations (GCST90132223) + KOA (GCST90566800) + Orru Immune Study Map
print("\n=== 3. Fetching RA (GCST90132223) & KOA (GCST90566800) Lead Associations ===")
ra_json_path = os.path.join(GWAS_DIR, "RA_GCST90132223_v2_assocs.json")
if not os.path.exists(ra_json_path):
    ra_assocs = []
    for page in range(20):
        u = f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id=GCST90132223&size=200&page={page}"
        r = requests.get(u, timeout=30)
        if r.status_code != 200:
            break
        d = r.json()
        items = d.get("_embedded", {}).get("associations", [])
        if not items:
            break
        ra_assocs.extend(items)
        if page + 1 >= d.get("page", {}).get("totalPages", 1):
            break
    json.dump(ra_assocs, open(ra_json_path, "w"))
    print(f"  Fetched {len(ra_assocs)} RA associations")

# Also look up Orru 2020 Immune Cell GWAS traits related to Monocytes, Macrophages/mDC, B cells, T cells
orru_path = os.path.join(GWAS_DIR, "orru_immune_studies.json")
if not os.path.exists(orru_path):
    orru_studies = []
    for page in range(15):
        r = requests.get(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=32929287&size=100&page={page}", timeout=30)
        if r.status_code != 200:
            break
        d = r.json()
        items = d.get("_embedded", {}).get("studies", [])
        if not items:
            break
        orru_studies.extend(items)
        if page + 1 >= d.get("page", {}).get("totalPages", 1):
            break
    json.dump(orru_studies, open(orru_path, "w"))
    print(f"  Fetched {len(orru_studies)} Orru 2020 immune studies")

# 4. Prepare Tabix indices for RA GWAS, KOA GWAS, Blood eQTL, Monocyte eQTL, Macrophage_IFNg eQTL
urls = {
    "RA": "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz",
    "KOA": "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/harmonised/GCST90566800.h.tsv.gz",
    "Blood": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000356/QTD000356.all.tsv.gz",
    "Mono": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000002/QTD000021/QTD000021.all.tsv.gz",
    "MacroIFNg": "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000001/QTD000006/QTD000006.all.tsv.gz",
}
tbi_filenames = {
    "RA": "RA_GCST90132223.tbi",
    "KOA": "KOA_GCST90566800.tbi",
    "Blood": "eQTL_Blood_QTD000356.tbi",
    "Mono": "eQTL_Mono_QTD000021.tbi",
    "MacroIFNg": "eQTL_MacroIFNg_QTD000006.tbi",
}
tbis = {}
headers = {}
print("\n=== 4. Preparing Tabix Indices ===")
for name, url in urls.items():
    tbi_p = os.path.join(GWAS_DIR, tbi_filenames[name])
    download_small_file(url + ".tbi", tbi_p)
    tbis[name] = TabixIndex(tbi_p)
    headers[name] = read_header_http(url).split("\t")
    print(f"  Ready {name}: {len(headers[name])} cols")

# 5. Query +/- 200kb cis-window around each candidate gene in parallel (4 workers)
def fetch_gene_loci(sym):
    if sym not in gene_meta:
        return f"SKIP {sym} (no coords)"
    info = gene_meta[sym]
    chrom = str(info["seq_region_name"])
    tss = info["start"] if info["strand"] == 1 else info["end"]
    win_start = max(1, tss - 200000)
    win_end = tss + 200000
    ens_id = info["id"]

    for name, url in urls.items():
        out_tsv = os.path.join(LOCI_DIR, f"{sym}_{name}.tsv.gz")
        if os.path.exists(out_tsv) and os.path.getsize(out_tsv) > 30:
            continue
        rows = query_tabix_http(url, tbis[name], headers[name], chrom, win_start, win_end)
        df_loc = pd.DataFrame(rows, columns=headers[name])
        if "gene_id" in df_loc.columns and not df_loc.empty:
            df_loc = df_loc[df_loc["gene_id"] == ens_id]
        df_loc.to_csv(out_tsv, sep="\t", index=False, compression="gzip")
    return f"OK {sym} (chr{chrom}:{win_start}-{win_end})"

print("\n=== 5. Querying +/-200kb GWAS & eQTL Summary Stats for 30 Candidate Loci ===")
with ThreadPoolExecutor(max_workers=4) as ex:
    futs = [ex.submit(fetch_gene_loci, sym) for sym in cand_genes]
    for fut in as_completed(futs):
        print(" ", fut.result())
print("\nAll candidate genetic loci fetched successfully!")
