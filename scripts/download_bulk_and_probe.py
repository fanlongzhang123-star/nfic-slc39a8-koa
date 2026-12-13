import os
import requests

data_dir = r"d:\Antigravity-------01\ra_koa_study\data"
os.makedirs(data_dir, exist_ok=True)

files_to_download = {
    "GSE55235_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE55nnn/GSE55235/matrix/GSE55235_series_matrix.txt.gz",
    "GSE55457_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE55nnn/GSE55457/matrix/GSE55457_series_matrix.txt.gz",
    "GSE89408_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89408/matrix/GSE89408_series_matrix.txt.gz",
    "GSE89408_GEO_count_matrix_rename.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89408/suppl/GSE89408_GEO_count_matrix_rename.txt.gz",
    "GSE77298_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE77nnn/GSE77298/matrix/GSE77298_series_matrix.txt.gz",
    "GSE82107_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE82nnn/GSE82107/matrix/GSE82107_series_matrix.txt.gz",
    "GSE114007-GPL11154_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114007/matrix/GSE114007-GPL11154_series_matrix.txt.gz",
    "GSE114007-GPL18573_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114007/matrix/GSE114007-GPL18573_series_matrix.txt.gz",
    "GSE114007_raw_counts.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114007/suppl/GSE114007_raw_counts.xlsx",
    "GPL96.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz",
    "GPL570.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
}

for fname, url in files_to_download.items():
    out = os.path.join(data_dir, fname)
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        print(f"SKIP {fname} ({os.path.getsize(out)} bytes)")
        continue
    print(f"Downloading {fname} ...")
    r = requests.get(url, stream=True, timeout=60)
    r.raise_for_status()
    with open(out, "wb") as f:
        for chunk in r.iter_content(chunk_size=1024*256):
            f.write(chunk)
    print(f"  OK: {os.path.getsize(out)} bytes")

print("\n=== scRNA-seq filelist.txt ===")
for gse, url in [
    ("GSE152805", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152805/suppl/filelist.txt"),
    ("GSE200815", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200815/suppl/filelist.txt"),
    ("GSE216651", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216651/suppl/filelist.txt"),
]:
    r = requests.get(url, timeout=20)
    print(f"--- {gse} ---")
    print(r.text[:1500])

print("\n=== Genetic APIs check ===")
for name, url in [
    ("GWAS_REST", "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/EFO_0000685"),
    ("GWAS_REST_OA", "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/EFO_0004616"),
    ("GWAS_Catalog_v2", "https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90132222"),
    ("eQTL_Cat_FTP", "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/"),
    ("eQTLGen_FTP", "https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"),
    ("OpenGWAS_associations", "https://api.opengwas.io/api/associations"),
]:
    try:
        r = requests.get(url, timeout=15)
        print(f"{name}: HTTP {r.status_code}, len={len(r.text)}, sample={r.text[:160]!r}")
    except Exception as e:
        print(f"{name}: ERR {e}")
