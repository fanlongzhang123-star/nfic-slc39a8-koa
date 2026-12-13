import os
import requests
import gseapy as gp

REF_DIR = r"d:\Antigravity-------01\ra_koa_study\data\references"
os.makedirs(REF_DIR, exist_ok=True)

# 1. Enrichr libraries via gseapy (cached locally as JSON)
import json
libs = [
    "TRRUST_Transcription_Factors_2019",
    "ChEA_2022",
    "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X",
    "GO_Biological_Process_2023",
    "KEGG_2021_Human",
    "Reactome_2022",
    "CellMarker_2024",
    "Azimuth_2023",
]
for lib in libs:
    out = os.path.join(REF_DIR, f"{lib}.json")
    if os.path.exists(out):
        print(f"SKIP {lib}")
        continue
    try:
        d = gp.get_library(name=lib, organism="Human")
        with open(out, "w", encoding="utf-8") as f:
            json.dump(d, f)
        print(f"OK {lib}: {len(d)} sets")
    except Exception as e:
        print(f"ERR {lib}: {e}")

# 2. LM22 & MCP-counter / Immune gene sets from reliable GitHub / OmniPath mirrors
urls = {
    "LM22.txt": [
        "https://raw.githubusercontent.com/IOBR/IOBR/master/data-raw/lm22.txt",
        "https://raw.githubusercontent.com/omnideconv/immunedeconv/master/inst/extdata/LM22.txt",
        "https://raw.githubusercontent.com/zomithex/CIBERSORT/master/LM22.txt",
    ],
    "MCPcounter_genes.txt": [
        "https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt",
    ],
    "OmniPath_LR.tsv": [
        "https://omnipathdb.org/interactions?datasets=ligrecextra,cellphonedb,talklr,ramilowski2015&organisms=9606&format=tsv&fields=sources,curation_effort",
    ],
    "OmniPath_DoRothEA.tsv": [
        "https://omnipathdb.org/interactions?datasets=dorothea&dorothea_levels=A,B,C&organisms=9606&format=tsv&fields=sources,dorothea_level,curation_effort",
    ],
}
for fname, candidates in urls.items():
    out = os.path.join(REF_DIR, fname)
    if os.path.exists(out) and os.path.getsize(out) > 500:
        print(f"SKIP {fname}")
        continue
    for u in candidates:
        try:
            r = requests.get(u, timeout=30)
            if r.status_code == 200 and len(r.text) > 500:
                with open(out, "w", encoding="utf-8") as f:
                    f.write(r.text)
                print(f"OK {fname} from {u} ({len(r.text)} chars)")
                break
            else:
                print(f"  {fname} {u}: HTTP {r.status_code}, len={len(r.text)}")
        except Exception as e:
            print(f"  {fname} {u}: ERR {e}")

# 3. Full filelist for GSE152805 and GSE200815
for gse, url in [
    ("GSE152805", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152805/suppl/filelist.txt"),
    ("GSE200815", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200815/suppl/filelist.txt"),
]:
    r = requests.get(url, timeout=20)
    with open(os.path.join(REF_DIR, f"{gse}_filelist.txt"), "w", encoding="utf-8") as f:
        f.write(r.text)
    print(f"Saved {gse}_filelist.txt ({len(r.text.splitlines())} lines)")

# 4. Probe GWAS Catalog FTP & V2 API & eQTL Catalogue FTP
for name, url in [
    ("GWAS_FTP", "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"),
    ("GWAS_V2_RA", "https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_id=EFO_0000685&size=5"),
    ("eQTL_Cat_datasets", "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv"),
    ("FinnGen_R11_check", "https://storage.googleapis.com/finngen-public-data-r11/summary_stats/release/manifest.tsv"),
]:
    try:
        r = requests.get(url, timeout=20)
        print(f"{name}: HTTP {r.status_code}, len={len(r.text)}, head={r.text[:200]!r}")
    except Exception as e:
        print(f"{name}: ERR {e}")
