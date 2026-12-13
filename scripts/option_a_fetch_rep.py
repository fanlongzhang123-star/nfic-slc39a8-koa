import os
import re
import json
import requests
import pandas as pd
from tabix_http import download_small_file, TabixIndex, read_header_http, query_tabix_http

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
OPT_A_DIR = r"d:\Antigravity-------01\ra_koa_study\results\option_a"
gene_meta = json.load(open(os.path.join(GWAS_DIR, "candidate_genes_grch38.json")))

rep_sources = [
    ("OA_MVP_GCST90476383", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476383/harmonised/"),
    ("OA_Eur_GCST90134290", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90134001-GCST90135000/GCST90134290/harmonised/"),
    ("eQTL_Fibroblast_QTD000216", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000216/"),
    ("eQTL_MacroNaive_QTD000001", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000001/QTD000001/"),
]

for label, dir_u in rep_sources:
    r = requests.get(dir_u, timeout=20)
    m_fn = re.search(r'href="([^"]+\.(?:h|all)\.tsv\.gz)"', r.text)
    if not m_fn:
        print(f"SKIP {label} (no file)")
        continue
    url = dir_u + m_fn.group(1)
    tbi_p = os.path.join(GWAS_DIR, f"{label}.tbi")
    print(f"Preparing {label} ...", flush=True)
    download_small_file(url + ".tbi", tbi_p)
    tbi = TabixIndex(tbi_p)
    hdr = read_header_http(url).split("\t")
    for sym in ["NFIC", "SLC39A8", "PRDM14"]:
        out_f = os.path.join(OPT_A_DIR, f"{sym}_{label}.tsv.gz")
        if os.path.exists(out_f) and os.path.getsize(out_f) > 30:
            continue
        info = gene_meta[sym]
        ch = str(info["seq_region_name"])
        tss = info["start"] if info["strand"] == 1 else info["end"]
        rows = query_tabix_http(url, tbi, hdr, ch, max(1, tss - 150000), tss + 150000)
        df_loc = pd.DataFrame(rows, columns=hdr)
        if "gene_id" in df_loc.columns and not df_loc.empty:
            df_loc = df_loc[df_loc["gene_id"] == info["id"]]
        df_loc.to_csv(out_f, sep="\t", index=False, compression="gzip")
        print(f"  OK {sym}_{label} ({len(df_loc)} rows)", flush=True)
print("Done!", flush=True)
