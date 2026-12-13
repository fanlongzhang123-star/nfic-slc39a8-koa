import os
import io
import time
import requests
import pandas as pd

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
os.makedirs(GWAS_DIR, exist_ok=True)


def download_with_resume(url, out_path, max_retries=15):
    for attempt in range(max_retries):
        existing = os.path.getsize(out_path) if os.path.exists(out_path) else 0
        headers = {"Range": f"bytes={existing}-"} if existing > 0 else {}
        try:
            with requests.get(url, headers=headers, stream=True, timeout=60) as r:
                if r.status_code == 416:  # Already complete
                    return True
                if r.status_code not in (200, 206):
                    print(f"  HTTP {r.status_code} for {url}")
                    return False
                mode = "ab" if (r.status_code == 206 and existing > 0) else "wb"
                total = r.headers.get("Content-Length")
                with open(out_path, mode) as f:
                    for chunk in r.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            f.write(chunk)
                return True
        except Exception as e:
            print(f"  Attempt {attempt+1} interrupted ({os.path.getsize(out_path) if os.path.exists(out_path) else 0} bytes): {e}")
            time.sleep(1.5)
    return False


# 1. Download eQTL Catalogue credible sets
r_tab = requests.get("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv", timeout=20)
eq_df = pd.read_csv(io.StringIO(r_tab.text), sep="\t")
eq_df = eq_df[eq_df["quant_method"] == "ge"]

targets = [
    ("QTD000001", "Alasoo_Macro_Naive"),
    ("QTD000006", "Alasoo_Macro_IFNg"),
    ("QTD000021", "BLUEPRINT_Monocyte"),
    ("QTD000031", "BLUEPRINT_Tcell"),
    ("QTD000216", "GTEx_Fibroblast"),
    ("QTD000356", "GTEx_WholeBlood"),
]
# Add Schmiedel DICE B-cell / Th1 / Th17 / Monocyte
for _, row in eq_df[eq_df["study_label"] == "Schmiedel_2018"].iterrows():
    sg = str(row["sample_group"])
    if sg in ["B-cell_naive", "Th1", "Th17", "monocyte_naive", "CD4_T-cell_naive", "CD8_T-cell_naive"]:
        targets.append((row["dataset_id"], f"DICE_{sg}"))

for did, label in targets:
    row = eq_df[eq_df["dataset_id"] == did]
    if row.empty:
        continue
    cs_ftp = row["ftp_cs_path"].values[0]
    if pd.isna(cs_ftp):
        continue
    cs_http = cs_ftp.replace("ftp://ftp.ebi.ac.uk", "http://ftp.ebi.ac.uk")
    out = os.path.join(GWAS_DIR, f"{did}_{label}_cs.tsv.gz")
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        print(f"SKIP {label}")
        continue
    print(f"Downloading {label} ({did}) ...")
    ok = download_with_resume(cs_http, out)
    print(f"  {'OK' if ok else 'FAIL'}: {os.path.getsize(out) if os.path.exists(out) else 0} bytes")

# 2. Check GCST90566800.h.tsv.gz & GCST90132223.h.tsv.gz sizes and start downloading
gwas_files = [
    ("RA_GCST90132223.h.tsv.gz", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz"),
    ("KOA_GCST90566800.h.tsv.gz", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/harmonised/GCST90566800.h.tsv.gz"),
]
for fn, u in gwas_files:
    h = requests.head(u, timeout=15)
    print(f"\n{fn} size: {h.headers.get('Content-Length')} bytes")
    out = os.path.join(GWAS_DIR, fn)
    if os.path.exists(out) and str(os.path.getsize(out)) == str(h.headers.get("Content-Length")):
        print(f"SKIP {fn} (complete)")
        continue
    print(f"Downloading {fn} with range resume ...")
    ok = download_with_resume(u, out, max_retries=30)
    print(f"  {'OK' if ok else 'FAIL'}: {os.path.getsize(out)} bytes")
