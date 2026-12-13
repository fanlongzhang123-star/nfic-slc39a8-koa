import os
import requests

SC_DIR = r"d:\Antigravity-------01\ra_koa_study\data\scrna"
os.makedirs(SC_DIR, exist_ok=True)

def gsm_url(gsm, fname):
    prefix = gsm[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{fname}"

samples = [
    ("GSE152805_SY_113", "GSM4626763", ["barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz"],
     ["GSM4626763_SY_113.barcodes.tsv.gz", "GSM4626763_SY_113.genes.tsv.gz", "GSM4626763_SY_113.matrix.mtx.gz"]),
    ("GSE152805_SY_116", "GSM4626764", ["barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz"],
     ["GSM4626764_SY_116.barcodes.tsv.gz", "GSM4626764_SY_116.genes.tsv.gz", "GSM4626764_SY_116.matrix.mtx.gz"]),
    ("GSE152805_SY_118", "GSM4626765", ["barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz"],
     ["GSM4626765_SY_118.barcodes.tsv.gz", "GSM4626765_SY_118.genes.tsv.gz", "GSM4626765_SY_118.matrix.mtx.gz"]),
    ("GSE152805_OA_oLT_113", "GSM4626766", ["barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz"],
     ["GSM4626766_OA_oLT_113.barcodes.tsv.gz", "GSM4626766_OA_oLT_113.genes.tsv.gz", "GSM4626766_OA_oLT_113.matrix.mtx.gz"]),
    ("GSE152805_OA_MT_113", "GSM4626769", ["barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz"],
     ["GSM4626769_OA_MT_113.barcodes.tsv.gz", "GSM4626769_OA_MT_113.genes.tsv.gz", "GSM4626769_OA_MT_113.matrix.mtx.gz"]),
    ("GSE200815_RA856", "GSM6044092", ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"],
     ["GSM6044092_RA856_barcodes.tsv.gz", "GSM6044092_RA856_features.tsv.gz", "GSM6044092_RA856_matrix.mtx.gz"]),
    ("GSE200815_RA884", "GSM6044093", ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"],
     ["GSM6044093_RA884_barcodes.tsv.gz", "GSM6044093_RA884_features.tsv.gz", "GSM6044093_RA884_matrix.mtx.gz"]),
]

for folder, gsm, local_names, remote_names in samples:
    sdir = os.path.join(SC_DIR, folder)
    os.makedirs(sdir, exist_ok=True)
    for lfn, rfn in zip(local_names, remote_names):
        out = os.path.join(sdir, lfn)
        if os.path.exists(out) and os.path.getsize(out) > 1000:
            print(f"SKIP {folder}/{lfn}")
            continue
        url = gsm_url(gsm, rfn)
        print(f"Downloading {folder}/{lfn} ...")
        r = requests.get(url, stream=True, timeout=180)
        r.raise_for_status()
        with open(out, "wb") as f:
            for ch in r.iter_content(chunk_size=1024*512):
                f.write(ch)
        print(f"  OK: {os.path.getsize(out)} bytes")
