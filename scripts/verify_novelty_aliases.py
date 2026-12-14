import time
import requests

pmids = [
    "42634547", "36669387", "36420648", "35006449", "26832188",
    "41007174", "40240578", "40214437", "41861669", "40527822",
    "32637608", "43100796", "41887707", "42573199", "41632256"
]
r = requests.get(
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
    params={"db": "pubmed", "id": ",".join(pmids), "retmode": "json"},
    timeout=15,
).json()["result"]
print("=== Specific PMIDs Inspection ===")
for pid in pmids:
    if pid in r:
        dt = r[pid].get("pubdate", "")[:4]
        ti = r[pid].get("title", "")
        print(f"  PMID {pid} ({dt}): {ti}")

aliases = [
    ("CEBPB_alias_RA", '("CEBPB"[TIAB] OR "C/EBPbeta"[TIAB] OR "C/EBP beta"[TIAB] OR "C/EBP-beta"[TIAB]) AND "rheumatoid arthritis"[TIAB]'),
    ("CEBPB_alias_OA", '("CEBPB"[TIAB] OR "C/EBPbeta"[TIAB] OR "C/EBP beta"[TIAB] OR "C/EBP-beta"[TIAB]) AND "osteoarthritis"[TIAB]'),
    ("CEBPB_alias_RA_OA", '("CEBPB"[TIAB] OR "C/EBPbeta"[TIAB] OR "C/EBP beta"[TIAB] OR "C/EBP-beta"[TIAB]) AND "rheumatoid arthritis"[TIAB] AND "osteoarthritis"[TIAB]'),
    ("SPP1_OPN_RA_OA", '("SPP1"[TIAB] OR "osteopontin"[TIAB]) AND "rheumatoid arthritis"[TIAB] AND "osteoarthritis"[TIAB]'),
    ("SELL_CD62L_RA_OA", '("SELL"[TIAB] OR "L-selectin"[TIAB] OR "CD62L"[TIAB]) AND "rheumatoid arthritis"[TIAB] AND "osteoarthritis"[TIAB]'),
    ("SLC39A8_ZIP8_RA_OA", '("SLC39A8"[TIAB] OR "ZIP8"[TIAB]) AND "rheumatoid arthritis"[TIAB] AND "osteoarthritis"[TIAB]'),
    ("NFIC_alias_RA_OA", '("NFIC"[TIAB] OR "nuclear factor I C"[TIAB] OR "CTF-1"[TIAB]) AND ("rheumatoid arthritis"[TIAB] OR "osteoarthritis"[TIAB])'),
    ("SPCS3_alias", '("SPCS3"[TIAB] OR "signal peptidase complex subunit 3"[TIAB]) AND ("rheumatoid arthritis"[TIAB] OR "osteoarthritis"[TIAB])'),
    ("FANCI_alias", '("FANCI"[TIAB]) AND ("rheumatoid arthritis"[TIAB] OR "osteoarthritis"[TIAB])'),
    ("PRDM14_alias", '("PRDM14"[TIAB]) AND ("rheumatoid arthritis"[TIAB] OR "osteoarthritis"[TIAB])'),
    ("GGH_OA", '("GGH"[TIAB] OR "gamma-glutamyl hydrolase"[TIAB]) AND "osteoarthritis"[TIAB]'),
    ("PTPRS_alias_OA", '("PTPRS"[TIAB] OR "RPTPsigma"[TIAB] OR "RPTP-sigma"[TIAB]) AND "osteoarthritis"[TIAB]'),
    ("PTPRS_alias_RA", '("PTPRS"[TIAB] OR "RPTPsigma"[TIAB] OR "RPTP-sigma"[TIAB]) AND "rheumatoid arthritis"[TIAB]'),
    ("S100A9_TLR4_RA_OA", '("S100A9"[TIAB] OR "calprotectin"[TIAB]) AND ("TLR4"[TIAB]) AND ("rheumatoid arthritis"[TIAB]) AND ("osteoarthritis"[TIAB])'),
    ("NFIC_immune", '("NFIC"[TIAB]) AND ("macrophage"[TIAB] OR "immune infiltration"[TIAB] OR "synovitis"[TIAB])'),
]
print("\n=== Alias & Specificity Checks (PubMed TIAB) ===")
for lbl, q in aliases:
    res = requests.get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": q, "retmode": "json"},
        timeout=15,
    ).json()["esearchresult"]
    print(f"  {lbl:22s}: {res['count']:>3s} hits (ids={res.get('idlist', [])[:5]})")
    time.sleep(0.35)
