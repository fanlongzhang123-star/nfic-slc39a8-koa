import os
import re
import json
import time
import requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from tabix_http import download_small_file, TabixIndex, read_header_http, query_tabix_http

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
OPT_A_DIR = r"d:\Antigravity-------01\ra_koa_study\results\option_a"
os.makedirs(OPT_A_DIR, exist_ok=True)

gene_meta = json.load(open(os.path.join(GWAS_DIR, "candidate_genes_grch38.json")))

# 1. Fetch KOA (GCST90566800) lead SNPs from V2 API for Reverse MR: KOA -> RA
print("=== 1. Fetching KOA (GCST90566800) Lead SNPs for Reverse MR (KOA -> RA) ===", flush=True)
koa_rev_out = os.path.join(OPT_A_DIR, "koa_to_ra_snps.tsv.gz")
if not os.path.exists(koa_rev_out):
    koa_assocs = []
    for page in range(6):
        r = requests.get(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id=GCST90566800&size=50&page={page}", timeout=25)
        if r.status_code != 200:
            break
        d = r.json()
        items = d.get("_embedded", {}).get("associations", [])
        if not items:
            break
        koa_assocs.extend(items)
        if page + 1 >= d.get("page", {}).get("totalPages", 1):
            break
    print(f"  Fetched {len(koa_assocs)} V2 KOA associations", flush=True)
    pts = []
    for a in koa_assocs:
        if float(a.get("p_value", 1.0)) < 5e-8 and a.get("locations"):
            loc = a["locations"][0]
            if ":" in loc:
                ch, pos = loc.split(":")
                if ch in [str(x) for x in range(1, 23)]:
                    pts.append((ch, int(pos), ";".join(a.get("mapped_genes", []))))
    # Clump 10Mb before querying
    ra_url = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz"
    koa_url = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/harmonised/GCST90566800.h.tsv.gz"
    ra_tbi = TabixIndex(os.path.join(GWAS_DIR, "RA_GCST90132223.tbi"))
    koa_tbi = TabixIndex(os.path.join(GWAS_DIR, "KOA_GCST90566800.tbi"))
    ra_hdr = read_header_http(ra_url).split("\t")
    koa_hdr = read_header_http(koa_url).split("\t")

    def match_koa_pt(item):
        ch, pos, mg = item
        kr = query_tabix_http(koa_url, koa_tbi, koa_hdr, ch, pos - 5, pos + 5)
        rr = query_tabix_http(ra_url, ra_tbi, ra_hdr, ch, pos - 5, pos + 5)
        kdf = pd.DataFrame(kr, columns=koa_hdr)
        rdf = pd.DataFrame(rr, columns=ra_hdr)
        ke = kdf[kdf["base_pair_location"].astype(str) == str(pos)] if not kdf.empty else kdf
        re_df = rdf[rdf["base_pair_location"].astype(str) == str(pos)] if not rdf.empty else rdf
        if ke.empty or re_df.empty:
            return None
        k0, r0 = ke.iloc[0], re_df.iloc[0]
        return {
            "chr": ch, "pos": pos, "rsid": r0.get("variant_id", k0.get("rsid", "")),
            "koa_ea": k0["effect_allele"], "koa_oa": k0["other_allele"],
            "koa_or": k0["odds_ratio"], "koa_ci_l": k0["ci_lower"], "koa_ci_u": k0["ci_upper"],
            "koa_p": k0["p_value"], "koa_eaf": k0["effect_allele_frequency"],
            "ra_ea": r0["effect_allele"], "ra_oa": r0["other_allele"],
            "ra_beta": r0["beta"], "ra_se": r0["standard_error"], "ra_p": r0["p_value"], "ra_eaf": r0["effect_allele_frequency"],
            "mapped_genes": mg,
        }

    matched = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(match_koa_pt, pts):
            if res is not None:
                matched.append(res)
    pd.DataFrame(matched).to_csv(koa_rev_out, sep="\t", index=False, compression="gzip")
    print(f"  Matched {len(matched)} KOA lead SNPs in RA GWAS!", flush=True)

# 2. Check Independent Replication GWAS (GCST90566811 multi-ancestry KOA, GCST007090 Tachmazidou KOA, GCST90132222 multi-ancestry RA, GCST90013534 Ha RA)
print("\n=== 2. Checking Independent Replication GWAS Tabix Files ===", flush=True)
rep_candidates = [
    ("KOA_Boer2025_Multi", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566811/harmonised/"),
    ("KOA_Tachmazidou2019", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007090/harmonised/"),
    ("RA_Ishigaki_Multi", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132222/harmonised/"),
    ("RA_Ha2021", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90013001-GCST90014000/GCST90013534/harmonised/"),
]
for label, dir_u in rep_candidates:
    r = requests.get(dir_u, timeout=20)
    has_tbi = ".tbi" in r.text if r.status_code == 200 else False
    m_fn = re.search(r'href="([^"]+\.h\.tsv\.gz)"', r.text) if r.status_code == 200 else None
    print(f"  {label}: HTTP {r.status_code}, tbi={has_tbi}, file={m_fn.group(1) if m_fn else None}", flush=True)
    if has_tbi and m_fn:
        url = dir_u + m_fn.group(1)
        tbi_p = os.path.join(GWAS_DIR, f"{label}.tbi")
        download_small_file(url + ".tbi", tbi_p)
        tbi = TabixIndex(tbi_p)
        hdr = read_header_http(url).split("\t")
        for sym in ["NFIC", "SLC39A8", "PRDM14"]:
            out_f = os.path.join(OPT_A_DIR, f"{sym}_{label}.tsv.gz")
            if os.path.exists(out_f):
                continue
            info = gene_meta[sym]
            ch = str(info["seq_region_name"])
            tss = info["start"] if info["strand"] == 1 else info["end"]
            rows = query_tabix_http(url, tbi, hdr, ch, max(1, tss - 150000), tss + 150000)
            pd.DataFrame(rows, columns=hdr).to_csv(out_f, sep="\t", index=False, compression="gzip")
            print(f"    Saved {sym}_{label} ({len(rows)} rows)", flush=True)

# 3. Fetch AlphaFold DB PDB & UniProt annotations for SLC39A8 (Q9C0K1) & NFIC (P08651)
print("\n=== 3. Fetching UniProt & AlphaFold 3D Structures for SLC39A8 & NFIC ===", flush=True)
for sym, acc in [("SLC39A8", "Q9C0K1"), ("NFIC", "P08651")]:
    u_json = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20).json()
    open(os.path.join(OPT_A_DIR, f"{sym}_{acc}_uniprot.json"), "w").write(json.dumps(u_json))
    af_meta = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=20).json()
    if af_meta:
        pdb_url = af_meta[0]["pdbUrl"]
        r_pdb = requests.get(pdb_url, timeout=30)
        pdb_path = os.path.join(OPT_A_DIR, f"{sym}_{acc}_AF.pdb")
        open(pdb_path, "wb").write(r_pdb.content)
        print(f"  {sym} ({acc}): UniProt + AlphaFold PDB saved ({len(r_pdb.content)} bytes)", flush=True)

print("\nOPTION A DATA FETCH COMPLETE!", flush=True)
