import os
import json
import requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
from tabix_http import download_small_file, TabixIndex, read_header_http, query_tabix_http

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
os.makedirs(LOCI_DIR, exist_ok=True)

gene_meta = json.load(open(os.path.join(GWAS_DIR, "candidate_genes_grch38.json")))
ra_assocs = json.load(open(os.path.join(GWAS_DIR, "RA_GCST90132223_v2_assocs.json")))

# 1. Quick lookup of 5 key Orru 2020 immune cell GWAS studies (no giant pagination)
orru_path = os.path.join(GWAS_DIR, "orru_selected_studies.json")
if not os.path.exists(orru_path):
    print("=== 1. Finding Key Immune Cell Trait GWAS (Orru 2020) ===", flush=True)
    selected_imm = []
    for kw in ["CD14+ monocyte", "HLA DR on monocyte", "B cell", "CD4+ T cell", "Natural Killer"]:
        r = requests.get(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies?disease_trait={requests.utils.quote(kw)}&full_pvalue_set=true&size=15", timeout=20)
        if r.status_code == 200:
            for s in r.json().get("_embedded", {}).get("studies", []):
                if str(s.get("pubmed_id")) == "32929287":
                    selected_imm.append({"accession_id": s["accession_id"], "trait": s["disease_trait"], "kw": kw})
    json.dump(selected_imm, open(orru_path, "w"), indent=2)
    print(f"  Found {len(selected_imm)} matching Orru immune GWAS studies", flush=True)
    for x in selected_imm[:10]:
        print("   ", x, flush=True)

# 2. Fetch RA lead SNP locations in RA & KOA GWAS via local .tbi (already downloaded!)
urls = {
    "RA": "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz",
    "KOA": "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/harmonised/GCST90566800.h.tsv.gz",
}
tbis = {
    "RA": TabixIndex(os.path.join(GWAS_DIR, "RA_GCST90132223.tbi")),
    "KOA": TabixIndex(os.path.join(GWAS_DIR, "KOA_GCST90566800.tbi")),
}
headers = {k: read_header_http(u).split("\t") for k, u in urls.items()}
print(f"\n=== 2. Querying {len(ra_assocs)} RA Lead SNPs in RA & KOA GWAS ===", flush=True)

ra_snps_out = os.path.join(GWAS_DIR, "ra_to_koa_snps.tsv.gz")
if not os.path.exists(ra_snps_out):
    # Extract unique chr:pos for P < 5e-8
    loci_pts = []
    for a in ra_assocs:
        if float(a.get("p_value", 1.0)) < 5e-8 and a.get("locations"):
            loc = a["locations"][0]
            if ":" in loc:
                ch, pos = loc.split(":")
                loci_pts.append((ch, int(pos), a))
    print(f"  Genome-wide sig (P < 5e-8) RA lead loci with coords: {len(loci_pts)}", flush=True)

    def fetch_point(item):
        ch, pos, a = item
        ra_rows = query_tabix_http(urls["RA"], tbis["RA"], headers["RA"], ch, pos - 20, pos + 20)
        koa_rows = query_tabix_http(urls["KOA"], tbis["KOA"], headers["KOA"], ch, pos - 20, pos + 20)
        ra_df = pd.DataFrame(ra_rows, columns=headers["RA"])
        koa_df = pd.DataFrame(koa_rows, columns=headers["KOA"])
        ra_exact = ra_df[ra_df["base_pair_location"].astype(str) == str(pos)] if not ra_df.empty else ra_df
        koa_exact = koa_df[koa_df["base_pair_location"].astype(str) == str(pos)] if not koa_df.empty else koa_df
        if ra_exact.empty or koa_exact.empty:
            return None
        r0 = ra_exact.iloc[0].to_dict()
        k0 = koa_exact.iloc[0].to_dict()
        return {
            "chr": ch, "pos": pos,
            "rsid": r0.get("variant_id", ""),
            "ra_ea": r0.get("effect_allele"), "ra_oa": r0.get("other_allele"),
            "ra_beta": r0.get("beta"), "ra_se": r0.get("standard_error"), "ra_p": r0.get("p_value"),
            "ra_eaf": r0.get("effect_allele_frequency"),
            "koa_ea": k0.get("effect_allele"), "koa_oa": k0.get("other_allele"),
            "koa_or": k0.get("odds_ratio"), "koa_ci_l": k0.get("ci_lower"), "koa_ci_u": k0.get("ci_upper"),
            "koa_se": k0.get("standard_error"), "koa_p": k0.get("p_value"),
            "koa_eaf": k0.get("effect_allele_frequency"),
            "mapped_genes": ";".join(a.get("mapped_genes", [])),
        }

    matched = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(fetch_point, loci_pts):
            if res is not None:
                matched.append(res)
    pd.DataFrame(matched).to_csv(ra_snps_out, sep="\t", index=False, compression="gzip")
    print(f"  Matched {len(matched)} genome-wide sig RA SNPs in KOA GWAS!", flush=True)

# 3. Query +/-150kb RA & KOA GWAS windows around 25 priority candidate genes
priority_genes = [
    "S100A9", "S100A8", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "TCF7L2",
    "NFIC", "NFIX", "PTPRS", "ZFHX3", "NOL3", "HSPB6", "HPS5", "FANCI",
    "BATF", "STAT2", "CEBPB", "KLF4", "TLR4", "CD14", "SPP1", "CD44", "ITGB1", "MMP1"
]
print("\n=== 3. Fetching +/-150kb RA & KOA GWAS Windows for 26 Candidate Loci ===", flush=True)
def fetch_gwas_win(sym):
    if sym not in gene_meta:
        return f"SKIP {sym}"
    info = gene_meta[sym]
    ch = str(info["seq_region_name"])
    tss = info["start"] if info["strand"] == 1 else info["end"]
    ws, we = max(1, tss - 150000), tss + 150000
    for nm in ["RA", "KOA"]:
        out = os.path.join(LOCI_DIR, f"{sym}_{nm}.tsv.gz")
        if os.path.exists(out) and os.path.getsize(out) > 40:
            continue
        rows = query_tabix_http(urls[nm], tbis[nm], headers[nm], ch, ws, we)
        pd.DataFrame(rows, columns=headers[nm]).to_csv(out, sep="\t", index=False, compression="gzip")
    return f"OK {sym}"

with ThreadPoolExecutor(max_workers=4) as ex:
    for res in ex.map(fetch_gwas_win, priority_genes):
        print(" ", res, flush=True)

# 4. Also fetch full cis-eQTL windows (+/-150kb) from Blood (QTD000356), Mono (QTD000021), MacroIFNg (QTD000006)
eqtl_sources = {
    "Blood": ("http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000356/QTD000356.all.tsv.gz", "eQTL_Blood_QTD000356.tbi"),
    "Mono": ("http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000002/QTD000021/QTD000021.all.tsv.gz", "eQTL_Mono_QTD000021.tbi"),
    "MacroIFNg": ("http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000001/QTD000006/QTD000006.all.tsv.gz", "eQTL_MacroIFNg_QTD000006.tbi"),
}
print("\n=== 4. Downloading eQTL Tabix Indices & Querying Candidate Loci ===", flush=True)
for ename, (eurl, tbi_fn) in eqtl_sources.items():
    tbi_p = os.path.join(GWAS_DIR, tbi_fn)
    print(f"  Preparing {ename} .tbi ...", flush=True)
    download_small_file(eurl + ".tbi", tbi_p)
    etbi = TabixIndex(tbi_p)
    ehdr = read_header_http(eurl).split("\t")
    print(f"  Ready {ename} ({len(ehdr)} cols), querying 26 loci ...", flush=True)

    def fetch_eq_win(sym):
        if sym not in gene_meta:
            return f"SKIP {sym}"
        info = gene_meta[sym]
        ch = str(info["seq_region_name"])
        tss = info["start"] if info["strand"] == 1 else info["end"]
        ws, we = max(1, tss - 150000), tss + 150000
        ens_id = info["id"]
        out = os.path.join(LOCI_DIR, f"{sym}_{ename}.tsv.gz")
        if os.path.exists(out) and os.path.getsize(out) > 40:
            return f"SKIP {sym}"
        rows = query_tabix_http(eurl, etbi, ehdr, ch, ws, we)
        df_loc = pd.DataFrame(rows, columns=ehdr)
        if "gene_id" in df_loc.columns and not df_loc.empty:
            df_loc = df_loc[df_loc["gene_id"] == ens_id]
        df_loc.to_csv(out, sep="\t", index=False, compression="gzip")
        return f"OK {sym}_{ename} ({len(df_loc)} rows)"

    with ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(fetch_eq_win, priority_genes):
            print("   ", res, flush=True)

print("\nSTAGE 4 DATA FETCH COMPLETE!", flush=True)
