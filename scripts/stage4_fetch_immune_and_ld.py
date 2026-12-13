import os
import re
import json
import time
import requests
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from tabix_http import download_small_file, TabixIndex, read_header_http, query_tabix_http

GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"
LOCI_DIR = os.path.join(GWAS_DIR, "loci")
LD_DIR = os.path.join(GWAS_DIR, "ld")
os.makedirs(LD_DIR, exist_ok=True)

gene_meta = json.load(open(os.path.join(GWAS_DIR, "candidate_genes_grch38.json")))

ra_url = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz"
koa_url = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566800/harmonised/GCST90566800.h.tsv.gz"
ra_tbi = TabixIndex(os.path.join(GWAS_DIR, "RA_GCST90132223.tbi"))
koa_tbi = TabixIndex(os.path.join(GWAS_DIR, "KOA_GCST90566800.tbi"))
ra_hdr = read_header_http(ra_url).split("\t")
koa_hdr = read_header_http(koa_url).split("\t")

# 1. Sakaue 2021 Immune Cell GWAS (both Tabix full-sumstats + V2 Lead SNPs so Step 1 & Step 2 share exact cohort/units)
imm_tbi_traits = {
    "ImmMono": "GCST90018967",
    "ImmLymph": "GCST90018962",
    "ImmNeut": "GCST90018968",
}
top_genes = ["TLR4", "CEBPB", "SLC39A8", "NFIC", "NFIX", "SPP1", "S100A8", "S100A9", "PTPRS", "BATF", "CSF1", "SELL", "TFRC", "HPS5", "CD14"]

print("=== 1. Preparing Sakaue 2021 Immune GWAS (.tbi) for Step 1 & Step 2 Mediation MR ===", flush=True)
for iname, acc in imm_tbi_traits.items():
    dir_u = f"http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/{acc}/harmonised/"
    r_dir = requests.get(dir_u, timeout=20)
    m_fn = re.search(r'href="([^"]+\.h\.tsv\.gz)"', r_dir.text)
    if not m_fn:
        print(f"  Could not find .h.tsv.gz for {acc}")
        continue
    url = dir_u + m_fn.group(1)
    tbi_p = os.path.join(GWAS_DIR, f"{iname}_{acc}.tbi")
    download_small_file(url + ".tbi", tbi_p)
    itbi = TabixIndex(tbi_p)
    ihdr = read_header_http(url).split("\t")
    print(f"  Ready {iname} ({acc}, {len(ihdr)} cols)", flush=True)

    # Step 1 loci: +/-150kb around top candidate genes
    def fetch_imm_loc(sym):
        out = os.path.join(LOCI_DIR, f"{sym}_{iname}.tsv.gz")
        if os.path.exists(out) and os.path.getsize(out) > 40:
            return f"SKIP {sym}"
        info = gene_meta[sym]
        ch = str(info["seq_region_name"])
        tss = info["start"] if info["strand"] == 1 else info["end"]
        rows = query_tabix_http(url, itbi, ihdr, ch, max(1, tss - 150000), tss + 150000)
        pd.DataFrame(rows, columns=ihdr).to_csv(out, sep="\t", index=False, compression="gzip")
        return f"OK {sym}_{iname} ({len(rows)})"

    with ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(fetch_imm_loc, top_genes):
            print("   ", res, flush=True)

    # Step 2 IVs: Fetch V2 genome-wide significant lead SNPs for Sakaue immune trait + match in Sakaue/KOA/RA
    out_ivs = os.path.join(GWAS_DIR, f"imm_{iname}_matched.tsv.gz")
    if os.path.exists(out_ivs) and os.path.getsize(out_ivs) > 200:
        print(f"  SKIP {iname} Step 2 IVs", flush=True)
        continue
    assocs = []
    for page in range(5):
        ok_page = False
        for att in range(4):
            try:
                r = requests.get(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id={acc}&size=50&page={page}", timeout=25)
                if r.status_code == 200:
                    d = r.json()
                    items = d.get("_embedded", {}).get("associations", [])
                    assocs.extend(items)
                    ok_page = True
                    if not items or page + 1 >= d.get("page", {}).get("totalPages", 1):
                        page = 99
                    break
            except Exception:
                time.sleep(1.0)
        if page == 99 or not ok_page:
            break
    pts = []
    for a in assocs:
        if float(a.get("p_value", 1.0)) < 5e-8 and a.get("locations"):
            loc = a["locations"][0]
            if ":" in loc:
                ch, pos = loc.split(":")
                if ch not in [str(x) for x in range(1, 23)]:
                    continue
                pts.append({"chr": ch, "pos": int(pos), "p_v2": float(a["p_value"])})
    if pts:
        pts_df = pd.DataFrame(pts).sort_values("p_v2")
        kept = []
        for _, r0 in pts_df.iterrows():
            if not any((str(k["chr"]) == str(r0["chr"]) and abs(int(k["pos"]) - int(r0["pos"])) < 5000000) for k in kept):
                kept.append(r0)
        kept_df = pd.DataFrame(kept).head(80)
        print(f"  {iname} Step 2 IVs: {len(assocs)} V2 -> {len(kept_df)} clumped autosome IVs, querying Imm/KOA/RA ...", flush=True)

        def match_iv(row_dict):
            ch, pos = str(row_dict["chr"]), int(row_dict["pos"])
            i_rows = query_tabix_http(url, itbi, ihdr, ch, pos - 5, pos + 5)
            r_rows = query_tabix_http(ra_url, ra_tbi, ra_hdr, ch, pos - 5, pos + 5)
            k_rows = query_tabix_http(koa_url, koa_tbi, koa_hdr, ch, pos - 5, pos + 5)
            idf = pd.DataFrame(i_rows, columns=ihdr)
            rdf = pd.DataFrame(r_rows, columns=ra_hdr)
            kdf = pd.DataFrame(k_rows, columns=koa_hdr)
            ie = idf[idf["base_pair_location"].astype(str) == str(pos)] if not idf.empty else idf
            re_df = rdf[rdf["base_pair_location"].astype(str) == str(pos)] if not rdf.empty else rdf
            ke_df = kdf[kdf["base_pair_location"].astype(str) == str(pos)] if not kdf.empty else kdf
            if ie.empty:
                return None
            i0 = ie.iloc[0]
            out = {
                "chr": ch, "pos": pos, "rsid": i0.get("rsid", i0.get("variant_id", "")),
                "imm_ea": i0["effect_allele"], "imm_oa": i0["other_allele"],
                "imm_beta": i0["beta"], "imm_se": i0["standard_error"], "imm_p": i0["p_value"],
                "imm_eaf": i0.get("effect_allele_frequency"),
            }
            if not re_df.empty:
                r0 = re_df.iloc[0]
                out.update({"ra_ea": r0["effect_allele"], "ra_oa": r0["other_allele"], "ra_beta": r0["beta"], "ra_se": r0["standard_error"], "ra_p": r0["p_value"], "ra_eaf": r0["effect_allele_frequency"]})
            if not ke_df.empty:
                k0 = ke_df.iloc[0]
                out.update({"koa_ea": k0["effect_allele"], "koa_oa": k0["other_allele"], "koa_or": k0["odds_ratio"], "koa_ci_l": k0["ci_lower"], "koa_ci_u": k0["ci_upper"], "koa_p": k0["p_value"], "koa_eaf": k0["effect_allele_frequency"]})
            return out

        matched = []
        with ThreadPoolExecutor(max_workers=6) as ex:
            for res in ex.map(match_iv, kept_df.to_dict("records")):
                if res is not None:
                    matched.append(res)
        pd.DataFrame(matched).to_csv(out_ivs, sep="\t", index=False, compression="gzip")
        print(f"    Saved {out_ivs} ({len(matched)} matched IVs)", flush=True)

# 2. Fetch 1000G EUR LD matrices from Ensembl REST for HEIDI on top SMR/Coloc loci
print("\n=== 2. Fetching 1000G EUR LD via Ensembl REST for HEIDI ===", flush=True)
smr_df = pd.read_csv(r"d:\Antigravity-------01\ra_koa_study\results\stage4\stage4_smr_coloc_all.csv")
top_smr = smr_df[(smr_df["Top_eQTL_F"] > 10) & ((smr_df["SMR_P"] < 0.08) | (smr_df["PP.H4"] > 0.5))].drop_duplicates(subset=["Top_eQTL_SNP"])
for _, row in top_smr.iterrows():
    rs = str(row["Top_eQTL_SNP"])
    out_ld = os.path.join(LD_DIR, f"{rs}_EUR_ld.json")
    if os.path.exists(out_ld):
        continue
    try:
        r_ld = requests.get(f"https://rest.ensembl.org/ld/human/{rs}/1000GENOMES:phase_3:EUR?window_size=150;r2=0.05",
                            headers={"Accept": "application/json"}, timeout=20)
        if r_ld.status_code == 200:
            open(out_ld, "w").write(r_ld.text)
            print(f"  LD {rs} ({row['Gene']}): {len(r_ld.json())} pairs", flush=True)
        time.sleep(0.2)
    except Exception as e:
        print(f"  LD {rs} err: {e}", flush=True)

print("\nIMMUNE MEDIATION & LD FETCH COMPLETE!", flush=True)
