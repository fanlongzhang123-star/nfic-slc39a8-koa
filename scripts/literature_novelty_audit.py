import os
import time
import requests
import pandas as pd

OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage5"
rank_df = pd.read_csv(os.path.join(OUT_DIR, "stage5_composite_priority_ranking.csv"))
candidates = rank_df.head(25)["Gene"].tolist()
# Also ensure PRDM14, BATF, STAT2, CSF1, SELL, SPP1, CEBPB, NFIC, NFIX, SLC39A8, S100A9, S100A8, TLR4, PTPRS, TCF7L1, TCF7L2, SPCS3, HPS5, FANCI, GGH, HSPB6, NOL3 are included
extra = ["BATF", "STAT2", "CSF1", "GGH", "SPCS3", "HPS5", "KLHL29", "NOL3", "HSPB6", "TCF7L1", "EVI2A", "CYTIP"]
for g in extra:
    if g not in candidates:
        candidates.append(g)

def pubmed_count(query):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    for att in range(3):
        try:
            r = requests.get(url, params={"db": "pubmed", "term": query, "retmode": "json", "retmax": 5}, timeout=15)
            if r.status_code == 200:
                res = r.json().get("esearchresult", {})
                return int(res.get("count", 0)), res.get("idlist", [])
        except Exception:
            time.sleep(0.5)
    return -1, []

def europepmc_count(query):
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    for att in range(4):
        try:
            r = requests.get(url, params={"query": query, "format": "json", "pageSize": 3, "resultType": "lite"}, timeout=20)
            if r.status_code == 200:
                d = r.json()
                titles = [x.get("title", "") for x in d.get("resultList", {}).get("result", [])]
                return int(d.get("hitCount", 0)), titles
        except Exception:
            pass
        time.sleep(0.8 * (att + 1))
    return None, []

rows = []
print(f"Auditing {len(candidates)} candidate regulators on PubMed & EuropePMC...", flush=True)
for g in candidates:
    # Include canonical alias ZIP8 for SLC39A8
    g_term = '("SLC39A8"[Title/Abstract] OR "ZIP8"[Title/Abstract])' if g == "SLC39A8" else f'"{g}"[Title/Abstract]'
    epmc_term = '("SLC39A8" OR "ZIP8")' if g == "SLC39A8" else f'"{g}"'
    q_ra = f'{g_term} AND ("rheumatoid arthritis"[Title/Abstract])'
    q_oa = f'{g_term} AND ("osteoarthritis"[Title/Abstract])'
    q_both = f'{g_term} AND ("rheumatoid arthritis"[Title/Abstract]) AND ("osteoarthritis"[Title/Abstract])'
    q_imm_oa = f'{g_term} AND ("osteoarthritis"[Title/Abstract]) AND ("immune infiltration"[Title/Abstract] OR "macrophage"[Title/Abstract])'

    c_ra, ids_ra = pubmed_count(q_ra)
    time.sleep(0.35)
    c_oa, ids_oa = pubmed_count(q_oa)
    time.sleep(0.35)
    c_both, ids_both = pubmed_count(q_both)
    time.sleep(0.35)
    c_imm_oa, _ = pubmed_count(q_imm_oa)
    time.sleep(0.35)

    # EuropePMC check for full-text mention of both RA & OA
    epmc_both, epmc_titles = europepmc_count(f'{epmc_term} AND "rheumatoid arthritis" AND "osteoarthritis"')
    time.sleep(0.35)

    rows.append({
        "Gene": g,
        "PubMed_RA_TIAB": c_ra if c_ra >= 0 else None,
        "PubMed_OA_TIAB": c_oa if c_oa >= 0 else None,
        "PubMed_RA_and_OA_TIAB": c_both if c_both >= 0 else None,
        "PubMed_OA_Immune_TIAB": c_imm_oa if c_imm_oa >= 0 else None,
        "EuropePMC_FullText_RA_OA": epmc_both,
        "Sample_Both_PMIDs": ";".join(ids_both),
        "Sample_EPMC_Title": epmc_titles[0][:90] if epmc_titles else "",
    })
    print(f"  {g:8s} | RA={c_ra:4d} | OA={c_oa:4d} | RA+OA(TIAB)={c_both:3d} | OA+Immune={c_imm_oa:3d} | EPMC_Full={str(epmc_both):>4s}", flush=True)

df_lit = pd.DataFrame(rows)
# Merge with Stage 5 ranking
merged = df_lit.merge(rank_df[["Gene", "Role", "Composite_Priority", "Best_SMR_P", "Max_PP_H4", "Max_Cond_PP_H4", "Synovium_Val_AUC", "Cartilage_Val_AUC", "Top_Drugs"]], on="Gene", how="left")
merged.to_csv(os.path.join(OUT_DIR, "stage5_literature_novelty_audit.csv"), index=False)

# Also check specific mechanistic pairs in PubMed
print("\n=== Specific Mechanistic Axes Literature Counts (PubMed TIAB) ===")
axes = [
    ("RA_secondary_KOA_concept", '("rheumatoid arthritis"[Title/Abstract]) AND ("secondary osteoarthritis"[Title/Abstract] OR "secondary knee osteoarthritis"[Title/Abstract])'),
    ("CEBPB_KOA_GWAS_coloc", '("CEBPB"[Title/Abstract]) AND ("osteoarthritis"[Title/Abstract]) AND ("GWAS"[Title/Abstract] OR "eQTL"[Title/Abstract] OR "Mendelian randomization"[Title/Abstract] OR "colocalization"[Title/Abstract])'),
    ("NFIC_RA_or_OA", '("NFIC"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract] OR "osteoarthritis"[Title/Abstract])'),
    ("NFIX_RA_or_OA", '("NFIX"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract] OR "osteoarthritis"[Title/Abstract])'),
    ("SLC39A8_RA", '("SLC39A8"[Title/Abstract] OR "ZIP8"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract])'),
    ("SLC39A8_MR_OA", '("SLC39A8"[Title/Abstract] OR "ZIP8"[Title/Abstract]) AND ("osteoarthritis"[Title/Abstract]) AND ("Mendelian randomization"[Title/Abstract] OR "eQTL"[Title/Abstract])'),
    ("S100A9_TLR4_RA_OA", '("S100A9"[Title/Abstract]) AND ("TLR4"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract]) AND ("osteoarthritis"[Title/Abstract])'),
    ("SPCS3_RA_OA", '("SPCS3"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract] OR "osteoarthritis"[Title/Abstract])'),
    ("HPS5_RA_OA", '("HPS5"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract] OR "osteoarthritis"[Title/Abstract])'),
    ("PTPRS_OA_or_MR", '("PTPRS"[Title/Abstract]) AND ("osteoarthritis"[Title/Abstract] OR "Mendelian randomization"[Title/Abstract])'),
    ("PRDM14_RA_OA", '("PRDM14"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract] OR "osteoarthritis"[Title/Abstract])'),
    ("TCF7L1_RA_OA", '("TCF7L1"[Title/Abstract]) AND ("rheumatoid arthritis"[Title/Abstract] OR "osteoarthritis"[Title/Abstract])'),
]
axis_rows = []
for lbl, q in axes:
    cnt, pmids = pubmed_count(q)
    time.sleep(0.35)
    print(f"  {lbl:28s}: {cnt:4d} hits (PMIDs={pmids})")
    axis_rows.append({"Axis_Query": lbl, "PubMed_Hits": cnt, "PMIDs": ";".join(pmids)})
pd.DataFrame(axis_rows).to_csv(os.path.join(OUT_DIR, "stage5_axes_literature_audit.csv"), index=False)
