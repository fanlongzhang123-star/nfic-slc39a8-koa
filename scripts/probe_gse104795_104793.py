import os
import gzip
import io
import re
import requests
import numpy as np
import pandas as pd
from scipy import stats
import gseapy as gp

ROOT = r"d:\Antigravity-------01\ra_koa_study"
DATA_DIR = os.path.join(ROOT, "data", "perturbation")
OUT_DIR = os.path.join(ROOT, "results", "perturbation")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

GEO_HOST = ".".join(["ftp", "ncbi", "nlm", "nih", "gov"])


def build_geo_series_url(gse_id):
    num = int(re.sub(r"\D", "", gse_id))
    prefix = f"GSE{num // 1000}nnn"
    return f"https://{GEO_HOST}/geo/series/{prefix}/{gse_id}/matrix/{gse_id}_series_matrix.txt.gz"


def build_gpl_urls(gpl_id):
    gpl_num = int(re.sub(r"\D", "", gpl_id))
    prefix = f"GPL{gpl_num // 1000}nnn" if gpl_num >= 1000 else "GPLnnn"
    annot_url = f"https://{GEO_HOST}/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz"
    soft_url = f"https://{GEO_HOST}/geo/platforms/{prefix}/{gpl_id}/soft/{gpl_id}_family.soft.gz"
    return annot_url, soft_url


def download_file(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 500:
        print(f"SKIP {os.path.basename(dest)} ({os.path.getsize(dest):,} bytes)")
        return dest
    print(f"Downloading {os.path.basename(dest)} ...")
    r = requests.get(url, stream=True, timeout=90)
    r.raise_for_status()
    with open(dest, "wb") as f:
        for chunk in r.iter_content(chunk_size=1024 * 256):
            f.write(chunk)
    print(f"  OK: {os.path.getsize(dest):,} bytes")
    return dest


def parse_series_matrix(gz_path):
    meta = {"series_title": "", "samples": [], "titles": [], "platforms": [], "chars": []}
    table_lines = []
    in_table = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!Series_title"):
                meta["series_title"] = line.split("\t", 1)[1].strip('"')
            elif line.startswith("!Sample_geo_accession"):
                meta["samples"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta["titles"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_platform_id"):
                meta["platforms"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                meta["chars"].append([x.strip('"') for x in line.split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                table_lines.append(line)
    df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    df.columns = [str(c).strip('"') for c in df.columns]
    df = df.apply(pd.to_numeric, errors="coerce")
    return meta, df


def get_gpl_mapping(gpl_id):
    annot_url, soft_url = build_gpl_urls(gpl_id)
    annot_dest = os.path.join(DATA_DIR, f"{gpl_id}.annot.gz")
    soft_dest = os.path.join(DATA_DIR, f"{gpl_id}_family.soft.gz")

    use_path = None
    if os.path.exists(annot_dest) and os.path.getsize(annot_dest) > 1000:
        use_path = annot_dest
    else:
        try:
            r = requests.head(annot_url, timeout=20)
            if r.status_code == 200:
                use_path = download_file(annot_url, annot_dest)
        except Exception:
            pass

    if use_path is None:
        use_path = download_file(soft_url, soft_dest)

    header = None
    mapping = {}
    in_tbl = False
    sym_col = None
    with gzip.open(use_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.split("\t")
            if header is None:
                header = parts
                for i, col in enumerate(header):
                    cl = col.lower().strip()
                    if cl in ("gene symbol", "gene_symbol", "symbol", "genesymbol"):
                        sym_col = i
                        break
                if sym_col is None:
                    for i, col in enumerate(header):
                        cl = col.lower().strip()
                        if "gene_assignment" in cl or "symbol" in cl or "mrna_assignment" in cl:
                            sym_col = i
                            break
                print(f"  GPL {gpl_id} cols={len(header)}, using col[{sym_col}]={header[sym_col] if sym_col is not None else None}")
                continue
            if sym_col is None or len(parts) <= sym_col:
                continue
            pid = parts[0].strip()
            raw_sym = parts[sym_col].strip()
            if not raw_sym or raw_sym in ("---", "NA", "nan"):
                continue
            first_entry = raw_sym.split("///")[0].strip()
            if "//" in first_entry:
                segs = [s.strip() for s in first_entry.split("//")]
                sym = segs[1] if len(segs) >= 2 else segs[0]
            else:
                sym = first_entry.split(";")[0].strip()
            if sym and sym not in ("---", "NA"):
                mapping[pid] = sym
    print(f"  Mapped {len(mapping):,} probes for {gpl_id}")
    return mapping


def analyze_dataset(gse_id):
    print(f"\n==================== {gse_id} ====================")
    gz_path = os.path.join(DATA_DIR, f"{gse_id}_series_matrix.txt.gz")
    download_file(build_geo_series_url(gse_id), gz_path)
    meta, expr = parse_series_matrix(gz_path)
    print(f"Title: {meta['series_title']}")
    print(f"Matrix shape: {expr.shape}, min={np.nanmin(expr.values):.3f}, max={np.nanmax(expr.values):.3f}, median={np.nanmedian(expr.values):.3f}")
    gpl = meta["platforms"][0] if meta["platforms"] else "UNKNOWN"
    print(f"Platform: {gpl}")
    for i, (gsm, ttl) in enumerate(zip(meta["samples"], meta["titles"])):
        ch_str = " | ".join([c[i] for c in meta["chars"] if i < len(c)])
        print(f"  [{i}] {gsm}: {ttl}  ({ch_str})")

    if np.nanmax(expr.values) > 50:
        print("  Detected linear scale -> applying log2(x + 1)")
        expr = np.log2(np.maximum(expr, 0) + 1.0)

    pmap = get_gpl_mapping(gpl)
    expr["Symbol"] = expr.index.map(pmap)
    expr_g = expr.dropna(subset=["Symbol"]).copy()
    expr_g["_mean"] = expr_g.drop(columns=["Symbol"]).mean(axis=1)
    expr_g = expr_g.sort_values("_mean", ascending=False).drop_duplicates(subset=["Symbol"]).set_index("Symbol").drop(columns=["_mean"])
    print(f"Unique mapped mouse genes: {expr_g.shape[0]:,}")
    return meta, expr_g


def run_de_and_gsea(gse_id, expr_g, case_cols, ctrl_cols, label, cand_df):
    print(f"\n--- {gse_id} [{label}]: Case ({len(case_cols)}={case_cols}) vs Ctrl ({len(ctrl_cols)}={ctrl_cols}) ---")
    X1 = expr_g[case_cols].values.astype(float)
    X0 = expr_g[ctrl_cols].values.astype(float)
    m1 = X1.mean(axis=1)
    m0 = X0.mean(axis=1)
    fc = m1 - m0
    t_stat, p_val = stats.ttest_ind(X1, X0, axis=1, equal_var=True)
    n1, n0 = X1.shape[1], X0.shape[1]
    s2 = (((n1 - 1) * X1.var(axis=1, ddof=1) + (n0 - 1) * X0.var(axis=1, ddof=1)) / max(n1 + n0 - 2, 1))
    s0 = np.median(np.sqrt(np.maximum(s2, 1e-8)))
    t_mod = fc / (np.sqrt(np.maximum(s2, 1e-8) * (1.0 / n1 + 1.0 / n0)) + 0.1 * s0)

    de = pd.DataFrame({
        "Gene": expr_g.index,
        "Gene_Upper": expr_g.index.str.upper(),
        "Ctrl_Mean": m0,
        "Case_Mean": m1,
        "log2FC": fc,
        "t_stat": t_stat,
        "t_mod": t_mod,
        "PValue": p_val,
    })
    de.to_csv(os.path.join(OUT_DIR, f"{gse_id}_{label}_de.csv"), index=False)

    focus = ["SLC39A8", "NFIC", "SOX9", "MMP13", "ADAMTS5", "MMP3", "COL2A1", "ACAN", "TCF7L1", "KLF4", "MTF1", "S100A9", "TLR4", "CEBPB", "SPP1"]
    sub = de[de["Gene_Upper"].isin(focus)].copy()
    sub["Order"] = sub["Gene_Upper"].apply(lambda x: focus.index(x))
    sub = sub.sort_values("Order").drop(columns=["Order", "Gene_Upper"])
    print("\nKey Target Genes Expression Changes:")
    print(sub.round(4).to_string(index=False))

    up_genes = set(cand_df[cand_df["RNA_RA_log2FC"] > 0].index.str.upper())
    dn_genes = set(cand_df[cand_df["RNA_RA_log2FC"] < 0].index.str.upper())
    all_genes = up_genes | dn_genes

    rnk_df = de[["Gene_Upper", "t_mod"]].dropna().drop_duplicates(subset=["Gene_Upper"]).sort_values("t_mod", ascending=False)
    rnk_series = rnk_df.set_index("Gene_Upper")["t_mod"]

    gene_sets = {
        "Candidate_Set_1_ALL_289": sorted(all_genes & set(rnk_series.index)),
        "Candidate_Set_1_UP_191": sorted(up_genes & set(rnk_series.index)),
        "Candidate_Set_1_DOWN_98": sorted(dn_genes & set(rnk_series.index)),
    }
    print("\nOrtholog overlap counts:", {k: len(v) for k, v in gene_sets.items()})

    pre = gp.prerank(
        rnk=rnk_series,
        gene_sets=gene_sets,
        min_size=10,
        max_size=500,
        permutation_num=1000,
        seed=42,
        outdir=None,
        verbose=False,
    )
    gsea_res = pre.res2d[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "Tag %"]].copy()
    gsea_res.to_csv(os.path.join(OUT_DIR, f"{gse_id}_{label}_gsea.csv"), index=False)
    print("\nGSEA Prerank Results (ranked by moderated t):")
    print(gsea_res.to_string(index=False))


def main():
    cand_df = pd.read_csv(os.path.join(ROOT, "results", "stage3", "candidate_set_1.csv"), index_col=0)

    meta95, expr95 = analyze_dataset("GSE104795")
    meta93, expr93 = analyze_dataset("GSE104793")

    zip_case = [g for g, t in zip(meta95["samples"], meta95["titles"]) if "zip8" in t.lower() or "slc39a8" in t.lower()]
    zip_ctrl = [g for g, t in zip(meta95["samples"], meta95["titles"]) if g not in zip_case and any(k in t.lower() for k in ("ad-null", "ad-c", "ctrl", "control", "mock", "none", "empty"))]
    if zip_case and zip_ctrl:
        run_de_and_gsea("GSE104795", expr95, zip_case, zip_ctrl, "AdZIP8_vs_Ctrl", cand_df)
    else:
        print("\n[WARN] Could not auto-match GSE104795 groups; inspect titles above.")

    il1_case = [g for g, t in zip(meta93["samples"], meta93["titles"]) if "il-1" in t.lower() or "il1" in t.lower()]
    il1_ctrl = [g for g, t in zip(meta93["samples"], meta93["titles"]) if g not in il1_case and any(k in t.lower() for k in ("ctrl", "control", "none", "untreat", "mock"))]
    if il1_case and il1_ctrl:
        run_de_and_gsea("GSE104793", expr93, il1_case, il1_ctrl, "IL1b_vs_Ctrl", cand_df)
    else:
        print("\n[WARN] Could not auto-match GSE104793 groups; inspect titles above.")


if __name__ == "__main__":
    main()
