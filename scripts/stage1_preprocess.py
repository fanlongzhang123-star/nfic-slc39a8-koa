import os
import gzip
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = r"d:\Antigravity-------01\ra_koa_study\data"
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def parse_series_matrix(path):
    meta = {}
    sample_ids = []
    char_rows = []
    expr_lines = []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!Sample_title"):
                meta["title"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in line.split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                expr_lines.append(line)
    meta_df = pd.DataFrame({"GSM": sample_ids})
    for k, v in meta.items():
        if len(v) == len(sample_ids):
            meta_df[k] = v
    for i, row in enumerate(char_rows):
        if len(row) == len(sample_ids):
            meta_df[f"char_{i}"] = row
    expr_df = None
    if len(expr_lines) > 1:
        header = [x.strip('"') for x in expr_lines[0].split("\t")]
        rows = [l.split("\t") for l in expr_lines[1:]]
        expr_df = pd.DataFrame(rows, columns=header)
        expr_df.iloc[:, 0] = expr_df.iloc[:, 0].str.strip('"')
        expr_df = expr_df.set_index(header[0])
        expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    return meta_df, expr_df


def parse_gpl_annot(path):
    """Parse GEO GPL .annot.gz file into probe -> clean single HGNC symbol dict."""
    rows = []
    header = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or line.startswith("^") or line.startswith("!"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if header is None:
                header = parts
                id_idx = header.index("ID")
                sym_idx = header.index("Gene symbol")
            else:
                if len(parts) > max(id_idx, sym_idx):
                    pid = parts[id_idx].strip()
                    sym = parts[sym_idx].strip()
                    if pid and sym and sym != "---" and "///" not in sym:
                        rows.append((pid, sym))
    return dict(rows)


def map_probes_to_genes(expr_df, probe_map):
    df = expr_df.copy()
    df["gene"] = df.index.map(probe_map)
    df = df.dropna(subset=["gene"])
    # Log2(x+1) if linear scale
    if df.drop(columns=["gene"]).max().max() > 100:
        num_cols = [c for c in df.columns if c != "gene"]
        df[num_cols] = np.log2(df[num_cols].clip(lower=0) + 1.0)
    # Collapse multiple probes per gene by median
    gene_df = df.groupby("gene").median()
    return gene_df


def quantile_normalize(df):
    rank_mean = df.stack().groupby(df.rank(method="first").stack().astype(int)).mean()
    return df.rank(method="min").stack().astype(int).map(rank_mean).unstack()


def combat_batch_correct(dat_df, batch, group=None):
    """
    Parametric Empirical Bayes ComBat (Johnson et al. 2007).
    dat_df: genes x samples DataFrame
    batch: array-like of batch labels (length = n_samples)
    group: optional array-like of biological condition labels to preserve
    """
    dat = dat_df.values.astype(float)
    batch = np.asarray(batch)
    batches = np.unique(batch)
    n_batches = len(batches)
    n_samples = dat.shape[1]

    # Design matrix: batch indicators (no intercept) + biological covariates
    B_des = np.zeros((n_samples, n_batches))
    for i, b in enumerate(batches):
        B_des[batch == b, i] = 1.0

    if group is not None:
        group = np.asarray(group)
        groups = np.unique(group)
        # Drop first group level to avoid collinearity with batch sum = 1
        G_des = np.zeros((n_samples, len(groups) - 1))
        for j, g in enumerate(groups[1:]):
            G_des[group == g, j] = 1.0
        design = np.hstack([B_des, G_des])
    else:
        design = B_des

    # Fit OLS across all genes
    B_hat = np.linalg.lstsq(design, dat.T, rcond=None)[0]  # (p x genes)
    batch_counts = B_des.sum(axis=0)
    grand_mean = np.dot(batch_counts / n_samples, B_hat[:n_batches, :])  # (genes,)
    var_pooled = np.mean((dat.T - np.dot(design, B_hat)) ** 2, axis=0)
    var_pooled = np.maximum(var_pooled, 1e-8)

    stand_mean = np.outer(grand_mean, np.ones(n_samples))
    if group is not None:
        tmp = design.copy()
        tmp[:, :n_batches] = 0
        stand_mean += np.dot(tmp, B_hat).T

    s_data = (dat - stand_mean) / np.sqrt(var_pooled)[:, None]

    # Batch-wise location (gamma) and scale (delta)
    batch_design = design[:, :n_batches]
    gamma_hat = np.linalg.lstsq(batch_design, s_data.T, rcond=None)[0]  # (n_batches x genes)
    delta_hat = np.zeros_like(gamma_hat)
    for i, b in enumerate(batches):
        idx = (batch == b)
        delta_hat[i, :] = np.var(s_data[:, idx], axis=1, ddof=1)
    delta_hat = np.maximum(delta_hat, 1e-6)

    # Empirical Bayes priors
    gamma_bar = np.mean(gamma_hat, axis=1)
    t2 = np.var(gamma_hat, axis=1, ddof=1)
    a_prior = np.zeros(n_batches)
    b_prior = np.zeros(n_batches)
    for i in range(n_batches):
        m = np.mean(delta_hat[i, :])
        s2 = np.var(delta_hat[i, :], ddof=1)
        a_prior[i] = (2 * s2 + m ** 2) / max(s2, 1e-8)
        b_prior[i] = (m * s2 + m ** 3) / max(s2, 1e-8)

    gamma_star = np.zeros_like(gamma_hat)
    delta_star = np.zeros_like(delta_hat)

    for i, b in enumerate(batches):
        idx = (batch == b)
        n_b = np.sum(idx)
        sdat_b = s_data[:, idx]
        g_old = gamma_hat[i, :].copy()
        d_old = delta_hat[i, :].copy()
        for _ in range(30):
            g_new = (t2[i] * n_b * gamma_hat[i, :] + d_old * gamma_bar[i]) / (t2[i] * n_b + d_old)
            sum2 = np.sum((sdat_b - g_new[:, None]) ** 2, axis=1)
            d_new = (0.5 * sum2 + b_prior[i]) / (n_b / 2.0 + a_prior[i] - 1.0)
            if max(np.max(np.abs(g_new - g_old) / (np.abs(g_old) + 1e-8)),
                   np.max(np.abs(d_new - d_old) / (np.abs(d_old) + 1e-8))) < 1e-4:
                g_old, d_old = g_new, d_new
                break
            g_old, d_old = g_new, d_new
        gamma_star[i, :] = g_old
        delta_star[i, :] = np.maximum(d_old, 1e-6)

    bayesdata = s_data.copy()
    for i, b in enumerate(batches):
        idx = (batch == b)
        dsq = np.sqrt(delta_star[i, :])[:, None]
        bayesdata[:, idx] = (s_data[:, idx] - gamma_star[i, :][:, None]) / dsq

    bayesdata = bayesdata * np.sqrt(var_pooled)[:, None] + stand_mean
    return pd.DataFrame(bayesdata, index=dat_df.index, columns=dat_df.columns)


def tmm_log2cpm(counts_df, min_cpm=1.0, min_prop=0.10):
    """Filter low-expressed genes and compute library-size normalized log2(CPM+1) using DESeq2-like median-of-ratios size factors."""
    counts = counts_df.copy().astype(float)
    lib_sizes = counts.sum(axis=0)
    raw_cpm = counts.div(lib_sizes, axis=1) * 1e6
    keep = (raw_cpm >= min_cpm).sum(axis=1) >= max(2, int(np.floor(min_prop * counts.shape[1])))
    counts = counts.loc[keep]

    # Median-of-ratios normalization (robust to compositional bias)
    log_c = np.log(counts.replace(0, np.nan))
    geo_means = np.exp(log_c.mean(axis=1))
    valid_genes = geo_means > 0
    ratios = counts.loc[valid_genes].div(geo_means.loc[valid_genes], axis=0)
    size_factors = ratios.replace(0, np.nan).median(axis=0)
    size_factors = size_factors / np.exp(np.mean(np.log(size_factors)))
    norm_counts = counts.div(size_factors, axis=1)
    # Scale to CPM-like range
    mean_lib = norm_counts.sum(axis=0).mean()
    cpm = norm_counts / mean_lib * 1e6
    return np.log2(cpm + 1.0)


def run_stage1():
    print("=== Loading & Parsing GPL Annotations ===")
    gpl96 = parse_gpl_annot(os.path.join(DATA_DIR, "GPL96.annot.gz"))
    gpl570 = parse_gpl_annot(os.path.join(DATA_DIR, "GPL570.annot.gz"))
    print(f"GPL96 single-symbol probes: {len(gpl96)}, GPL570 single-symbol probes: {len(gpl570)}")

    # 1. GSE55235
    m55235, e55235 = parse_series_matrix(os.path.join(DATA_DIR, "GSE55235_series_matrix.txt.gz"))
    def map_55235_group(s):
        s = s.lower()
        if "healthy" in s: return "Normal"
        if "osteoarthrit" in s: return "OA"
        if "rheumatoid" in s: return "RA"
        return "Other"
    m55235["group"] = m55235["char_0"].apply(map_55235_group)
    m55235["cohort"] = "GSE55235"
    g55235 = map_probes_to_genes(e55235, gpl96)

    # 2. GSE55457
    m55457, e55457 = parse_series_matrix(os.path.join(DATA_DIR, "GSE55457_series_matrix.txt.gz"))
    def map_55457_group(s):
        s = s.lower()
        if "normal" in s: return "Normal"
        if "osteoarthrit" in s: return "OA"
        if "rheumatoid" in s: return "RA"
        return "Other"
    m55457["group"] = m55457["char_2"].apply(map_55457_group)
    m55457["cohort"] = "GSE55457"
    g55457 = map_probes_to_genes(e55457, gpl96)

    print("\n=== Discovery Microarray (GSE55235 + GSE55457) ===")
    print("GSE55235 counts:", m55235["group"].value_counts().to_dict())
    print("GSE55457 counts:", m55457["group"].value_counts().to_dict())

    common_genes = g55235.index.intersection(g55457.index)
    merged_raw = pd.concat([g55235.loc[common_genes], g55457.loc[common_genes]], axis=1)
    merged_qn = quantile_normalize(merged_raw)
    meta_micro = pd.concat([m55235[["GSM", "title", "group", "cohort"]],
                            m55457[["GSM", "title", "group", "cohort"]]], ignore_index=True)
    merged_combat = combat_batch_correct(merged_qn, batch=meta_micro["cohort"].values, group=meta_micro["group"].values)

    merged_combat.to_csv(os.path.join(OUT_DIR, "discovery_microarray_expr.csv.gz"))
    meta_micro.to_csv(os.path.join(OUT_DIR, "discovery_microarray_meta.csv"), index=False)
    print(f"Merged Microarray shape: {merged_combat.shape}")

    # 3. GSE89408 (RNA-seq Discovery Synovium)
    m89408, _ = parse_series_matrix(os.path.join(DATA_DIR, "GSE89408_series_matrix.txt.gz"))
    cnt89408 = pd.read_csv(os.path.join(DATA_DIR, "GSE89408_GEO_count_matrix_rename.txt.gz"), sep="\t", index_col=0)
    assert len(m89408) == cnt89408.shape[1], f"Mismatch: {len(m89408)} vs {cnt89408.shape[1]}"
    m89408["sample_col"] = cnt89408.columns
    def map_89408_group(s):
        if "Normal" in s: return "Normal"
        if "Osteoarthritis" in s: return "OA"
        if "Arthralgia" in s: return "Arthralgia"
        if "Undifferentiated" in s: return "UA"
        if "early" in s: return "RA_early"
        if "established" in s: return "RA_established"
        return "Other"
    m89408["group_detail"] = m89408["char_2"].apply(map_89408_group)
    m89408["group"] = m89408["group_detail"].replace({"RA_early": "RA", "RA_established": "RA"})
    cnt89408 = cnt89408[~cnt89408.index.astype(str).str.contains(":")]
    cnt89408 = cnt89408.groupby(cnt89408.index).sum()
    expr89408 = tmm_log2cpm(cnt89408, min_cpm=1.0, min_prop=0.10)
    gsm_map_89408 = dict(zip(m89408["sample_col"], m89408["GSM"]))
    expr89408.columns = [gsm_map_89408[c] for c in expr89408.columns]

    print("\n=== Discovery RNA-seq (GSE89408) ===")
    print("GSE89408 detail counts:", m89408["group_detail"].value_counts().to_dict())
    print("GSE89408 expr shape:", expr89408.shape)
    expr89408.to_csv(os.path.join(OUT_DIR, "discovery_gse89408_expr.csv.gz"))
    m89408[["GSM", "title", "sample_col", "char_0", "char_1", "char_2", "char_3", "group_detail", "group"]].to_csv(
        os.path.join(OUT_DIR, "discovery_gse89408_meta.csv"), index=False
    )

    # 4. Validation RA Synovium (GSE77298)
    m77298, e77298 = parse_series_matrix(os.path.join(DATA_DIR, "GSE77298_series_matrix.txt.gz"))
    m77298["group"] = m77298["char_0"].apply(lambda s: "Normal" if "Healthy" in s else "RA")
    g77298 = quantile_normalize(map_probes_to_genes(e77298, gpl570))
    print("\n=== Validation RA Synovium (GSE77298) ===")
    print("Counts:", m77298["group"].value_counts().to_dict(), "Shape:", g77298.shape)
    g77298.to_csv(os.path.join(OUT_DIR, "val_ra_gse77298_expr.csv.gz"))
    m77298[["GSM", "title", "group"]].to_csv(os.path.join(OUT_DIR, "val_ra_gse77298_meta.csv"), index=False)

    # 5. Validation OA Synovium (GSE82107)
    m82107, e82107 = parse_series_matrix(os.path.join(DATA_DIR, "GSE82107_series_matrix.txt.gz"))
    m82107["group"] = m82107["char_0"].apply(lambda s: "Normal" if "Healthy" in s else "OA")
    g82107 = quantile_normalize(map_probes_to_genes(e82107, gpl570))
    print("\n=== Validation OA Synovium (GSE82107) ===")
    print("Counts:", m82107["group"].value_counts().to_dict(), "Shape:", g82107.shape)
    g82107.to_csv(os.path.join(OUT_DIR, "val_oa_gse82107_expr.csv.gz"))
    m82107[["GSM", "title", "group"]].to_csv(os.path.join(OUT_DIR, "val_oa_gse82107_meta.csv"), index=False)

    # 6. Validation Cartilage RNA-seq (GSE114007)
    m114_1, _ = parse_series_matrix(os.path.join(DATA_DIR, "GSE114007-GPL11154_series_matrix.txt.gz"))
    m114_1["platform"] = "GPL11154"
    m114_2, _ = parse_series_matrix(os.path.join(DATA_DIR, "GSE114007-GPL18573_series_matrix.txt.gz"))
    m114_2["platform"] = "GPL18573"
    m114 = pd.concat([m114_1, m114_2], ignore_index=True)
    m114["group"] = m114["char_2"].apply(lambda s: "Normal" if "1" in s else "OA")

    xl = pd.ExcelFile(os.path.join(DATA_DIR, "GSE114007_raw_counts.xlsx"))
    df_norm = xl.parse("Normal").set_index("symbol")
    df_oa = xl.parse("OA").set_index("symbol")
    cnt114 = pd.concat([df_norm, df_oa], axis=1)
    cnt114 = cnt114.groupby(cnt114.index).sum()
    missing_titles = set(m114["title"]) - set(cnt114.columns)
    assert not missing_titles, f"Missing titles in GSE114007: {missing_titles}"
    cnt114 = cnt114[m114["title"].tolist()]
    cnt114.columns = m114["GSM"].tolist()
    expr114 = tmm_log2cpm(cnt114, min_cpm=1.0, min_prop=0.10)
    print("\n=== Validation Knee Cartilage RNA-seq (GSE114007) ===")
    print("Counts by group & platform:\n", pd.crosstab(m114["group"], m114["platform"]))
    print("Shape:", expr114.shape)
    expr114.to_csv(os.path.join(OUT_DIR, "val_cart_gse114007_expr.csv.gz"))
    m114[["GSM", "title", "char_0", "char_1", "char_2", "platform", "group"]].to_csv(
        os.path.join(OUT_DIR, "val_cart_gse114007_meta.csv"), index=False
    )

    # === Generate Stage 1 QC PCA Plots ===
    def plot_pca(ax, expr_df, labels, shapes=None, title=""):
        X = StandardScaler().fit_transform(expr_df.T.values)
        pca = PCA(n_components=2, random_state=42)
        pcs = pca.fit_transform(X)
        var = pca.explained_variance_ratio_ * 100
        colors = {"Normal": "#2ca02c", "OA": "#ff7f0e", "RA": "#d62728",
                  "RA_early": "#e377c2", "RA_established": "#d62728",
                  "Arthralgia": "#9467bd", "UA": "#8c564b"}
        markers = {"GSE55235": "o", "GSE55457": "^", "GPL11154": "o", "GPL18573": "^"}
        for g in pd.unique(labels):
            idx = (np.asarray(labels) == g)
            if shapes is not None:
                for sh in pd.unique(shapes):
                    idx2 = idx & (np.asarray(shapes) == sh)
                    if np.any(idx2):
                        ax.scatter(pcs[idx2, 0], pcs[idx2, 1], c=colors.get(g, "#1f77b4"),
                                   marker=markers.get(sh, "o"), s=45, alpha=0.85, label=f"{g} ({sh})")
            else:
                ax.scatter(pcs[idx, 0], pcs[idx, 1], c=colors.get(g, "#1f77b4"),
                           s=40, alpha=0.8, label=g)
        ax.set_xlabel(f"PC1 ({var[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.legend(fontsize=7, frameon=True, loc="best")
        ax.grid(alpha=0.25)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    plot_pca(axes[0, 0], merged_qn, meta_micro["group"].values, meta_micro["cohort"].values,
             "GSE55235 + GSE55457 Before ComBat")
    plot_pca(axes[0, 1], merged_combat, meta_micro["group"].values, meta_micro["cohort"].values,
             "GSE55235 + GSE55457 After ComBat")
    plot_pca(axes[1, 0], expr89408, m89408["group_detail"].values, None,
             "GSE89408 Synovium RNA-seq (n=218)")
    plot_pca(axes[1, 1], expr114, m114["group"].values, m114["platform"].values,
             "GSE114007 Knee Cartilage RNA-seq (n=38)")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_stage1_pca_qc.png"), dpi=200)
    plt.close()
    print("\nSaved fig1_stage1_pca_qc.png successfully.")


if __name__ == "__main__":
    run_stage1()
