import os
import gzip
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy import stats
import scanpy as sc
import anndata as ad
import harmonypy as hm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

SC_DIR = r"d:\Antigravity-------01\ra_koa_study\data\scrna"
REF_DIR = r"d:\Antigravity-------01\ra_koa_study\data\references"
S3_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage3"
OUT_DIR = r"d:\Antigravity-------01\ra_koa_study\results\scrna"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"
os.makedirs(OUT_DIR, exist_ok=True)


def load_10x_sample(folder, sample_id, disease, tissue, max_cells=3000):
    sdir = os.path.join(SC_DIR, folder)
    feat_file = "features.tsv.gz" if os.path.exists(os.path.join(sdir, "features.tsv.gz")) else "genes.tsv.gz"
    with gzip.open(os.path.join(sdir, "barcodes.tsv.gz"), "rt") as f:
        barcodes = [l.strip() for l in f]
    with gzip.open(os.path.join(sdir, feat_file), "rt") as f:
        genes = [l.strip().split("\t")[1] for l in f]
    mat = scipy.io.mmread(os.path.join(sdir, "matrix.mtx.gz"))
    X = mat.T.tocsr()
    n_genes = np.diff(X.indptr)
    total_counts = np.asarray(X.sum(axis=1)).ravel()
    keep = (n_genes >= 200) & (n_genes <= 6500) & (total_counts >= 500)
    idx = np.where(keep)[0]
    if len(idx) > max_cells:
        rng = np.random.default_rng(42)
        idx = np.sort(rng.choice(idx, size=max_cells, replace=False))
    X_sub = X[idx, :].astype(np.float32)
    bc_sub = [f"{sample_id}_{barcodes[i]}" for i in idx]

    adata = ad.AnnData(X=X_sub)
    adata.obs_names = bc_sub
    adata.var_names = pd.Index(genes)
    adata.var_names_make_unique()
    adata.obs["sample"] = sample_id
    adata.obs["disease"] = disease
    adata.obs["tissue"] = tissue

    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    adata = adata[adata.obs["pct_counts_mt"] < 15.0].copy()
    print(f"  Loaded {sample_id} ({disease}, {tissue}): {adata.n_obs} QC-passed cells")
    return adata


def run_harmonypy_pca(adata, batch_key="sample", theta=2.0):
    ho = hm.run_harmony(
        adata.obsm["X_pca"], adata.obs, batch_key,
        theta=theta, random_state=42, max_iter_harmony=20
    )
    Z = ho.Z_corr.T if ho.Z_corr.shape[0] != adata.n_obs else ho.Z_corr
    adata.obsm["X_pca_harmony"] = np.asarray(Z, dtype=np.float32)
    return adata


def score_clusters(adata, marker_panels):
    cluster_scores = {}
    for cl in sorted(adata.obs["leiden"].unique(), key=lambda x: int(x)):
        mask = (adata.obs["leiden"] == cl).values
        row_sc = {}
        for ctype, genes in marker_panels.items():
            hits = [g for g in genes if g in adata.var_names]
            if hits:
                vals = adata[mask, hits].X
                if sp.issparse(vals):
                    vals = vals.toarray()
                row_sc[ctype] = float(vals.mean())
            else:
                row_sc[ctype] = 0.0
        cluster_scores[cl] = row_sc
    return pd.DataFrame(cluster_scores).T


def main():
    syn_meta = [
        ("GSE200815_RA856", "RA_856", "RA", "Synovium"),
        ("GSE200815_RA884", "RA_884", "RA", "Synovium"),
        ("GSE152805_SY_113", "KOA_SY113", "KOA", "Synovium"),
        ("GSE152805_SY_116", "KOA_SY116", "KOA", "Synovium"),
        ("GSE152805_SY_118", "KOA_SY118", "KOA", "Synovium"),
    ]
    cart_meta = [
        ("GSE152805_OA_oLT_113", "KOA_Cart_Intact", "KOA_Intact", "Cartilage"),
        ("GSE152805_OA_MT_113", "KOA_Cart_Damaged", "KOA_Damaged", "Cartilage"),
    ]

    # === 1. Independent Synovium Integration via harmonypy (GSE200815 + GSE152805_SY) ===
    print("=== 1. Loading & Integrating Synovium scRNA-seq (5 samples) via harmonypy ===")
    syn = ad.concat([load_10x_sample(f, sid, dis, tis, max_cells=3000) for f, sid, dis, tis in syn_meta],
                    join="inner", merge="same")
    sc.pp.filter_genes(syn, min_cells=10)
    sc.pp.normalize_total(syn, target_sum=1e4)
    sc.pp.log1p(syn)

    sc.pp.highly_variable_genes(syn, n_top_genes=2500, batch_key="sample")
    syn_hvg = syn[:, syn.var["highly_variable"]].copy()
    sc.pp.scale(syn_hvg, max_value=10)
    sc.tl.pca(syn_hvg, n_comps=30, random_state=42)
    syn.obsm["X_pca"] = syn_hvg.obsm["X_pca"]
    run_harmonypy_pca(syn, batch_key="sample", theta=2.0)

    sc.pp.neighbors(syn, use_rep="X_pca_harmony", n_neighbors=15, random_state=42)
    sc.tl.umap(syn, random_state=42)
    sc.tl.leiden(syn, resolution=1.0, random_state=42, flavor="igraph", n_iterations=2)

    syn_markers = {
        "Macrophages_Monocytes": ["CD68", "CD14", "FCGR3A", "CSF1R", "C1QA", "SPP1", "S100A9", "IL1B"],
        "T_cells": ["CD3D", "CD3E", "TRAC", "CD8A", "CD4", "IL7R"],
        "NK_cells": ["NKG7", "GNLY", "KLRD1", "PRF1"],
        "B_Plasma_cells": ["MS4A1", "CD79A", "MZB1", "JCHAIN", "IGHG1"],
        "FLS_Fibroblasts": ["DCN", "COL1A1", "COL3A1", "THY1", "FAP", "PRG4", "LUM"],
        "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
        "Mast_cells": ["TPSAB1", "TPSB2", "CPA3", "KIT"],
    }
    sc_df = score_clusters(syn, syn_markers)
    # Assign by highest canonical lineage marker mean (preserving genuine T_cells & B_Plasma_cells)
    syn_cl_map = sc_df.idxmax(axis=1).to_dict()
    syn.obs["cell_type"] = syn.obs["leiden"].map(syn_cl_map).astype(str)

    # Sub-resolve NK cells vs T cells within T_cells cluster(s) if NK signature is distinctly present
    t_mask = (syn.obs["cell_type"] == "T_cells").values
    if t_mask.sum() >= 50:
        t_sub = syn[t_mask].copy()
        sc.pp.neighbors(t_sub, use_rep="X_pca_harmony", n_neighbors=15, random_state=42)
        sc.tl.leiden(t_sub, resolution=0.4, random_state=42, flavor="igraph", n_iterations=2)
        t_sub_sc = score_clusters(t_sub, {"T_cells": syn_markers["T_cells"], "NK_cells": syn_markers["NK_cells"]})
        nk_cls = [cl for cl, rw in t_sub_sc.iterrows() if rw["NK_cells"] > rw["T_cells"]]
        if nk_cls:
            nk_ids = t_sub.obs_names[t_sub.obs["leiden"].isin(nk_cls)]
            syn.obs.loc[nk_ids, "cell_type"] = "NK_cells"

    print("\nSynovium Cell Type Counts:")
    print(syn.obs["cell_type"].value_counts().to_string())

    # === 2. Independent Cartilage Analysis (GSE152805, n=1 patient paired Intact vs Damaged) ===
    print("\n=== 2. Loading & Analyzing Cartilage scRNA-seq (n=1 patient, 2 paired regions) ===")
    cart = ad.concat([load_10x_sample(f, sid, dis, tis, max_cells=3000) for f, sid, dis, tis in cart_meta],
                     join="inner", merge="same")
    sc.pp.filter_genes(cart, min_cells=10)
    sc.pp.normalize_total(cart, target_sum=1e4)
    sc.pp.log1p(cart)
    sc.pp.highly_variable_genes(cart, n_top_genes=2000)
    cart_hvg = cart[:, cart.var["highly_variable"]].copy()
    sc.pp.scale(cart_hvg, max_value=10)
    sc.tl.pca(cart_hvg, n_comps=20, random_state=42)
    cart.obsm["X_pca"] = cart_hvg.obsm["X_pca"]
    sc.pp.neighbors(cart, use_rep="X_pca", n_neighbors=15, random_state=42)
    sc.tl.umap(cart, random_state=42)
    sc.tl.leiden(cart, resolution=0.6, random_state=42, flavor="igraph", n_iterations=2)
    cart.obs["cell_type"] = "Chondrocytes"
    print(f"Cartilage cells: {cart.n_obs} x {cart.n_vars} genes (all Chondrocytes)")

    # === 3. Synovium Proportions & Functional Scores ===
    prop_df = pd.crosstab(syn.obs["sample"], syn.obs["cell_type"], normalize="index")
    prop_df["disease"] = syn.obs.groupby("sample")["disease"].first()
    prop_df.to_csv(os.path.join(OUT_DIR, "scrna_synovium_cell_proportions.csv"))
    print("\nSynovium Cell Proportions (RA vs KOA):")
    print(prop_df.groupby("disease").mean().round(3).to_string())

    for ad_obj in (syn, cart):
        sc.tl.score_genes(ad_obj, [g for g in ["IL1B", "TNF", "IL6", "S100A8", "S100A9", "CCL2", "CXCL8", "PTGS2"] if g in ad_obj.var_names], score_name="ProInflam_Score")
        sc.tl.score_genes(ad_obj, [g for g in ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74", "CIITA"] if g in ad_obj.var_names], score_name="AntigenPres_Score")
        sc.tl.score_genes(ad_obj, [g for g in ["MMP1", "MMP3", "MMP13", "ADAMTS5", "ADAMTS4", "CTSK"] if g in ad_obj.var_names], score_name="Catabolic_Score")

    func_all = pd.concat([
        syn.obs[["tissue", "disease", "cell_type", "ProInflam_Score", "AntigenPres_Score", "Catabolic_Score"]],
        cart.obs[["tissue", "disease", "cell_type", "ProInflam_Score", "AntigenPres_Score", "Catabolic_Score"]],
    ])
    func_summary = func_all.groupby(["tissue", "disease", "cell_type"])[["ProInflam_Score", "AntigenPres_Score", "Catabolic_Score"]].mean().round(3)
    func_summary.to_csv(os.path.join(OUT_DIR, "scrna_functional_scores.csv"))

    # === 4. Core Hub Genes & Master TFs Localization across Synovium + Cartilage ===
    ml_df = pd.read_csv(os.path.join(S3_DIR, "stage3_ml_feature_selection.csv"), index_col=0)
    core_hub = ml_df[(ml_df["RRA_PValue"] < 0.05) | (ml_df["Selected_Count"] >= 3)].index.tolist()
    tf_df = pd.read_csv(os.path.join(S3_DIR, "stage3_master_tf_regulons.csv"))
    top_tfs = tf_df[tf_df["Concordant_Master_TF"]].head(10)["TF"].tolist()

    common_genes = syn.var_names.intersection(cart.var_names)
    focus_genes = [g for g in (core_hub[:15] + top_tfs + ["TLR4", "CD44", "ITGB1", "CSF1R", "MMP13", "COL2A1", "CD3D", "CD79A"]) if g in common_genes]
    focus_genes = list(dict.fromkeys(focus_genes))
    expr_by_ct = pd.DataFrame(index=focus_genes)
    for ct in sorted(syn.obs["cell_type"].unique()):
        sub = syn[syn.obs["cell_type"] == ct, focus_genes].X
        if sp.issparse(sub):
            sub = sub.toarray()
        expr_by_ct[ct] = sub.mean(axis=0)
    c_sub = cart[:, focus_genes].X
    if sp.issparse(c_sub):
        c_sub = c_sub.toarray()
    expr_by_ct["Chondrocytes"] = c_sub.mean(axis=0)
    expr_by_ct.to_csv(os.path.join(OUT_DIR, "scrna_core_genes_by_celltype.csv"))

    # === 5. Cross-Cell Communication (OmniPath LR: Synovial Immune/FLS Senders -> Chondrocyte / FLS Receivers) ===
    lr_df = pd.read_csv(os.path.join(REF_DIR, "OmniPath_LR.tsv"), sep="\t")
    lr_df = lr_df[lr_df["curation_effort"] >= 2].drop_duplicates(subset=["source_genesymbol", "target_genesymbol"])
    lr_pairs = [(r["source_genesymbol"], r["target_genesymbol"]) for _, r in lr_df.iterrows()
                if r["source_genesymbol"] in syn.var_names and r["target_genesymbol"] in common_genes]

    senders = {
        "RA_Syn_Macro": syn[(syn.obs["disease"] == "RA") & (syn.obs["cell_type"] == "Macrophages_Monocytes")],
        "KOA_Syn_Macro": syn[(syn.obs["disease"] == "KOA") & (syn.obs["cell_type"] == "Macrophages_Monocytes")],
        "RA_Syn_Tcell": syn[(syn.obs["disease"] == "RA") & (syn.obs["cell_type"] == "T_cells")],
        "KOA_Syn_Tcell": syn[(syn.obs["disease"] == "KOA") & (syn.obs["cell_type"] == "T_cells")],
        "RA_Syn_B_Plasma": syn[(syn.obs["disease"] == "RA") & (syn.obs["cell_type"] == "B_Plasma_cells")],
        "RA_Syn_FLS": syn[(syn.obs["disease"] == "RA") & (syn.obs["cell_type"] == "FLS_Fibroblasts")],
    }
    receivers = {
        "Damaged_Chondrocyte": cart[cart.obs["disease"] == "KOA_Damaged"],
        "Intact_Chondrocyte": cart[cart.obs["disease"] == "KOA_Intact"],
        "KOA_Syn_FLS": syn[(syn.obs["disease"] == "KOA") & (syn.obs["cell_type"] == "FLS_Fibroblasts")],
    }

    def get_mean_pct(sub_adata, gene_list):
        if sub_adata.n_obs < 10:
            return pd.Series(0.0, index=gene_list), pd.Series(0.0, index=gene_list)
        M = sub_adata[:, gene_list].X
        if sp.issparse(M):
            M = M.toarray()
        return pd.Series(M.mean(axis=0), index=gene_list), pd.Series((M > 0).mean(axis=0), index=gene_list)

    all_ligs = sorted(set(l for l, r in lr_pairs))
    all_recs = sorted(set(r for l, r in lr_pairs))
    send_stats = {k: get_mean_pct(v, all_ligs) for k, v in senders.items()}
    recv_stats = {k: get_mean_pct(v, all_recs) for k, v in receivers.items()}

    ccc_rows = []
    cand_set = set(pd.read_csv(os.path.join(S3_DIR, "candidate_set_1.csv"), index_col=0).index)
    for sname, (s_mean, s_pct) in send_stats.items():
        for rname, (r_mean, r_pct) in recv_stats.items():
            for lig, rec in lr_pairs:
                if s_pct[lig] >= 0.10 and r_pct[rec] >= 0.10:
                    score = np.sqrt(s_mean[lig] * r_mean[rec])
                    if score >= 0.35:
                        ccc_rows.append({
                            "Sender": sname,
                            "Receiver": rname,
                            "Ligand": lig,
                            "Receptor": rec,
                            "Lig_Mean": s_mean[lig],
                            "Lig_Pct": s_pct[lig],
                            "Rec_Mean": r_mean[rec],
                            "Rec_Pct": r_pct[rec],
                            "Comm_Score": score,
                            "Lig_In_CandSet1": lig in cand_set,
                            "Lig_In_CoreHub": lig in core_hub,
                        })
    ccc_df = pd.DataFrame(ccc_rows).sort_values("Comm_Score", ascending=False)
    ccc_df.to_csv(os.path.join(OUT_DIR, "scrna_cell_cell_communication.csv"), index=False)
    print("\nTop Synovium -> Damaged Chondrocyte LR Interactions (Ligand in Candidate_Set_1):")
    print(ccc_df[(ccc_df["Receiver"] == "Damaged_Chondrocyte") & (ccc_df["Lig_In_CandSet1"])].head(15)[
        ["Sender", "Ligand", "Receptor", "Lig_Mean", "Rec_Mean", "Comm_Score", "Lig_In_CoreHub"]
    ].round(3).to_string(index=False))

    # === 6. Pseudotime Trajectories (Synovium Macrophages & Cartilage Chondrocytes independently) ===
    mac = syn[syn.obs["cell_type"] == "Macrophages_Monocytes"].copy()
    sc.pp.neighbors(mac, use_rep="X_pca_harmony", n_neighbors=15, random_state=42)
    sc.tl.diffmap(mac, n_comps=10)
    if "FCN1" in mac.var_names:
        root_expr = mac[:, "FCN1"].X.toarray().ravel() if sp.issparse(mac[:, "FCN1"].X) else mac[:, "FCN1"].X.ravel()
        mac.uns["iroot"] = int(np.argmax(root_expr))
    else:
        mac.uns["iroot"] = int(np.argmin(mac.obs["ProInflam_Score"].values))
    sc.tl.dpt(mac)
    mac.obs[["sample", "disease", "dpt_pseudotime", "ProInflam_Score"]].to_csv(os.path.join(OUT_DIR, "scrna_macrophage_pseudotime.csv"))

    chon = cart.copy()
    sc.pp.neighbors(chon, use_rep="X_pca", n_neighbors=15, random_state=42)
    sc.tl.diffmap(chon, n_comps=10)
    intact_idx = np.where(chon.obs["disease"] == "KOA_Intact")[0]
    if len(intact_idx) > 0:
        best_i = intact_idx[np.argmin(chon.obs["Catabolic_Score"].values[intact_idx])]
        chon.uns["iroot"] = int(best_i)
    else:
        chon.uns["iroot"] = 0
    sc.tl.dpt(chon)
    chon.obs[["sample", "disease", "dpt_pseudotime", "Catabolic_Score"]].to_csv(os.path.join(OUT_DIR, "scrna_chondrocyte_pseudotime.csv"))

    pt_rows = []
    for g in focus_genes:
        mg = mac[:, g].X.toarray().ravel() if sp.issparse(mac[:, g].X) else mac[:, g].X.ravel()
        cg = chon[:, g].X.toarray().ravel() if sp.issparse(chon[:, g].X) else chon[:, g].X.ravel()
        r_m, p_m = stats.spearmanr(mac.obs["dpt_pseudotime"], mg)
        r_c, p_c = stats.spearmanr(chon.obs["dpt_pseudotime"], cg)
        pt_rows.append({"Gene": g, "Macro_DPT_Rho": r_m, "Macro_DPT_P": p_m, "Chon_DPT_Rho": r_c, "Chon_DPT_P": p_c})
    pt_df = pd.DataFrame(pt_rows)
    pt_df.to_csv(os.path.join(OUT_DIR, "scrna_pseudotime_correlations.csv"), index=False)
    print("\nKey Pseudotime Correlations:")
    print(pt_df[pt_df["Gene"].isin(["NFIC", "SLC39A8", "S100A9", "BATF", "TLR4", "MMP13", "COL2A1"])].round(4).to_string(index=False))

    # === 7. Export UMAP + DPT Cache for Manuscript Figures ===
    track_genes = ["NFIC", "SLC39A8", "S100A9", "BATF", "CSF1", "TLR4", "MMP13", "SOX9"]
    syn_df = pd.DataFrame({
        "cell_id": syn.obs_names,
        "sample": syn.obs["sample"].values,
        "disease": syn.obs["disease"].values,
        "tissue": syn.obs["tissue"].values,
        "cell_type": syn.obs["cell_type"].values,
        "UMAP_1": syn.obsm["X_umap"][:, 0],
        "UMAP_2": syn.obsm["X_umap"][:, 1],
    }).set_index("cell_id")
    cart_df = pd.DataFrame({
        "cell_id": cart.obs_names,
        "sample": cart.obs["sample"].values,
        "disease": cart.obs["disease"].values,
        "tissue": cart.obs["tissue"].values,
        "cell_type": cart.obs["cell_type"].values,
        "UMAP_1": cart.obsm["X_umap"][:, 0],
        "UMAP_2": cart.obsm["X_umap"][:, 1],
    }).set_index("cell_id")
    for g in track_genes:
        if g in syn.var_names:
            v = syn[:, g].X
            syn_df[g] = v.toarray().ravel() if sp.issparse(v) else v.ravel()
        if g in cart.var_names:
            v = cart[:, g].X
            cart_df[g] = v.toarray().ravel() if sp.issparse(v) else v.ravel()
    umap_df = pd.concat([syn_df, cart_df], axis=0)
    umap_df["Macro_DPT"] = mac.obs["dpt_pseudotime"]
    umap_df["Macro_ProInflam"] = mac.obs["ProInflam_Score"]
    umap_df["Chon_DPT"] = chon.obs["dpt_pseudotime"]
    umap_df["Chon_Catabolic"] = chon.obs["Catabolic_Score"]
    umap_df.to_csv(os.path.join(OUT_DIR, "scrna_umap_and_dpt_cache.csv"))
    print("Saved scrna_umap_and_dpt_cache.csv:", umap_df.shape)

    # === 8. Plot Stage 3/5 scRNA-seq Integration & CCC Figure ===
    fig = plt.figure(figsize=(16, 12))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

    ax1 = fig.add_subplot(gs[0, 0])
    umap = syn.obsm["X_umap"]
    cts = sorted(syn.obs["cell_type"].unique())
    pal = sns.color_palette("tab10", len(cts))
    for ct, col in zip(cts, pal):
        m = (syn.obs["cell_type"] == ct).values
        ax1.scatter(umap[m, 0], umap[m, 1], c=[col], s=4, alpha=0.65, label=f"{ct} ({m.sum()})")
    ax1.set_title("A. Harmony-Integrated Synovium scRNA-seq UMAP (RA + KOA)", fontweight="bold")
    ax1.set_xlabel("UMAP 1")
    ax1.set_ylabel("UMAP 2")
    ax1.legend(fontsize=7, markerscale=3, loc="best", frameon=True)

    ax2 = fig.add_subplot(gs[0, 1])
    top_plot_g = [g for g in ["S100A9", "SLC39A8", "TFRC", "SELL", "CSF1", "TCF7L1", "NFIC", "BATF", "TLR4", "CD44", "ITGB1", "MMP13"] if g in expr_by_ct.index]
    hm_sc = expr_by_ct.loc[top_plot_g]
    hm_sc_z = (hm_sc - hm_sc.mean(axis=1).values[:, None]) / (hm_sc.std(axis=1).values[:, None] + 1e-8)
    sns.heatmap(hm_sc_z, cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax2, cbar_kws={"label": "Cell-type Z-score"})
    ax2.set_title("B. Single-Cell Localization (Synovium + Cartilage)", fontweight="bold")
    ax2.tick_params(axis="x", rotation=25, labelsize=8)
    ax2.tick_params(axis="y", labelsize=8)

    ax3 = fig.add_subplot(gs[1, 0])
    top_ccc = ccc_df[(ccc_df["Receiver"] == "Damaged_Chondrocyte") & (ccc_df["Lig_In_CandSet1"])].head(15).copy()
    if not top_ccc.empty:
        top_ccc["Pair"] = top_ccc["Sender"] + ": " + top_ccc["Ligand"] + " -> " + top_ccc["Receptor"]
        top_ccc = top_ccc.iloc[::-1]
        ax3.barh(top_ccc["Pair"], top_ccc["Comm_Score"],
                 color=np.where(top_ccc["Lig_In_CoreHub"], "#d62728", "#4c72b0"))
        ax3.set_xlabel("Communication Score sqrt(Lig_Mean * Rec_Mean)")
        ax3.set_title("C. Synovial Immune -> Damaged Chondrocyte LR Axes", fontweight="bold")
        ax3.tick_params(axis="y", labelsize=7.5)

    ax4 = fig.add_subplot(gs[1, 1])
    bins = np.linspace(0, 1, 21)
    mid = 0.5 * (bins[:-1] + bins[1:])
    pt_m = mac.obs["dpt_pseudotime"].values
    pt_m = (pt_m - pt_m.min()) / (pt_m.max() - pt_m.min() + 1e-8)
    for g, col in [("S100A9", "#d62728"), ("BATF", "#9467bd"), ("NFIC", "#0f766e")]:
        if g in mac.var_names:
            vals = mac[:, g].X.toarray().ravel() if sp.issparse(mac[:, g].X) else mac[:, g].X.ravel()
            means = [vals[(pt_m >= bins[i]) & (pt_m < bins[i+1])].mean() if np.any((pt_m >= bins[i]) & (pt_m < bins[i+1])) else np.nan for i in range(len(mid))]
            means = pd.Series(means).interpolate().values
            means_z = (means - np.nanmean(means)) / (np.nanstd(means) + 1e-8)
            ax4.plot(mid, means_z, marker="o", ms=3, lw=2, color=col, label=f"Macro: {g}")

    pt_c = chon.obs["dpt_pseudotime"].values
    pt_c = (pt_c - pt_c.min()) / (pt_c.max() - pt_c.min() + 1e-8)
    for g, col in [("SLC39A8", "#1f77b4"), ("TLR4", "#2ca02c"), ("MMP13", "#8c564b")]:
        if g in chon.var_names:
            vals = chon[:, g].X.toarray().ravel() if sp.issparse(chon[:, g].X) else chon[:, g].X.ravel()
            means = [vals[(pt_c >= bins[i]) & (pt_c < bins[i+1])].mean() if np.any((pt_c >= bins[i]) & (pt_c < bins[i+1])) else np.nan for i in range(len(mid))]
            means = pd.Series(means).interpolate().values
            means_z = (means - np.nanmean(means)) / (np.nanstd(means) + 1e-8)
            ax4.plot(mid, means_z, marker="^", ls="--", ms=3, lw=2, color=col, label=f"Chon: {g}")

    ax4.set_xlabel("Normalized Diffusion Pseudotime (Naive -> Activated / Intact -> Damaged)")
    ax4.set_ylabel("Scaled Expression (Z-score)")
    ax4.set_title("D. Pseudotime Trajectory Dynamics in Macrophages & Chondrocytes", fontweight="bold")
    ax4.legend(fontsize=7.5, loc="best")
    ax4.grid(alpha=0.25)

    plt.savefig(os.path.join(FIG_DIR, "fig5_scrna_landscape_and_ccc.png"), dpi=200, bbox_inches="tight")
    plt.close()
    print("\nSaved fig5_scrna_landscape_and_ccc.png successfully.")


if __name__ == "__main__":
    main()
