import os
import gzip
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy import stats
from sklearn.cluster import MiniBatchKMeans
import scanpy as sc
import anndata as ad
from Bio.PDB import PDBParser

ROOT = r"d:\Antigravity-------01\ra_koa_study"
SC_DIR = os.path.join(ROOT, "data", "scrna")
OUT_SC = os.path.join(ROOT, "results", "scrna")
DOCK_DIR = os.path.join(ROOT, "results", "docking")
LOCI_DIR = os.path.join(ROOT, "data", "gwas", "loci")
OPTA_DIR = os.path.join(ROOT, "results", "option_a")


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
    return adata


def harmony_correct_pca(Z, batch_labels, n_clusters=25, ridge_lambda=1.0, max_iter=10, seed=42):
    Z_corr = Z.copy()
    batches = pd.Categorical(batch_labels)
    B = pd.get_dummies(batches).values.astype(float)
    n_b = B.shape[1]
    for it in range(max_iter):
        Z_norm = Z_corr / (np.linalg.norm(Z_corr, axis=1, keepdims=True) + 1e-8)
        km = MiniBatchKMeans(n_clusters=min(n_clusters, max(5, Z.shape[0] // 50)), random_state=seed + it, n_init=3)
        km.fit(Z_norm)
        C = km.cluster_centers_
        C = C / (np.linalg.norm(C, axis=1, keepdims=True) + 1e-8)
        sim = Z_norm @ C.T
        R = np.exp((sim - sim.max(axis=1, keepdims=True)) * 10.0)
        R = R / (R.sum(axis=1, keepdims=True) + 1e-8)
        Z_next = Z_corr.copy()
        for k in range(R.shape[1]):
            rk = R[:, k]
            if rk.sum() < 5:
                continue
            W_rk = rk[:, None]
            X_des = np.hstack([np.ones((Z.shape[0], 1)), B])
            XtWX = (X_des * W_rk).T @ X_des
            pen = np.diag([0.0] + [ridge_lambda] * n_b)
            beta = np.linalg.solve(XtWX + pen, (X_des * W_rk).T @ Z_corr)
            Z_next -= rk[:, None] * (B @ beta[1:, :])
        Z_corr = Z_next
    return Z_corr


def export_scrna_cache():
    print("=== 1. Exporting scRNA UMAP & DPT Expression Cache ===")
    samples_meta = [
        ("GSE200815_RA856", "RA_856", "RA", "Synovium"),
        ("GSE200815_RA884", "RA_884", "RA", "Synovium"),
        ("GSE152805_SY_113", "KOA_SY113", "KOA", "Synovium"),
        ("GSE152805_SY_116", "KOA_SY116", "KOA", "Synovium"),
        ("GSE152805_SY_118", "KOA_SY118", "KOA", "Synovium"),
        ("GSE152805_OA_oLT_113", "KOA_Cart_Intact", "KOA_Intact", "Cartilage"),
        ("GSE152805_OA_MT_113", "KOA_Cart_Damaged", "KOA_Damaged", "Cartilage"),
    ]
    adatas = [load_10x_sample(f, sid, dis, tis, max_cells=3000) for f, sid, dis, tis in samples_meta]
    adata = ad.concat(adatas, join="inner", merge="same")
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(adata, n_top_genes=2500, batch_key="sample")
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)
    sc.tl.pca(adata_hvg, n_comps=30, random_state=42)
    adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata.obsm["X_pca_harmony"] = harmony_correct_pca(adata.obsm["X_pca"], adata.obs["sample"].values, n_clusters=25)
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15, random_state=42)
    sc.tl.umap(adata, random_state=42)
    sc.tl.leiden(adata, resolution=0.6, random_state=42, flavor="igraph", n_iterations=2)

    marker_panels = {
        "Macrophages_Monocytes": ["CD68", "CD14", "FCGR3A", "CSF1R", "C1QA", "SPP1", "S100A9", "IL1B"],
        "T_cells": ["CD3D", "CD3E", "TRAC", "CD8A", "CD4", "IL7R"],
        "NK_cells": ["NKG7", "GNLY", "KLRD1", "PRF1"],
        "B_Plasma_cells": ["MS4A1", "CD79A", "MZB1", "JCHAIN", "IGHG1"],
        "FLS_Fibroblasts": ["DCN", "COL1A1", "COL3A1", "THY1", "FAP", "PRG4", "LUM"],
        "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
        "Chondrocytes": ["COL2A1", "ACAN", "SOX9", "COMP", "COL10A1"],
        "Mast_cells": ["TPSAB1", "TPSB2", "CPA3", "KIT"],
        "Proliferating_Immune": ["MKI67", "TOP2A"],
    }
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
        cluster_scores[cl] = row_sc
    sc_df = pd.DataFrame(cluster_scores).T
    sc_z = (sc_df - sc_df.mean(axis=0)) / (sc_df.std(axis=0) + 1e-8)

    cluster_to_type = {}
    for cl in sc_z.index:
        mask = (adata.obs["leiden"] == cl).values
        cart_frac = (adata.obs.loc[mask, "tissue"] == "Cartilage").mean()
        row_scores = sc_z.loc[cl].copy()
        if cart_frac < 0.40:
            row_scores = row_scores.drop("Chondrocytes", errors="ignore")
        top_ct = row_scores.idxmax()
        if cart_frac > 0.65 and sc_z.loc[cl, "Chondrocytes"] > 0.0:
            cluster_to_type[cl] = "Chondrocytes"
        else:
            cluster_to_type[cl] = top_ct
    adata.obs["cell_type"] = adata.obs["leiden"].map(cluster_to_type).astype(str)
    adata.obs.loc[(adata.obs["tissue"] == "Synovium") & (adata.obs["cell_type"] == "Chondrocytes"), "cell_type"] = "FLS_Fibroblasts"
    adata.obs.loc[(adata.obs["tissue"] == "Cartilage") & (adata.obs["cell_type"] == "FLS_Fibroblasts"), "cell_type"] = "Chondrocytes"

    umap_df = pd.DataFrame({
        "cell_id": adata.obs_names,
        "sample": adata.obs["sample"].values,
        "disease": adata.obs["disease"].values,
        "tissue": adata.obs["tissue"].values,
        "cell_type": adata.obs["cell_type"].values,
        "UMAP_1": adata.obsm["X_umap"][:, 0],
        "UMAP_2": adata.obsm["X_umap"][:, 1],
    })
    track_genes = ["NFIC", "SLC39A8", "S100A9", "BATF", "CSF1", "TLR4", "MMP13", "SOX9"]
    for g in track_genes:
        if g in adata.var_names:
            vals = adata[:, g].X
            umap_df[g] = vals.toarray().ravel() if sp.issparse(vals) else vals.ravel()

    # Merge DPT pseudotime from saved files
    mac_pt = pd.read_csv(os.path.join(OUT_SC, "scrna_macrophage_pseudotime.csv"), index_col=0)
    chon_pt = pd.read_csv(os.path.join(OUT_SC, "scrna_chondrocyte_pseudotime.csv"), index_col=0)
    umap_df = umap_df.set_index("cell_id")
    umap_df["Macro_DPT"] = mac_pt["dpt_pseudotime"]
    umap_df["Macro_ProInflam"] = mac_pt["ProInflam_Score"]
    umap_df["Chon_DPT"] = chon_pt["dpt_pseudotime"]
    umap_df["Chon_Catabolic"] = chon_pt["Catabolic_Score"]
    umap_df.to_csv(os.path.join(OUT_SC, "scrna_umap_and_dpt_cache.csv"))
    print("  Saved scrna_umap_and_dpt_cache.csv:", umap_df.shape)


def _parse_pdb_heavy_coords(pdb_path):
    coords = []
    with open(pdb_path, "r") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip() or line[12:16].strip()[0]
                if el.upper() == "H":
                    continue
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords, dtype=float)


def export_docking_min_dist_matrix():
    print("\n=== 2. Computing Exact Heavy-Atom Contact Matrix Across Canonical ZIP8 Pore Residues ===")
    parser = PDBParser(QUIET=True)
    rec = parser.get_structure("rec", os.path.join(DOCK_DIR, "SLC39A8_TM_core.pdb"))
    canon_res = [310, 311, 314, 315, 318, 343, 344, 347, 348, 351, 369, 410, 414]
    res_atoms = {}
    res_labels = {}
    for r in rec[0].get_residues():
        rnum = r.id[1]
        if rnum in canon_res:
            res_atoms[rnum] = [a.get_coord() for a in r.get_atoms() if a.element != "H"]
            res_labels[rnum] = f"{r.resname.capitalize()}{rnum}"

    inter_df = pd.read_csv(os.path.join(DOCK_DIR, "slc39a8_3d_interactions.csv"))
    rows = []
    for _, row in inter_df.iterrows():
        safename = row["SafeName"]
        pdb_path = os.path.join(DOCK_DIR, "plip", f"{safename}_mode1.pdb")
        if not os.path.exists(pdb_path):
            continue
        lcoords = _parse_pdb_heavy_coords(pdb_path)
        drow = {
            "Name": row["Name"],
            "Category": row["Category"],
            "Vina_Affinity_kcal": row["Vina_Affinity_kcal"],
            "QED": row["QED"],
        }
        for rnum in canon_res:
            rcoords = np.array(res_atoms[rnum])
            dists = np.linalg.norm(lcoords[:, None, :] - rcoords[None, :, :], axis=-1)
            drow[res_labels[rnum]] = round(float(dists.min()), 2)
        rows.append(drow)
    mat_df = pd.DataFrame(rows)
    out_path = os.path.join(DOCK_DIR, "slc39a8_pore_residue_distances.csv")
    mat_df.to_csv(out_path, index=False)
    print("  Saved", out_path, mat_df.shape)
    print(mat_df.head(8).to_string(index=False))


def inspect_loci_for_locuscompare():
    print("\n=== 3. Checking GWAS-eQTL Locus Overlap for LocusCompare Panels ===")
    pairs = [
        ("NFIC_Blood_KOA", os.path.join(LOCI_DIR, "NFIC_Blood.tsv.gz"), os.path.join(LOCI_DIR, "NFIC_KOA.tsv.gz")),
        ("NFIC_Mono_RA_Multi", os.path.join(LOCI_DIR, "NFIC_Mono.tsv.gz"), os.path.join(OPTA_DIR, "NFIC_RA_Ishigaki_Multi.tsv.gz")),
        ("SLC39A8_Blood_KOA", os.path.join(LOCI_DIR, "SLC39A8_Blood.tsv.gz"), os.path.join(LOCI_DIR, "SLC39A8_KOA.tsv.gz")),
        ("SLC39A8_MacroIFNg_KOA", os.path.join(LOCI_DIR, "SLC39A8_MacroIFNg.tsv.gz"), os.path.join(LOCI_DIR, "SLC39A8_KOA.tsv.gz")),
    ]
    for label, eq_f, gw_f in pairs:
        eq = pd.read_csv(eq_f, sep="\t")
        gw = pd.read_csv(gw_f, sep="\t")
        print(f"  {label}: eq_cols={list(eq.columns)}, gw_cols={list(gw.columns)}")
        key = "rsid" if ("rsid" in eq.columns and "rsid" in gw.columns) else "variant"
        m = eq.merge(gw, on=key, suffixes=("_eq", "_gw")) if key in eq.columns and key in gw.columns else pd.DataFrame()
        print(f"    overlap on {key}: {len(m)} SNPs")


if __name__ == "__main__":
    export_scrna_cache()
    export_docking_min_dist_matrix()
    inspect_loci_for_locuscompare()
