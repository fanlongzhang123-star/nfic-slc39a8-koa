
import sys, os, gzip
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
import scanpy as sc, anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

D = "data/scrna/GSE104782"
MAT = os.path.join(D, "GSE104782_allcells_UMI_count.txt.gz")
BC = os.path.join(D, "GSE104782_all_processed_data_barcode.txt.gz")

bc = pd.read_csv(BC, sep="\t")
cells = bc["cell"].astype(str).tolist()
print("barcodes", len(cells))

with gzip.open(MAT, "rt", encoding="utf-8", errors="ignore") as fh:
    head = fh.readline().rstrip("\n").split("\t")
print("matrix header n=", len(head), "first:", head[:4])

df = pd.read_csv(MAT, sep="\t", index_col=0, compression="gzip")
print("raw shape", df.shape)
if df.shape[0] > df.shape[1]:
    df = df.T
common = [c for c in cells if c in df.index]
print("matching cells", len(common), "of", len(cells))
df = df.loc[common]

adata = ad.AnnData(df.astype("float32"))
adata.obs["donor"] = [c.split("_")[0] for c in adata.obs_names]
adata.obs["sample"] = bc.set_index("cell").loc[adata.obs_names, "processed_file"].values
adata.var_names_make_unique()
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
print("after QC", adata.shape)
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
adata = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=30, svd_solver="arpack")
sc.external.pp.harmony_integrate(adata, "donor")
sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_pca_harmony", random_state=42)
sc.tl.leiden(adata, resolution=0.5, key_added="leiden", random_state=42)
sc.tl.umap(adata, random_state=42)

markers = ["COL2A1","ACAN","COL1A1","COL1A2","MMP13","MMP3","ADAMTS5","SOX9","SLC39A8","NFIC","MKI67","PTPRC"]
raw = adata.raw.to_adata()
avail = [m for m in markers if m in raw.var_names]
expr = pd.DataFrame(raw[:, avail].X.toarray(), index=raw.obs_names, columns=avail)
cluster_mean = expr.groupby(adata.obs["leiden"].values).mean()

cat = [g for g in ["MMP13","MMP3","ADAMTS5"] if g in expr.columns]
ana = [g for g in ["COL2A1","ACAN","SOX9"] if g in expr.columns]
z = (expr - expr.mean()) / (expr.std() + 1e-8)
adata.obs["catabolic_score"] = z[cat].mean(axis=1).values
adata.obs["anabolic_score"] = z[ana].mean(axis=1).values
adata.obs["SLC39A8"] = expr["SLC39A8"].values if "SLC39A8" in expr else np.nan
adata.obs["NFIC"] = expr["NFIC"].values if "NFIC" in expr else np.nan

donors = sorted(adata.obs["donor"].unique())
print("donors:", donors, adata.obs["donor"].value_counts().to_dict())

out = {
    "n_cells": int(adata.n_obs), "n_donors": len(donors),
    "cells_per_donor": adata.obs["donor"].value_counts().to_dict(),
    "slc39a8_per_donor": adata.obs.groupby("donor")["SLC39A8"].mean().round(3).to_dict(),
    "nfic_per_donor": adata.obs.groupby("donor")["NFIC"].mean().round(3).to_dict(),
    "corr_slc_catabolic": float(pd.Series(adata.obs["SLC39A8"]).corr(pd.Series(adata.obs["catabolic_score"]), method="spearman")),
    "corr_nfic_catabolic": float(pd.Series(adata.obs["NFIC"]).corr(pd.Series(adata.obs["catabolic_score"]), method="spearman")),
    "cluster_marker_means": cluster_mean.round(3).to_dict(),
}
import json
json.dump(out, open("results/scrna/gse104782_multidonor_summary.json", "w"), indent=1, ensure_ascii=False)
adata.obs[["donor","sample","leiden","SLC39A8","NFIC","catabolic_score","anabolic_score"]].to_csv("results/scrna/gse104782_multidonor_cells.csv")
pd.DataFrame({"UMAP_1": adata.obsm["X_umap"][:, 0], "UMAP_2": adata.obsm["X_umap"][:, 1],
              "donor": adata.obs["donor"].values, "leiden": adata.obs["leiden"].values}).to_csv(
    "results/scrna/gse104782_multidonor_umap.csv", index=False)
print(json.dumps({k: v for k, v in out.items() if k != "cluster_marker_means"}, ensure_ascii=False, indent=1))

# figure
fig, axes = plt.subplots(2, 3, figsize=(18.2, 10.6))
axes = axes.ravel()
pal = sns.color_palette("Set2", len(donors))
dmap = dict(zip(donors, pal))
for d_ in donors:
    m = (adata.obs["donor"] == d_).values
    axes[0].scatter(adata.obsm["X_umap"][m, 0], adata.obsm["X_umap"][m, 1], s=3, color=dmap[d_], label=f"{d_} (n={m.sum()})", rasterized=True)
axes[0].legend(fontsize=7, markerscale=3)
axes[0].set_title(f"A. {adata.n_obs:,} chondrocytes, {len(donors)} donors", loc="left", fontweight="bold")
sc_ = axes[1].scatter(adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1], c=adata.obs["SLC39A8"], s=3, cmap="Reds", rasterized=True)
plt.colorbar(sc_, ax=axes[1], fraction=0.046, label="SLC39A8 (log-norm)")
axes[1].set_title("B. SLC39A8", loc="left", fontweight="bold")
dfp = adata.obs.groupby("donor")[["SLC39A8", "NFIC"]].mean().loc[donors]
dfp.plot(kind="bar", ax=axes[2], color=["#DC2626", "#0F766E"], width=0.7)
axes[2].set_ylabel("mean log-norm expression")
axes[2].set_title("C. Mean expression per donor", loc="left", fontweight="bold")
axes[2].legend(fontsize=7)
for d_ in donors:
    m = (adata.obs["donor"] == d_).values
    axes[3].scatter(adata.obs.loc[m, "SLC39A8"], adata.obs.loc[m, "catabolic_score"], s=4, color=dmap[d_], alpha=0.5, label=d_)
axes[3].set_xlabel("SLC39A8 (log-norm)")
axes[3].set_ylabel("Catabolic score (z)")
axes[3].set_title("D. SLC39A8 vs catabolic score", loc="left", fontweight="bold")
axes[3].text(0.97, 0.95, f"Spearman rho = {out['corr_slc_catabolic']:+.2f}", transform=axes[3].transAxes,
             ha="right", va="top", fontsize=8, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1"))

# E. NFIC vs catabolic score (cited in the main text)
for d_ in donors:
    m = (adata.obs["donor"] == d_).values
    axes[4].scatter(adata.obs.loc[m, "NFIC"], adata.obs.loc[m, "catabolic_score"], s=4,
                    color=dmap[d_], alpha=0.45, label=d_, rasterized=True)
axes[4].set_xlabel("NFIC (log-norm)")
axes[4].set_ylabel("Catabolic score (z)")
axes[4].set_title("E. NFIC vs catabolic score", loc="left", fontweight="bold")
axes[4].text(0.97, 0.95, f"Spearman rho = {out['corr_nfic_catabolic']:+.2f}",
             transform=axes[4].transAxes, ha="right", va="top", fontsize=8,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1"))

# F. Cluster-level mean expression (SLC39A8 and NFIC)
cl = cluster_mean.loc[sorted(cluster_mean.index, key=lambda x: int(x))] if all(
    str(i).isdigit() for i in cluster_mean.index) else cluster_mean
xi = np.arange(len(cl))
axes[5].bar(xi - 0.19, cl["SLC39A8"], width=0.36, color="#DC2626", label="SLC39A8")
axes[5].bar(xi + 0.19, cl["NFIC"], width=0.36, color="#0F766E", label="NFIC")
axes[5].set_xticks(xi)
axes[5].set_xticklabels(cl.index, fontsize=7)
axes[5].set_xlabel("Leiden cluster")
axes[5].set_ylabel("mean log-norm expression")
axes[5].set_title("F. Cluster-level expression", loc="left", fontweight="bold")
axes[5].legend(fontsize=7, frameon=False)
for ax in axes:
    ax.spines[["top","right"]].set_visible(False)
fig.tight_layout(h_pad=2.4, w_pad=2.6)
fig.savefig("supplementary_materials/FigureS10_Multidonor_Cartilage.png", dpi=300, bbox_inches="tight", facecolor="white")
print("saved S10")
