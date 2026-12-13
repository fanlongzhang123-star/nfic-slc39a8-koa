import os
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"
S2_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage2"
S3_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage3"
REF_DIR = r"d:\Antigravity-------01\ra_koa_study\data\references"
FIG_DIR = r"d:\Antigravity-------01\ra_koa_study\figures"

# Load Bulk Data
expr_rna = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_expr.csv.gz"), index_col=0)
meta_rna = pd.read_csv(os.path.join(S1_DIR, "discovery_gse89408_meta.csv")).set_index("GSM")
expr_mic = pd.read_csv(os.path.join(S1_DIR, "discovery_microarray_expr.csv.gz"), index_col=0)
meta_mic = pd.read_csv(os.path.join(S1_DIR, "discovery_microarray_meta.csv")).set_index("GSM")
expr_cart_raw = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_expr.csv.gz"), index_col=0)
meta_cart = pd.read_csv(os.path.join(S1_DIR, "val_cart_gse114007_meta.csv")).set_index("GSM")
# Apply unsupervised ComBat (no group labels) for GSE114007 sequencing platform adjustment
from stage1_preprocess import combat_batch_correct
expr_cart = combat_batch_correct(expr_cart_raw, batch=meta_cart.loc[expr_cart_raw.columns, "platform"].values, group=None)

ssg_rna = pd.read_csv(os.path.join(S2_DIR, "GSE89408_ssgsea.csv"), index_col=0)
oa_sub_rna = pd.read_csv(os.path.join(S2_DIR, "GSE89408_oa_subtypes.csv")).set_index("GSM")
conc = pd.read_csv(os.path.join(S2_DIR, "stage2_concordant_immune_cells.csv"))
shared_cells = conc[(conc["Algorithm"] == "ssGSEA") & (conc["Shared_Core"]) & (conc["Micro_Rho"] > 0)]["CellType"].tolist()

cand_df = pd.read_csv(os.path.join(S3_DIR, "candidate_set_1.csv"), index_col=0)
ml_df = pd.read_csv(os.path.join(S3_DIR, "stage3_ml_feature_selection.csv"), index_col=0)
cand_genes = set(cand_df.index)
core_hub = ml_df[(ml_df["RRA_PValue"] < 0.05) | (ml_df["Selected_Count"] >= 3)].index.tolist()

# === 1. Pathway Enrichment (GO BP, KEGG, Reactome) on Candidate_Set_1 ===
print("=== Pathway Enrichment on Candidate_Set_1 (n=289) ===")
bg_genes = set(expr_rna.index)
enrich_rows = []
for lib_name in ["KEGG_2021_Human", "GO_Biological_Process_2023", "Reactome_2022"]:
    with open(os.path.join(REF_DIR, f"{lib_name}.json"), "r", encoding="utf-8") as f:
        lib = json.load(f)
    tmp = []
    N = len(bg_genes)
    K = len(cand_genes & bg_genes)
    for term, genes in lib.items():
        gset = set(genes) & bg_genes
        if len(gset) < 10 or len(gset) > 500:
            continue
        hit = cand_genes & gset
        if len(hit) < 3:
            continue
        pval = stats.hypergeom.sf(len(hit) - 1, N, len(gset), K)
        tmp.append({
            "Library": lib_name,
            "Term": term,
            "Overlap": f"{len(hit)}/{len(gset)}",
            "HitCount": len(hit),
            "SetSize": len(gset),
            "OddsRatio": (len(hit) / K) / (len(gset) / N),
            "PValue": pval,
            "Genes": ";".join(sorted(hit)),
        })
    tdf = pd.DataFrame(tmp)
    if not tdf.empty:
        tdf["adjP"] = multipletests(tdf["PValue"], method="fdr_bh")[1]
        enrich_rows.append(tdf.sort_values("PValue").head(20))
enrich_df = pd.concat(enrich_rows, ignore_index=True)
enrich_df.to_csv(os.path.join(S3_DIR, "stage3_pathway_enrichment.csv"), index=False)
print(enrich_df[enrich_df["Library"] == "KEGG_2021_Human"][["Term", "Overlap", "adjP"]].head(10).to_string(index=False))

# === 2. TF Regulon Activity (DoRothEA A/B/C + TRRUST + ChEA Enrichment) ===
print("\n=== Upstream Master TF Inference ===")
dor = pd.read_csv(os.path.join(REF_DIR, "OmniPath_DoRothEA.tsv"), sep="\t")
# Build signed regulon dict: TF -> list of (target, sign)
dor["sign"] = np.where(dor["is_inhibition"] == 1, -1.0, 1.0)
tf_regulons = {}
for tf, grp in dor.groupby("source_genesymbol"):
    targets = grp.groupby("target_genesymbol")["sign"].mean().to_dict()
    if len(targets) >= 10:
        tf_regulons[tf] = targets

def compute_tf_activity(expr_df, regulons):
    # Z-score genes across samples first
    Z = (expr_df - expr_df.mean(axis=1).values[:, None]) / (expr_df.std(axis=1).values[:, None] + 1e-8)
    gene_idx = set(Z.index)
    scores = {}
    for tf, tdict in regulons.items():
        hits = [g for g in tdict if g in gene_idx]
        if len(hits) < 8:
            continue
        w = np.array([tdict[g] for g in hits])
        scores[tf] = (Z.loc[hits].values * w[:, None]).mean(axis=0)
    return pd.DataFrame(scores, index=expr_df.columns).T  # TFs x samples

tf_act_rna = compute_tf_activity(expr_rna, tf_regulons)
tf_act_mic = compute_tf_activity(expr_mic, tf_regulons)

# Compare TF activity: RA vs Normal, High-Inflam vs Low-Inflam KOA, and correlation with Macrophages M1 / mean shared immune
common_tfs = tf_act_rna.index.intersection(tf_act_mic.index)
rna_norm = meta_rna[meta_rna["group"] == "Normal"].index
rna_ra = meta_rna[meta_rna["group"] == "RA"].index
rna_oa_hi = oa_sub_rna[oa_sub_rna["KOA_Subtype"] == "High_Inflam_RA_like_KOA"].index
rna_oa_lo = oa_sub_rna[oa_sub_rna["KOA_Subtype"] == "Low_Inflam_KOA"].index
mic_norm = meta_mic[meta_mic["group"] == "Normal"].index
mic_ra = meta_mic[meta_mic["group"] == "RA"].index
mic_oa = meta_mic[meta_mic["group"] == "OA"].index

mean_imm_rna = ssg_rna.loc[expr_rna.columns, shared_cells].mean(axis=1)

with open(os.path.join(REF_DIR, "TRRUST_Transcription_Factors_2019.json"), "r", encoding="utf-8") as f:
    trrust_raw = json.load(f)
# Group TRRUST human TFs
trrust_sets = {}
for k, v in trrust_raw.items():
    if k.endswith(" human"):
        tf_name = k.split(" ")[0]
        trrust_sets.setdefault(tf_name, set()).update(v)

tf_rows = []
for tf in common_tfs:
    # Activity differences
    r_ra_diff = tf_act_rna.loc[tf, rna_ra].mean() - tf_act_rna.loc[tf, rna_norm].mean()
    _, p_r_ra = stats.mannwhitneyu(tf_act_rna.loc[tf, rna_ra], tf_act_rna.loc[tf, rna_norm])
    r_koa_diff = tf_act_rna.loc[tf, rna_oa_hi].mean() - tf_act_rna.loc[tf, rna_oa_lo].mean()
    _, p_r_koa = stats.mannwhitneyu(tf_act_rna.loc[tf, rna_oa_hi], tf_act_rna.loc[tf, rna_oa_lo])

    m_ra_diff = tf_act_mic.loc[tf, mic_ra].mean() - tf_act_mic.loc[tf, mic_norm].mean()
    _, p_m_ra = stats.mannwhitneyu(tf_act_mic.loc[tf, mic_ra], tf_act_mic.loc[tf, mic_norm])
    m_oa_diff = tf_act_mic.loc[tf, mic_oa].mean() - tf_act_mic.loc[tf, mic_norm].mean()
    _, p_m_oa = stats.mannwhitneyu(tf_act_mic.loc[tf, mic_oa], tf_act_mic.loc[tf, mic_norm])

    imm_r, imm_p = stats.pearsonr(tf_act_rna.loc[tf], mean_imm_rna)

    # Target overlap with Candidate_Set_1 & Core_Hub_Genes (DoRothEA + TRRUST)
    dor_targets = set(tf_regulons[tf].keys()) & bg_genes
    trr_targets = trrust_sets.get(tf, set()) & bg_genes
    all_targets = dor_targets | trr_targets
    cand_hits = cand_genes & all_targets
    core_hits = set(core_hub) & all_targets
    p_enrich = stats.hypergeom.sf(len(cand_hits) - 1, len(bg_genes), max(len(all_targets), 1), len(cand_genes)) if len(cand_hits) > 0 else 1.0

    # TF own mRNA differential expression if present
    tf_expr_ra_fc = (expr_rna.loc[tf, rna_ra].mean() - expr_rna.loc[tf, rna_norm].mean()) if tf in expr_rna.index else np.nan
    tf_expr_hi_fc = (expr_rna.loc[tf, rna_oa_hi].mean() - expr_rna.loc[tf, rna_oa_lo].mean()) if tf in expr_rna.index else np.nan

    tf_rows.append({
        "TF": tf,
        "RNA_RA_ActDiff": r_ra_diff,
        "RNA_RA_P": p_r_ra,
        "RNA_HighVsLowKOA_ActDiff": r_koa_diff,
        "RNA_KOA_P": p_r_koa,
        "Micro_RA_ActDiff": m_ra_diff,
        "Micro_RA_P": p_m_ra,
        "Micro_OA_ActDiff": m_oa_diff,
        "Micro_OA_P": p_m_oa,
        "Corr_Immune": imm_r,
        "TF_mRNA_RA_log2FC": tf_expr_ra_fc,
        "TF_mRNA_KOA_log2FC": tf_expr_hi_fc,
        "Regulon_Size": len(all_targets),
        "Cand_Hits": len(cand_hits),
        "Core_Hub_Hits": len(core_hits),
        "Core_Hub_Targets": ";".join(sorted(core_hits)),
        "Target_Enrich_P": p_enrich,
        "In_Cand_Set1": tf in cand_genes,
        "In_Core_Hub": tf in core_hub,
        "Expressed_in_Synovium": tf in expr_rna.index,
    })

tf_df = pd.DataFrame(tf_rows)
for col in ["RNA_RA_P", "RNA_KOA_P", "Micro_RA_P", "Micro_OA_P", "Target_Enrich_P"]:
    tf_df[col.replace("_P", "_FDR")] = multipletests(tf_df[col], method="fdr_bh")[1]

# Concordant Master TFs: require TF itself is expressed in synovium (removes embryonic/unexpressed artifacts like PRDM14/WT1),
# same activity direction across RNA RA, RNA High-Inflam KOA, Micro RA, Micro OA, |Corr_Immune| > 0.55, and Target_Enrich_P < 0.05
tf_df["Concordant_Master_TF"] = (
    tf_df["Expressed_in_Synovium"] &
    (np.sign(tf_df["RNA_RA_ActDiff"]) == np.sign(tf_df["RNA_HighVsLowKOA_ActDiff"])) &
    (np.sign(tf_df["RNA_RA_ActDiff"]) == np.sign(tf_df["Micro_RA_ActDiff"])) &
    (np.sign(tf_df["RNA_RA_ActDiff"]) == np.sign(tf_df["Micro_OA_ActDiff"])) &
    (tf_df["RNA_RA_FDR"] < 0.05) &
    (tf_df["RNA_KOA_FDR"] < 0.05) &
    (tf_df["Micro_RA_FDR"] < 0.05) &
    (tf_df["Corr_Immune"].abs() > 0.55) &
    (tf_df["Target_Enrich_P"] < 0.05)
)
tf_df["TF_Priority_Score"] = (
    tf_df["Corr_Immune"].abs() * 2.0 +
    (-np.log10(tf_df["Target_Enrich_P"].clip(lower=1e-12))) * 0.3 +
    tf_df["Core_Hub_Hits"] * 0.4 +
    tf_df["In_Cand_Set1"].astype(float) * 1.5
)
tf_df = tf_df.sort_values(["Concordant_Master_TF", "TF_Priority_Score"], ascending=[False, False])
tf_df.to_csv(os.path.join(S3_DIR, "stage3_master_tf_regulons.csv"), index=False)

print("\nTop Concordant Master TFs:")
print(tf_df[tf_df["Concordant_Master_TF"]].head(15)[
    ["TF", "RNA_RA_ActDiff", "RNA_HighVsLowKOA_ActDiff", "Corr_Immune", "Cand_Hits", "Core_Hub_Hits", "Core_Hub_Targets", "Target_Enrich_P", "In_Cand_Set1"]
].round(3).to_string(index=False))

# === 3. NicheNet-style Ligand-Receptor-TF-Cartilage Axis ===
print("\n=== Cross-Tissue Ligand-Receptor -> Chondrocyte Catabolism Inference ===")
lr_df = pd.read_csv(os.path.join(REF_DIR, "OmniPath_LR.tsv"), sep="\t")
lr_df = lr_df[lr_df["curation_effort"] >= 2].copy()

# Sender Ligands: significantly upregulated in BOTH RA synovium and High-Inflam KOA synovium (or in Candidate_Set_1)
# Check mean expression in GSE89408 RA vs Normal and High-Inflam KOA vs Low-Inflam KOA
cart_norm = meta_cart[meta_cart["group"] == "Normal"].index
cart_oa = meta_cart[meta_cart["group"] == "OA"].index

# Cartilage degradation / catabolism signature genes in GSE114007
catabolic_targets = ["MMP13", "MMP3", "MMP1", "ADAMTS5", "ADAMTS4", "COL10A1", "PTGS2", "IL6", "CCL2", "NOS2"]
catabolic_present = [g for g in catabolic_targets if g in expr_cart.index]
cat_score_cart = expr_cart.loc[catabolic_present].mean(axis=0)

ligands_in_lr = set(lr_df["source_genesymbol"]) & set(expr_rna.index)
receptors_in_lr = set(lr_df["target_genesymbol"]) & set(expr_cart.index)

lr_sub = lr_df[lr_df["source_genesymbol"].isin(ligands_in_lr) & lr_df["target_genesymbol"].isin(receptors_in_lr)].copy()

axis_rows = []
for _, row in lr_sub.iterrows():
    lig = row["source_genesymbol"]
    rec = row["target_genesymbol"]
    # Ligand synovium stats (RA & High-Inflam KOA & Immune corr)
    lig_ra_fc = expr_rna.loc[lig, rna_ra].mean() - expr_rna.loc[lig, rna_norm].mean()
    lig_hi_fc = expr_rna.loc[lig, rna_oa_hi].mean() - expr_rna.loc[lig, rna_oa_lo].mean()
    if lig_ra_fc < 0.585 or lig_hi_fc < 0.35:
        continue
    lig_imm_r = stats.pearsonr(expr_rna.loc[lig], mean_imm_rna)[0]
    if lig_imm_r < 0.40:
        continue
    # Receptor in KOA cartilage (GSE114007): expressed & correlated with cartilage catabolic program or upregulated in OA cartilage
    rec_mean_oa = expr_cart.loc[rec, cart_oa].mean()
    if rec_mean_oa < 2.0:  # ensure receptor is actually expressed in knee cartilage
        continue
    rec_fc_cart = rec_mean_oa - expr_cart.loc[rec, cart_norm].mean()
    rec_cat_r, rec_cat_p = stats.pearsonr(expr_cart.loc[rec], cat_score_cart)

    # Downstream TFs regulated or shared in DoRothEA/LR signaling (direct or 1-hop)
    axis_rows.append({
        "Ligand_Synovium": lig,
        "Receptor_Cartilage": rec,
        "Lig_In_CandSet1": lig in cand_genes,
        "Lig_In_CoreHub": lig in core_hub,
        "Lig_RA_log2FC": lig_ra_fc,
        "Lig_HighKOA_log2FC": lig_hi_fc,
        "Lig_Immune_r": lig_imm_r,
        "Rec_Cartilage_OA_Mean": rec_mean_oa,
        "Rec_Cartilage_OA_log2FC": rec_fc_cart,
        "Rec_Catabolism_r": rec_cat_r,
        "Rec_Catabolism_P": rec_cat_p,
        "Curation_Effort": row["curation_effort"],
        "Sources": row["sources"],
    })

lr_axes = pd.DataFrame(axis_rows).drop_duplicates(subset=["Ligand_Synovium", "Receptor_Cartilage"])
if not lr_axes.empty:
    lr_axes["Axis_Score"] = (
        lr_axes["Lig_Immune_r"] * 1.5 +
        lr_axes["Lig_HighKOA_log2FC"].clip(upper=3.0) * 0.5 +
        lr_axes["Rec_Catabolism_r"].clip(lower=0) * 1.5 +
        lr_axes["Lig_In_CandSet1"].astype(float) * 1.0 +
        lr_axes["Lig_In_CoreHub"].astype(float) * 1.5
    )
    lr_axes = lr_axes.sort_values("Axis_Score", ascending=False)
lr_axes.to_csv(os.path.join(S3_DIR, "stage3_lr_cartilage_axes.csv"), index=False)
print("Top Synovial-Ligand -> Cartilage-Receptor Axes:")
print(lr_axes.head(20)[
    ["Ligand_Synovium", "Receptor_Cartilage", "Lig_RA_log2FC", "Lig_HighKOA_log2FC", "Lig_Immune_r", "Rec_Cartilage_OA_log2FC", "Rec_Catabolism_r", "Lig_In_CandSet1", "Lig_In_CoreHub"]
].round(3).to_string(index=False))

# === Plot Stage 3 Upstream Regulators Figure ===
fig, axes = plt.subplots(1, 2, figsize=(15, 6.5))

top_tfs = tf_df[tf_df["Concordant_Master_TF"]].head(15).iloc[::-1]
y_pos = np.arange(len(top_tfs))
axes[0].barh(y_pos - 0.18, top_tfs["RNA_RA_ActDiff"], height=0.35, color="#d62728", label="RA vs Normal")
axes[0].barh(y_pos + 0.18, top_tfs["RNA_HighVsLowKOA_ActDiff"], height=0.35, color="#ff7f0e", label="High- vs Low-Inflam KOA")
axes[0].set_yticks(y_pos)
axes[0].set_yticklabels([f"{t} (hits={h})" for t, h in zip(top_tfs["TF"], top_tfs["Cand_Hits"])], fontsize=8.5)
axes[0].axvline(0, color="k", lw=0.8)
axes[0].set_xlabel("DoRothEA TF Regulon Activity Difference")
axes[0].set_title("A. Concordant Master TFs Driving RA & High-Inflam KOA", fontweight="bold")
axes[0].legend(fontsize=8)
axes[0].grid(axis="x", alpha=0.25)

top_lr = lr_axes.head(15).iloc[::-1]
labels_lr = [f"{r['Ligand_Synovium']} -> {r['Receptor_Cartilage']}" for _, r in top_lr.iterrows()]
sc = axes[1].scatter(top_lr["Lig_Immune_r"], np.arange(len(top_lr)),
                     s=top_lr["Lig_HighKOA_log2FC"].clip(lower=0.3) * 110,
                     c=top_lr["Rec_Catabolism_r"], cmap="YlOrRd", edgecolors="k", linewidths=0.6)
axes[1].set_yticks(np.arange(len(top_lr)))
axes[1].set_yticklabels(labels_lr, fontsize=8.5)
axes[1].set_xlabel("Synovial Ligand - Shared Immune Infiltration Correlation (r)")
axes[1].set_title("B. Top Synovial Ligand -> Cartilage Receptor Axes", fontweight="bold")
cbar = plt.colorbar(sc, ax=axes[1])
cbar.set_label("Receptor - Cartilage Catabolism (r)")
axes[1].grid(alpha=0.25)

plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig4_stage3_upstream_regulators.png"), dpi=200, bbox_inches="tight")
plt.close()
print("\nSaved fig4_stage3_upstream_regulators.png successfully.")
