import os
import pandas as pd
import numpy as np
from scipy import stats

ROOT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
OUT_TXT = os.path.join(ROOT, "verified_manuscript_stats_summary.txt")

lines = []
def log(txt=""):
    print(txt)
    lines.append(str(txt))

log("=== 1. STAGE 1 COHORT COUNTS ===")
for fn, col in [
    ("stage1/discovery_microarray_meta.csv", "group"),
    ("stage1/discovery_gse89408_meta.csv", "group_detail"),
    ("stage1/val_ra_gse77298_meta.csv", "group"),
    ("stage1/val_oa_gse82107_meta.csv", "group"),
    ("stage1/val_cart_gse114007_meta.csv", "group"),
]:
    df = pd.read_csv(os.path.join(ROOT, fn))
    log(f"{fn} (total={len(df)}): {df[col].value_counts().to_dict()}")
    if "cohort" in df.columns:
        log(f"  by cohort+group: {df.groupby(['cohort', col]).size().to_dict()}")
    if "platform" in df.columns:
        log(f"  by platform+group: {df.groupby(['platform', col]).size().to_dict()}")

for fn in ["stage1/discovery_microarray_expr.csv.gz", "stage1/discovery_gse89408_expr.csv.gz",
           "stage1/val_ra_gse77298_expr.csv.gz", "stage1/val_oa_gse82107_expr.csv.gz", "stage1/val_cart_gse114007_expr.csv.gz"]:
    df = pd.read_csv(os.path.join(ROOT, fn), index_col=0, usecols=[0, 1])
    log(f"  genes in {fn}: {len(df)}")

log("\n=== 2. STAGE 2 CONCORDANT IMMUNE CELLS & KOA SUBTYPES ===")
s2 = pd.read_csv(os.path.join(ROOT, "stage2/stage2_concordant_immune_cells.csv"))
log(s2[s2["Shared_Core"]].to_string(index=False))
sub = pd.read_csv(os.path.join(ROOT, "stage2/GSE89408_oa_subtypes.csv"))
log("\nGSE89408 OA Subtypes summary:")
log(sub.groupby("KOA_Subtype")[["Mean_Shared_Immune_Score", "MMP13", "MMP3", "IL6", "TNF", "CCL2", "CD68", "SPP1"]].agg(["count", "mean", "std"]).round(3).to_string())
hi = sub[sub["KOA_Subtype"] == "High_Inflam_RA_like_KOA"]
lo = sub[sub["KOA_Subtype"] == "Low_Inflam_KOA"]
for c in ["Mean_Shared_Immune_Score", "MMP13", "MMP3", "IL6", "TNF", "CCL2", "CD68", "SPP1"]:
    _, p = stats.mannwhitneyu(hi[c], lo[c], alternative="two-sided")
    log(f"  MWU {c}: High={hi[c].mean():.3f}, Low={lo[c].mean():.3f}, P={p:.4g}")

log("\n=== 3. STAGE 3 ML, TFs & PATHWAYS ===")
cand = pd.read_csv(os.path.join(ROOT, "stage3/candidate_set_1.csv"), index_col=0)
log(f"Candidate_Set_1 genes: {len(cand)}")
for g in ["NFIC", "SLC39A8", "PRDM14", "TLR4", "S100A9", "TFRC", "SELL", "CSF1", "TCF7L1", "SPP1", "MMP1"]:
    if g in cand.index:
        log(f"  {g}: {cand.loc[g].to_dict()}")
ml = pd.read_csv(os.path.join(ROOT, "stage3/stage3_ml_feature_selection.csv"))
core = ml[(ml["RRA_PValue"] < 0.05) | (ml["Selected_Count"] >= 3)]
log(f"Core Hub Genes: {len(core)}, RRA<0.05: {(ml['RRA_PValue'] < 0.05).sum()}")
log(core.sort_values("RRA_PValue").head(20).round(4).to_string(index=False))
tfs = pd.read_csv(os.path.join(ROOT, "stage3/stage3_master_tf_regulons.csv"))
log("\nConcordant Master TFs:")
log(tfs[tfs["Concordant_Master_TF"]].round(4).to_string(index=False))
pw = pd.read_csv(os.path.join(ROOT, "stage3/stage3_pathway_enrichment.csv"))
log("\nTop 15 Pathway Enrichment:")
log(pw.sort_values("adjP").head(15).round(4).to_string(index=False))

log("\n=== 4. SINGLE-CELL STATS ===")
log("Proportions:")
log(pd.read_csv(os.path.join(ROOT, "scrna/scrna_synovium_cell_proportions.csv")).round(3).to_string(index=False))
sc_umap = pd.read_csv(os.path.join(ROOT, "scrna/scrna_umap_and_dpt_cache.csv"))
log("scRNA Tissue x CellType Counts:")
log(sc_umap.groupby(["tissue", "cell_type"]).size().to_string())
log("Functional Scores:")
log(pd.read_csv(os.path.join(ROOT, "scrna/scrna_functional_scores.csv")).round(3).to_string(index=False))
sc_z = pd.read_csv(os.path.join(ROOT, "scrna/scrna_core_genes_by_celltype.csv"), index_col=0)
sc_z_norm = (sc_z.sub(sc_z.mean(axis=1), axis=0)).div(sc_z.std(axis=1) + 1e-8, axis=0)
log("scRNA Key Gene Cell-Type Z-scores:")
log(sc_z_norm.loc[[g for g in ["SLC39A8", "NFIC", "S100A9", "TFRC", "SELL", "TLR4", "MMP13"] if g in sc_z_norm.index]].round(3).to_string())
log("Pseudotime Correlations:")
log(pd.read_csv(os.path.join(ROOT, "scrna/scrna_pseudotime_correlations.csv")).round(4).to_string(index=False))
ccc = pd.read_csv(os.path.join(ROOT, "scrna/scrna_cell_cell_communication.csv"))
log("Top 10 Damaged_Chondrocyte LR:")
log(ccc[(ccc["Receiver"] == "Damaged_Chondrocyte") & (ccc["Lig_In_CandSet1"])].head(10).round(3).to_string(index=False))

log("\n=== 5. STAGE 4 & OPTION A GENETIC CAUSALITY ===")
log("RA -> KOA MR:")
log(pd.read_csv(os.path.join(ROOT, "stage4/ra_to_koa_mr_results.csv")).round(4).to_string(index=False))
ra_ivs = pd.read_csv(os.path.join(ROOT, "stage4/ra_to_koa_harmonized_ivs.csv"))
log(f"RA -> KOA IVs N={len(ra_ivs)}, mean F={ra_ivs['F_stat'].mean():.2f}")
log("KOA -> RA Reverse MR:")
log(pd.read_csv(os.path.join(ROOT, "option_a/koa_to_ra_reverse_mr.csv")).round(4).to_string(index=False))
koa_ivs = pd.read_csv(os.path.join(ROOT, "option_a/koa_to_ra_harmonized_ivs.csv"))
log(f"KOA -> RA Harmonized IVs N={len(koa_ivs)}, mean F={koa_ivs['F_stat'].mean():.2f}")
log("Immune -> Disease MR:")
log(pd.read_csv(os.path.join(ROOT, "stage4/stage4_immune_to_disease_mr.csv")).round(4).to_string(index=False))
log("Stage 4 SMR + Coloc Top (F > 10):")
log(pd.read_csv(os.path.join(ROOT, "stage4/stage4_smr_heidi_top.csv")).round(4).to_string(index=False))
log("Stage 4 SuSiE-CS eQTL MR:")
log(pd.read_csv(os.path.join(ROOT, "stage4/susie_cs_eqtl_mr_results.csv")).round(4).to_string(index=False))
log("Option A Full Replication & Steiger:")
log(pd.read_csv(os.path.join(ROOT, "option_a/option_a_replication_and_steiger.csv")).round(5).to_string(index=False))

log("\n=== 6. OPTION A TRAJECTORY, CORRELATIONS, PRIORITY & NOVELTY ===")
log("GSE89408 Progression:")
log(pd.read_csv(os.path.join(ROOT, "option_a/option_a_gse89408_progression.csv")).round(3).to_string(index=False))
log("Immune Correlations:")
log(pd.read_csv(os.path.join(ROOT, "option_a/option_a_immune_correlations.csv")).round(4).to_string())
log("Cartilage ECM Correlations:")
log(pd.read_csv(os.path.join(ROOT, "option_a/option_a_cartilage_ecm_correlations.csv")).round(4).to_string())
log("Stage 5 External Validation (Option A & core genes):")
ev = pd.read_csv(os.path.join(ROOT, "stage5/stage5_external_gene_validation.csv"))
log(ev[ev["Gene"].isin(["NFIC", "SLC39A8", "PRDM14", "TLR4", "S100A9", "TFRC", "SELL", "CSF1", "TCF7L1", "SPP1"])].round(4).to_string(index=False))
log("Stage 5 Composite Priority Top 15:")
log(pd.read_csv(os.path.join(ROOT, "stage5/stage5_composite_priority_ranking.csv")).head(15).round(4).to_string(index=False))
log("Stage 5 Literature Novelty Audit:")
log(pd.read_csv(os.path.join(ROOT, "stage5/stage5_literature_novelty_audit.csv")).to_string(index=False))
log("Stage 5 Axes Literature Audit:")
log(pd.read_csv(os.path.join(ROOT, "stage5/stage5_axes_literature_audit.csv")).to_string(index=False))

log("\n=== 7. STRUCTURAL & VINA VIRTUAL SCREENING ===")
log(pd.read_csv(os.path.join(ROOT, "option_a/option_a_structural_summary.csv")).round(2).to_string(index=False))
vina = pd.read_csv(os.path.join(ROOT, "docking/slc39a8_vina_screening_results.csv"))
log(f"Total compounds docked: {len(vina)}")
log(vina.head(20).round(3).to_string(index=False))
log("Controls in Vina:")
log(vina[vina["Name"].isin(["Doxycycline", "TPEN", "D-penicillamine", "Clioquinol", "Deferiprone", "Trientine"])].round(3).to_string(index=False))
log("3D Interaction Summary:")
log(pd.read_csv(os.path.join(ROOT, "docking/slc39a8_3d_interactions.csv")).round(3).to_string(index=False))

with open(OUT_TXT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print("\nSaved complete verification log to:", OUT_TXT)
