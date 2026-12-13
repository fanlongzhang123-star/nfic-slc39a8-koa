import os
import pandas as pd
import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
SUPP_DIR = os.path.join(ROOT, "supplementary_materials")
os.makedirs(SUPP_DIR, exist_ok=True)
OUT_XLSX = os.path.join(SUPP_DIR, "Supplementary_Tables_S1_to_S25.xlsx")

# Styling presets
HEADER_FILL = PatternFill("solid", fgColor="1E3A8A")
HEADER_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
ZEBRA_FILL = PatternFill("solid", fgColor="F8FAFC")
BODY_FONT = Font(name="Calibri", size=10, color="0F172A")
BOLD_FONT = Font(name="Calibri", size=10, bold=True, color="0F172A")
TITLE_FILL = PatternFill("solid", fgColor="EFF6FF")
THIN_SIDE = Side(style="thin", color="CBD5E1")
BORDER = Border(left=THIN_SIDE, right=THIN_SIDE, top=THIN_SIDE, bottom=THIN_SIDE)


def clean_col_name(df):
    cols = []
    for i, c in enumerate(df.columns):
        if str(c).startswith("Unnamed"):
            cols.append("Feature" if i == 0 else f"Col_{i}")
        else:
            cols.append(str(c))
    df.columns = cols
    return df


def build_unified_metadata():
    dfs = []
    specs = [
        ("stage1/discovery_microarray_meta.csv", "Discovery_Microarray", lambda d: d.assign(Tissue="Synovium", Platform="GPL96", Group_Detail=d["group"])),
        ("stage1/discovery_gse89408_meta.csv", "Discovery_GSE89408", lambda d: d.assign(Tissue="Synovium", Platform="Illumina_RNAseq", cohort="GSE89408", Group_Detail=d["group_detail"])),
        ("stage1/val_ra_gse77298_meta.csv", "Val_GSE77298_RA", lambda d: d.assign(Tissue="Synovium", Platform="GPL570", cohort="GSE77298", Group_Detail=d["group"])),
        ("stage1/val_oa_gse82107_meta.csv", "Val_GSE82107_OA", lambda d: d.assign(Tissue="Synovium", Platform="GPL570", cohort="GSE82107", Group_Detail=d["group"])),
        ("stage1/val_cart_gse114007_meta.csv", "Val_GSE114007_Cart", lambda d: d.assign(Tissue="Cartilage", Platform=d["platform"], cohort="GSE114007", Group_Detail=d["group"])),
    ]
    for rel, role, fn in specs:
        d = pd.read_csv(os.path.join(RES, rel))
        d = fn(d)
        sub = pd.DataFrame({
            "Sample_ID": d["GSM"],
            "Role": role,
            "Cohort": d["cohort"],
            "Tissue": d["Tissue"],
            "Platform": d["Platform"],
            "Group": d["group"],
            "Group_Detail": d["Group_Detail"],
            "Title": d["title"],
        })
        dfs.append(sub)
    return pd.concat(dfs, ignore_index=True)


def build_oa_subtypes():
    d1 = pd.read_csv(os.path.join(RES, "stage2/GSE89408_oa_subtypes.csv"))
    d1.insert(0, "Cohort", "GSE89408_RNAseq")
    d2 = pd.read_csv(os.path.join(RES, "stage2/Microarray_oa_subtypes.csv"))
    d2.insert(0, "Cohort", "Discovery_Microarray")
    return pd.concat([d1, d2], ignore_index=True)


def build_scrna_loc_dpt():
    ct = clean_col_name(pd.read_csv(os.path.join(RES, "scrna/scrna_core_genes_by_celltype.csv"))).rename(columns={"Feature": "Gene"})
    pt = pd.read_csv(os.path.join(RES, "scrna/scrna_pseudotime_correlations.csv"))
    return ct.merge(pt, on="Gene", how="outer")


def build_disease_imm_mr():
    fwd = pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_mr_results.csv")).iloc[0]
    fwd_ivs = pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_harmonized_ivs.csv"))
    rev = pd.read_csv(os.path.join(RES, "option_a/koa_to_ra_reverse_mr.csv")).iloc[0]
    rev_ivs = pd.read_csv(os.path.join(RES, "option_a/koa_to_ra_harmonized_ivs.csv"))
    imm = pd.read_csv(os.path.join(RES, "stage4/stage4_immune_to_disease_mr.csv"))
    rows = [
        {
            "Exposure": "RA (GCST90132223, Non-MHC)", "Outcome": "KOA (GCST90566800)",
            "N_IVs": int(fwd["n_snps"]), "Mean_F": float(fwd_ivs["F_stat"].mean()),
            "IVW_Beta": fwd["ivw_beta"], "IVW_SE": fwd["ivw_se"], "IVW_OR": fwd["ivw_or"],
            "IVW_L95": fwd["ivw_or_l95"], "IVW_U95": fwd["ivw_or_u95"], "IVW_P": fwd["ivw_p"],
            "WM_OR": fwd["wm_or"], "WM_P": fwd["wm_p"],
            "Egger_Int_P": fwd["egger_intercept_p"], "Cochran_Q_P": fwd["cochran_Q_p"],
        },
        {
            "Exposure": "KOA (GCST90566800, Non-MHC Reverse)", "Outcome": "RA (GCST90132223)",
            "N_IVs": int(rev["n_snps"]), "Mean_F": float(rev_ivs["F_stat"].mean()),
            "IVW_Beta": rev["ivw_beta"], "IVW_SE": rev["ivw_se"], "IVW_OR": rev["ivw_or"],
            "IVW_L95": rev["ivw_or_l95"], "IVW_U95": rev["ivw_or_u95"], "IVW_P": rev["ivw_p"],
            "WM_OR": rev["wm_or"], "WM_P": rev["wm_p"],
            "Egger_Int_P": rev["egger_intercept_p"], "Cochran_Q_P": rev["cochran_Q_p"],
        },
    ]
    for _, r in imm.iterrows():
        l95 = float(np.exp(r["IVW_Beta"] - 1.96 * r["IVW_SE"]))
        u95 = float(np.exp(r["IVW_Beta"] + 1.96 * r["IVW_SE"]))
        rows.append({
            "Exposure": f"{r['Immune_Trait']} (Sakaue 2021)", "Outcome": r["Outcome"],
            "N_IVs": int(r["N_IVs"]), "Mean_F": r["Mean_F"],
            "IVW_Beta": r["IVW_Beta"], "IVW_SE": r["IVW_SE"], "IVW_OR": r["IVW_OR"],
            "IVW_L95": l95, "IVW_U95": u95, "IVW_P": r["IVW_P"],
            "WM_OR": r["WM_OR"], "WM_P": r["WM_P"],
            "Egger_Int_P": r["Egger_Int_P"], "Cochran_Q_P": r["Q_P"],
        })
    return pd.DataFrame(rows)


def build_smr_coloc_all():
    all_df = pd.read_csv(os.path.join(RES, "stage4/stage4_smr_coloc_all.csv"))
    return all_df.sort_values(["SMR_P", "PP.H4"], ascending=[True, False])


def build_option_a_corrs():
    imm = clean_col_name(pd.read_csv(os.path.join(RES, "option_a/option_a_immune_correlations.csv")))
    imm.insert(0, "Compartment", "Synovium_GSE89408_ssGSEA")
    ecm = clean_col_name(pd.read_csv(os.path.join(RES, "option_a/option_a_cartilage_ecm_correlations.csv")))
    ecm.insert(0, "Compartment", "Cartilage_GSE114007_ECM")
    return pd.concat([imm, ecm], ignore_index=True)


def build_stage5_master():
    rk = pd.read_csv(os.path.join(RES, "stage5/stage5_composite_priority_ranking.csv"))
    ev = pd.read_csv(os.path.join(RES, "stage5/stage5_external_gene_validation.csv"))
    dr = pd.read_csv(os.path.join(RES, "stage5/stage5_opentargets_druggability.csv"))[[
        "Gene", "Ensembl_ID", "SM_Clinical", "SM_Ligand", "SM_Pocket", "AB_Clinical", "Known_Drugs_Count", "Max_Clinical_Phase"
    ]]
    lit = pd.read_csv(os.path.join(RES, "stage5/stage5_literature_novelty_audit.csv"))[[
        "Gene", "PubMed_RA_TIAB", "PubMed_OA_TIAB", "PubMed_RA_and_OA_TIAB", "PubMed_OA_Immune_TIAB", "EuropePMC_FullText_RA_OA", "Sample_Both_PMIDs"
    ]]
    return rk.merge(ev, on="Gene", how="left", suffixes=("", "_ExtVal")).merge(dr, on="Gene", how="left").merge(lit, on="Gene", how="left")


def build_docking_contacts():
    inter = pd.read_csv(os.path.join(RES, "docking/slc39a8_3d_interactions.csv"))
    dist = pd.read_csv(os.path.join(RES, "docking/slc39a8_pore_residue_distances.csv"))
    dist_cols = [c for c in dist.columns if c not in ("Category", "Vina_Affinity_kcal", "QED")]
    return inter.merge(dist[dist_cols], on="Name", how="left")


def build_perturbation_core():
    d = pd.read_csv(os.path.join(RES, "perturbation/Table_S23_core_gene_perturbation.csv"))
    return d.sort_values(["Dataset", "Gene"]).reset_index(drop=True)


def build_perturbation_gsea():
    d = pd.read_csv(os.path.join(RES, "perturbation/Table_S23b_module_gsea_and_cellcycle_sensitivity.csv"))
    order = {"Full module": 0, "Cell-cycle depleted": 1}
    d["_o"] = d["Analysis"].map(order)
    d = d.sort_values(["Dataset", "_o", "Gene_Set"]).drop(columns="_o")
    return d.reset_index(drop=True)


def build_full_length_redock():
    import re
    s = pd.read_csv(os.path.join(RES, "docking_full/redock_scores.csv"))
    l = pd.read_csv(os.path.join(RES, "docking_full/pose_localisation.csv"))

    def key(series):
        return series.astype(str).str.lower().str.replace(r"[^a-z0-9]", "", regex=True)

    s = s.assign(Key=key(s["Name"]))
    l = l.assign(Key=key(l["Name"]))
    m = s.merge(l.drop(columns=["Name"]), on="Key", how="left", validate="one_to_one")
    m = m.drop(columns=["Key"]).sort_values("Vina_full").reset_index(drop=True)
    return m



def build_md_dynamics():
    """Table S25 — explicit-membrane MD, first run (R1) and independent replica (R2)."""
    import json
    MD = os.path.join(RES, "md")
    cmp_df = pd.read_csv(os.path.join(MD, "analysis", "replica_comparison.csv"))
    trim = pd.read_csv(os.path.join(RES, "docking", "slc39a8_vina_screening_results.csv"))
    full = pd.read_csv(os.path.join(RES, "docking_full", "redock_scores.csv"))

    rows = []
    for _, r in cmp_df.iterrows():
        sysname = r["ligand"] + "FL" + ("" if r["run"] == "R1" else "_R2")
        build = json.load(open(os.path.join(MD, "systems", sysname, "build.json"), encoding="utf-8"))
        v_trim = float(trim[trim.Name == r["ligand"]]["Vina_Affinity_kcal"].iloc[0])
        v_full = float(full[full.Name == r["ligand"]]["Vina_full"].iloc[0])
        rows.append({
            "Run": r["run"],
            "Ligand": r["ligand"],
            "System": sysname,
            "Atoms": int(build["n_atoms"]),
            "Simulated_ns": 20.0,
            "Frames_analyzed": 1000,
            "RMSD_mean_A": r["rmsd_mean_A"],
            "RMSD_max_A": r["rmsd_max_A"],
            "COM_drift_mean_A": r["com_drift_mean_A"],
            "Pore_contacts_mean": r["contacts_mean"],
            "Pct_frames_ge1_contact": r["pct_ge1"],
            "Pct_frames_ge2_contacts": r["pct_ge2"],
            "Final_contacting_residues": r["final_contacts"],
            "Distance_pore_mean_nm": r["dist_mean_nm"],
            "Distance_pore_first5ns_nm": r["dist_first5_nm"],
            "Distance_pore_last5ns_nm": r["dist_last5_nm"],
            "MM_energy_mean_kJmol": r["mm_mean_kjmol"],
            "MM_energy_sd_kJmol": r["mm_sd_kjmol"],
            "MM_LJ_mean_kJmol": r["lj_mean_kjmol"],
            "MM_Coulomb_mean_kJmol": r["coul_mean_kjmol"],
            "Vina_trimmed_kcal": v_trim,
            "Vina_full_length_kcal": v_full,
        })
    return pd.DataFrame(rows)


TABLES = [
    ("Table_S1_Sample_Metadata", "Unified bulk cohort sample metadata across 6 public GEO cohorts integrated into 5 analytical datasets (discovery: GSE55235+GSE55457, GSE89408; external validation: GSE77298, GSE82107, GSE114007; total n=359)", build_unified_metadata()),
    ("Table_S2_Immune_Concordance", "Cross-cohort concordant synovial immune deconvolution statistics highlighting 14 Shared_Core features (CIBERSORT, ssGSEA, MCP-counter)", pd.read_csv(os.path.join(RES, "stage2/stage2_concordant_immune_cells.csv"))),
    ("Table_S3_Immune_Stats_All", "Complete per-cohort pairwise disease comparison and monotonic Normal->KOA->RA trend test statistics (112 evaluations)", pd.read_csv(os.path.join(RES, "stage2/stage2_immune_stats_all.csv"))),
    ("Table_S4_KOA_Subtypes", "Consensus clustering KOA synovial stratification (High_Inflam_RA_like_KOA vs Low_Inflam_KOA) across GSE89408 and Discovery Microarray", build_oa_subtypes()),
    ("Table_S5_Candidate_Set_1", "289 cross-disease direction-concordant DEGs intersecting with signed WGCNA immune-correlated modules (Candidate_Set_1)", clean_col_name(pd.read_csv(os.path.join(RES, "stage3/candidate_set_1.csv"))).rename(columns={"Feature": "Gene"})),
    ("Table_S6_ML_RRA_Ranking", "Four-algorithm 10-fold cross-validated machine learning (Pipeline-scaled LASSO, SVM-RFE, RF/GBDT, Boruta) and Robust Rank Aggregation (RRA) across 289 genes", pd.read_csv(os.path.join(RES, "stage3/stage3_ml_feature_selection.csv"))),
    ("Table_S7_Pathway_Enrichment", "GO Biological Process 2023, KEGG 2021 Human, and Reactome 2022 functional enrichment of Candidate_Set_1 (top 60 terms)", pd.read_csv(os.path.join(RES, "stage3/stage3_pathway_enrichment.csv"))),
    ("Table_S8_Master_TF_Regulons", "DoRothEA/TRRUST transcription factor regulon activity, immune correlation, synovium expression filter, and Candidate_Set_1 target enrichment identifying 7 synovium-expressed Concordant_Master_TFs", pd.read_csv(os.path.join(RES, "stage3/stage3_master_tf_regulons.csv"))),
    ("Table_S9_LR_Cartilage_Bulk", "OmniPath-curated bulk synovial ligand to cartilage catabolic receptor prioritization (unsupervised ComBat GSE114007)", pd.read_csv(os.path.join(RES, "stage3/stage3_lr_cartilage_axes.csv"))),
    ("Table_S10_scRNA_LR_Crosstalk", "Single-cell OmniPath ligand-receptor communication scores between harmonypy-integrated RA/KOA synovial lineages and paired cartilage/FLS receivers", pd.read_csv(os.path.join(RES, "scrna/scrna_cell_cell_communication.csv"))),
    ("Table_S11_scRNA_Loc_DPT", "Single-cell mean expression across tissue-separated synovial and cartilage lineages paired with Macrophage and Chondrocyte diffusion pseudotime (DPT) correlations", build_scrna_loc_dpt()),
    ("Table_S12_scRNA_Func_Scores", "Single-cell functional programming module scores (ProInflam_Score, AntigenPres_Score, Catabolic_Score) stratified by tissue, disease, and cell type", pd.read_csv(os.path.join(RES, "scrna/scrna_functional_scores.csv"))),
    ("Table_S13_Disease_Immune_MR", "Bidirectional disease-level MR (RA->KOA and reverse KOA->RA) and peripheral blood cell count MR results (Sakaue 2021) with dynamic Mean_F", build_disease_imm_mr()),
    ("Table_S14_RA_to_KOA_IVs", "38 harmonized non-MHC genome-wide significant instrumental variables for forward RA (GCST90132223) -> KOA (GCST90566800) MR", pd.read_csv(os.path.join(RES, "stage4/ra_to_koa_harmonized_ivs.csv"))),
    ("Table_S14b_KOA_to_RA_IVs", "68 harmonized non-MHC genome-wide significant instrumental variables for reverse KOA (GCST90566800) -> RA (GCST90132223) MR", pd.read_csv(os.path.join(RES, "option_a/koa_to_ra_harmonized_ivs.csv"))),
    ("Table_S15_SMR_Coloc_All", "Multi-gene single-SNP cis-SMR (with BH SMR_FDR) and Bayesian colocalization (coloc.abf; Cond_PP.H4 gated on PP.H3+PP.H4>=0.50) across eQTL Catalogue tissues and RA/KOA GWAS (140 locus tests)", build_smr_coloc_all()),
    ("Table_S16_SuSiE_CS_MR", "SuSiE fine-mapped credible set cis-eQTL Mendelian randomization results across 6 eQTL Catalogue tissues", pd.read_csv(os.path.join(RES, "stage4/susie_cs_eqtl_mr_results.csv"))),
    ("Table_S17_Mediation_MR", "Two-step genetic mediation MR testing candidate gene -> immune trait -> disease indirect effects", pd.read_csv(os.path.join(RES, "stage4/stage4_mediation_mr.csv"))),
    ("Table_S18_OptionA_GWAS_Rep", "Option A (NFIC, SLC39A8) multi-cohort genetic replication across 5 eQTL tissues x 5 GWAS outcomes with Steiger directionality and gated conditional PP.H4", pd.read_csv(os.path.join(RES, "option_a/option_a_replication_and_steiger.csv"))),
    ("Table_S19_OptionA_Compartment", "Synovial immune ssGSEA (GSE89408) and articular cartilage ECM/catabolic (GSE114007 unsupervised ComBat) correlations for NFIC and SLC39A8", build_option_a_corrs()),
    ("Table_S20_Priority_Val_Audit", "Stage 5 zero-leakage composite priority ranking merged with post-hoc external validation AUCs, OpenTargets tractability, and cleaned PubMed/EuropePMC novelty audit", build_stage5_master()),
    ("Table_S21_Vina_Library_42", "Complete 42-compound AutoDock Vina v1.2.5 transmembrane pore virtual screening and RDKit physicochemical/QED parameters against SLC39A8", pd.read_csv(os.path.join(RES, "docking/slc39a8_vina_screening_results.csv"))),
    ("Table_S22_SLC39A8_3D_Contacts", "3D geometric H-bonds (d_DA<=3.5 A, angle>=120 deg), halogen/polar F contacts, hydrophobic contacts, and minimum heavy-atom distances across canonical ZIP8 pore motif residues", build_docking_contacts()),
    ("Table_S23_Perturbation_Core", "Public perturbation-transcriptome external validation (GSE104795 Ad-Zip8 n=4 vs Ad-null n=4; GSE104793 IL-1beta n=3 vs untreated n=3; GPL16570 mouse primary articular chondrocytes): log2FC, Student t, variance-shrunk moderated t and BH-FDR for 15 focal regulators and matrix effectors", build_perturbation_core()),
    ("Table_S23b_Perturbation_GSEA", "Candidate_Set_1 (UP_191 / DOWN_98 / ALL_289) pre-ranked GSEA in both perturbation models (1,000 permutations, seed 42) with the pre-specified cell-cycle depletion sensitivity analysis (KEGG Cell cycle union Reactome Cell Cycle / Cell Cycle, Mitotic removed)", build_perturbation_gsea()),
    ("Table_S24_FullLength_Redock", "Full-length structural re-validation: re-docking of all 42 library compounds against the contiguous AlphaFold SLC39A8 model (Q9C0K1, 460 aa) using the transferred grid box, with trimmed-vs-full-length Vina affinity, score shift, QED, ligand efficiency, and per-pose localisation (distance to box centre, distance to the 224-296 disordered loop, number and identity of canonical pore residues contacted)", build_full_length_redock()),
    ("Table_S25_Membrane_MD", "Explicit-membrane molecular dynamics (POPC bilayer, AMBER ff14SB/lipid17/TIP3P, 20 ns per system) of the full-length SLC39A8 receptor: apo plus Tasquinimod, Meloxicam and Deferasirox complexes. Ligand retention (heavy-atom RMSD, centre-of-mass drift, canonical pore contacts within 3.5 A, final 5 ns fractions) and ligand-receptor MM interaction energy (Coulomb + Lennard-Jones with per-frame minimum image; not MM/PBSA), alongside trimmed- and full-length-receptor Vina scores", build_md_dynamics()),
]

wb = Workbook()
readme_ws = wb.active
readme_ws.title = "README_Contents"
readme_ws.append(["Table Sheet Name", "Table ID", "Rows", "Columns", "Detailed Description"])
for col_idx in range(1, 6):
    cell = readme_ws.cell(row=1, column=col_idx)
    cell.fill = HEADER_FILL
    cell.font = HEADER_FONT
    cell.alignment = Alignment(horizontal="center", vertical="center")
    cell.border = BORDER

for idx, (sheet_nm, desc, df) in enumerate(TABLES, start=1):
    # Clean sheet name <= 31 chars for Excel compatibility
    sname = sheet_nm[:31]
    tid = sheet_nm.split("_")[0] + " " + sheet_nm.split("_")[1]
    readme_ws.append([sname, tid, len(df), df.shape[1], desc])
    r_num = idx + 1
    for col_idx in range(1, 6):
        c = readme_ws.cell(row=r_num, column=col_idx)
        c.font = BOLD_FONT if col_idx in (1, 2) else BODY_FONT
        c.fill = ZEBRA_FILL if idx % 2 == 0 else PatternFill(fill_type=None)
        c.border = BORDER
        c.alignment = Alignment(vertical="center", wrap_text=(col_idx == 5))

    ws = wb.create_sheet(title=sname)
    df_out = df.copy()
    ws.append(list(df_out.columns))
    for col_idx in range(1, len(df_out.columns) + 1):
        hc = ws.cell(row=1, column=col_idx)
        hc.fill = HEADER_FILL
        hc.font = HEADER_FONT
        hc.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        hc.border = BORDER

    for r_i, row_vals in enumerate(df_out.itertuples(index=False, name=None), start=2):
        clean_vals = []
        for v in row_vals:
            if isinstance(v, (np.floating, float)):
                if np.isnan(v) or np.isinf(v):
                    clean_vals.append(None)
                else:
                    clean_vals.append(float(v))
            elif isinstance(v, (np.integer,)):
                clean_vals.append(int(v))
            elif isinstance(v, (np.bool_, bool)):
                clean_vals.append(bool(v))
            else:
                clean_vals.append(v)
        ws.append(clean_vals)
        if r_i % 2 == 1:
            for c_i in range(1, len(clean_vals) + 1):
                ws.cell(row=r_i, column=c_i).fill = ZEBRA_FILL

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(df_out.shape[1])}{len(df_out) + 1}"
    for c_i, col_name in enumerate(df_out.columns, start=1):
        max_len = max([len(str(col_name))] + [min(len(str(v)), 42) for v in df_out.iloc[:80, c_i - 1].tolist()])
        ws.column_dimensions[get_column_letter(c_i)].width = min(max(max_len + 3, 10), 46)

readme_ws.freeze_panes = "A2"
readme_ws.column_dimensions["A"].width = 30
readme_ws.column_dimensions["B"].width = 14
readme_ws.column_dimensions["C"].width = 10
readme_ws.column_dimensions["D"].width = 10
readme_ws.column_dimensions["E"].width = 95

wb.save(OUT_XLSX)
print(f"Successfully created {OUT_XLSX} ({len(TABLES)} supplementary tables, size={os.path.getsize(OUT_XLSX):,} bytes)")
