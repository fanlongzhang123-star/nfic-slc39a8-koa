# Data dictionary — headline summary tables

All CSV files are comma-separated with a single header row and UTF-8 encoding. Missing values are
empty cells unless stated. "Manuscript" refers to the element the table supports.

## results_summary/stage1/ — cohort membership

`discovery_microarray_meta.csv`, `discovery_gse89408_meta.csv`, `val_ra_gse77298_meta.csv`,
`val_oa_gse82107_meta.csv`, `val_cart_gse114007_meta.csv`

| Column | Meaning |
|---|---|
| `GSM` | GEO sample accession (join key to the expression matrix) |
| `title` | sample title as deposited |
| `group` | Normal / OA / RA / Arthralgia / UA / RA_early / RA_established (cohort-specific) |
| `group_detail`, `KOA_Subtype` | finer labels where present |
| `platform` | GPL identifier (multi-platform cohorts) |

## results_summary/stage2/stage2_immune_stats_all.csv

| Column | Meaning |
|---|---|
| `Algorithm` | CIBERSORT, ssGSEA or MCPcounter |
| `CellType` | immune or stromal feature |
| `Micro_Diff_OA`, `Micro_Diff_RA`, `RNA_Diff_OA`, `RNA_Diff_RA` | group difference in the microarray and RNA-seq discovery cohorts |
| `Micro_Rho`, `RNA_Rho` | Spearman rho along the ordered Normal to KOA to RA axis |
| `Shared_Core` | TRUE when direction and significance are concordant in both cohorts |

`GSE89408_oa_subtypes.csv` / `Microarray_oa_subtypes.csv`: `KOA_Subtype` (High_Inflam_RA_like_KOA /
Low_Inflam_KOA), `Mean_Shared_Immune_Score` (mean of the shared ssGSEA scores), and per-gene
expression for the subtype markers.

## results_summary/stage3/

`candidate_set_1.csv` — one row per gene of the 289-gene set with the discovery statistics that
selected it.
`stage3_ml_feature_selection.csv` — `LASSO_abs_coef`, `SVM_RFE_rank`, `SVM_RFE_selected`,
`Tree_Combined_Imp`, `Boruta_hits`, `Boruta_pval`, `RRA_PValue`, `Selected_Count`
(0-4 algorithms). Core hub genes are `RRA_PValue < 0.05` or `Selected_Count >= 3`.
`stage3_master_tf_regulons.csv` — per TF: activity differences, immune correlation,
`Regulon_Size` (DoRothEA + TRRUST targets intersected with the expressed background),
`Cand_Hits`, `Core_Hub_Hits`, `Target_Enrich_P`, `Concordant_Master_TF`, `TF_Priority_Score`.

## results_summary/stage5/external_immune_coupling_tests.csv

| Column | Meaning |
|---|---|
| `analysis` | which cohort subset and which gene, with n in the label |
| `n` | samples entering that contrast |
| `pearson_r`, `pearson_P` | primary statistic |
| `spearman_rho`, `spearman_P` | sensitivity |

`external_immune_coupling_per_sample.csv` carries per-sample z-scores for NFIC, SLC39A8 and the
shared immune score, which is what makes the correlations above independently re-derivable.

## results_summary/docking/

`slc39a8_vina_screening_results.csv` — one row per compound: `CID`, `MW`, `LogP`, `HBD`, `HBA`,
`TPSA`, `HeavyAtoms`, `QED`, `Lipinski_Viol`, `Vina_Affinity_kcal`, `Ligand_Efficiency`.
`slc39a8_3d_interactions.csv` — per compound: strict H-bonds, halogen/polar contacts,
suboptimal-angle polar contacts, hydrophobic residues, canonical pore contacts.
`slc39a8_pore_residue_distances.csv` — minimum heavy-atom distance to each of the 13-residue pore
panel, in Angstrom.
`ligand_library.csv` — the curated 42-compound library with PubChem CIDs and computed descriptors.

## results_summary/docking_full/

`redock_scores.csv` — `Vina_full`, `Vina_trimmed`, `delta_kcal` (full minus trimmed; positive means
the score worsened when the disordered segment was restored), `QED`, `LE`.
`pose_localisation.csv` — `pose_centroid_dist_to_boxcentre_nm`, `min_dist_to_loop_nm`,
`n_pore_residue_contacts`, `pore_contacts`.

## results_summary/md/

| File | Content |
|---|---|
| `mm_energy_summary.csv` | replica 1 mean ± SD ligand-receptor MM interaction energy (kJ/mol), 100 frames |
| `mm_energy_summary_replica.csv` | the same for replica 2 |
| `mm_energy_replica_tests.csv` | replica 1 vs 2 comparisons |
| `contact_occupancy_statistics.csv` | `fraction` of frames with >= 1 and >= 2 canonical pore contacts, with Wilson 95% intervals |
| `ligand_pore_distance.csv`, `ligand_pore_distance_replica.csv` | per-frame centre-of-mass distance to the centroid of the seven canonical pore C-alpha atoms (nm) |
| `md_dynamics_statistics.csv` | RMSD, centre-of-mass drift and contact summaries |
| `md_distance_replica_tests.csv` | cross-replica distance tests |
| `ligand_retention_summary.csv` | retention classification per ligand and replica |
| `replica_comparison.csv` | combined per-replica table — **energy columns superseded, see results_summary/README.md** |

The MM energy is a molecular-mechanics interaction energy between ligand and receptor atoms only
(solvent and lipid excluded, minimum-image convention applied). It is **not** an MM/PBSA binding
free energy and is only comparable within this simulation set.

## results_summary/perturbation/

`Table_S23_core_gene_perturbation.csv` — per contrast and gene: control/case means (log2),
`log2FC`, moderated t, `P_value`, `FDR_BH`, direction.
`Table_S23b_module_gsea_and_cellcycle_sensitivity.csv` — module NES and FDR before and after
removing cell-cycle genes.

## results_summary/hardening/

`composition_adjusted.csv` / `composition_sensitivity.csv` — group coefficients before and after
adjustment for CIBERSORT fractions.
`null_calibration.json` — observed AUCs, 500 random 2-gene pairs and 200 label permutations with
empirical P values.
`protein_pairs.csv`, `protein_spatial_PXD062696.csv` — protein-level (PRIDE) checks.
`scrna_within_celltype.csv` — within-lineage single-cell contrasts.
