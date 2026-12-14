# Revision Round 6 — 2026-12-14 (table/figure hard errors, part 2)

Main text (EN/ZH, in-place v18/v16):
- Results 3.6: added ADAMTS5 (3/24 sections; too few paired layers for testing) to the protein panel list; added section counts for S100A9/TFRC/MMP3/MMP1/COL2A1.
- Results 3.9: Deferasirox pore contacts updated to the Table S25 values (>=1 in 50.1%, >=2 in 14.5%, 10.5% in the replica).
- Table 3: added a `Rep_SMR_FDR (n = 40)` column with values from Table S18 (0.5668/0.6145/0.9662/0.9854); caption and note now distinguish the 140-test Stage 4 SMR_FDR from the 40-test 5x5 replication Rep_SMR_FDR.
- Word count updated to 12,724 on both title pages and README/checklist.

Workbook (S1_to_S27.xlsx):
- Table S4: added `Subtype_Used_In_Main_Text` (TRUE for 22 GSE89408, FALSE for 20 Discovery_Microarray = 19 Low/1 High); guide and README describe both cohorts and the non-replication.
- Table S23b: Gene_Set values renamed Candidate_Set_1_* -> CandidateSet_*.
- Table S25: added the apo R1 row (ApoFL: 65,608 atoms, 20 ns, 200 frames, 224–296 IDR-loop RMSD mean 5.04 A / max 6.48 A; ligand-specific fields NA) plus `Notes` column; guide and README updated (8 rows x 23 cols). The apo R2 trajectory exists but was not analysed for these descriptors, so it is not presented as an R2 row.
- README_Contents S4/S25 counts and descriptions updated.

SI DOCX:
- Fig S5 legend: "4 worsened" -> "20 improved and 4 worsened by >0.5 kcal/mol; six worsened in total".
- Fig S11 legend: lists all quantified proteins incl. ADAMTS5 3/24.
- Fig S6 legend: percentages aligned to Table S25 (2.8%, 14.5%, 10.5%; figure labels rounded).
- Methods Note S7: apo system described; apo trajectories analysed for 224–296 IDR-loop RMSD and pore clearance only, reported as apo rows with ligand-specific descriptors NA.
- Guide rows for S4/S25/S23b updated.
- Embedded images replaced: image4.png (new Fig S4 with "Candidate set module enrichment"/"Candidate-set orthologs") and image10.png (new Fig S10).

Fig S4 (regenerated `scripts/stage6_perturbation_validation.py`):
- B1/B2 titles and D legend no longer use the internal `Candidate_Set_1` label.

Fig S10 (regenerated `scripts/stage9_multidonor_cartilage.py`, fixed random_state=42):
- Added panel E (NFIC vs catabolic score; Spearman rho = -0.20) and panel F (cluster-level SLC39A8 and NFIC across 12 Leiden clusters).
- Re-run with fixed seed produced 12 clusters (previous run 11). Main text and SI legend updated to the new cluster-level values: SLC39A8 highest in clusters 0–6 (0.42–0.54), lower in 7–11 (0.15–0.35; lowest in 7 [0.150] and 11 [0.172]); NFIC highest in 3/6/7 (0.698–0.743), lowest in 8/9/11 (0.101–0.158). Cell-level correlations unchanged (NFIC -0.203, SLC39A8 -0.053).

Verification: workbook opens; S23b labels renamed; S25 8 rows x 23 cols; S4 13 cols; SI opens with 14 images; EN 7 tables, Table 3 now 10 cols; word count 12,724.

Still pending: Methods/proteomics (PXD014666 claim, proteomics subsection), Data Availability repo/final scripts/Zenodo version, Candidate_Set_1 in other contexts, minor references; LDSC blocked; final version bump/zip/README/checklist.
