# Revision Round 2 — 2026-12-14 (evidence tables + text)

New workbook:
- `submission_package/03_Supplementary/Supplementary_Tables_S1_to_S27.xlsx` (30 sheets: README_Contents + 29 table sheets; old S1_to_S25 archived in `_versions/`).
- root copy: `supplementary_materials/Supplementary_Tables_S1_to_S27.xlsx`.
- new sheets: `Table_S26_Continuous_Score` (34 data rows × 16 columns; includes 11 diagnostic subsets/cohort correlations for two genes + 2 meta rows) and `Table_S27_Donor_Level_scRNA` (49 rows × 10 columns). README_Contents updated with descriptions.
- script: `scripts/stage33_add_evidence_tables.py`.

Main text (EN v18 / ZH v16, in-place):
- Results 3.5 now adds the four-cohort Fisher-z meta: NFIC pooled r = −0.611 (95% CI −0.700 to −0.502, P = 1.05e-18, I² = 26.5%); SLC39A8 +0.612 (0.285 to 0.812, P = 8.67e-4, I² = 88.0%) (Table S26). It also states that within the 20 discovery microarray OA samples the continuous-score correlations were not significant (NFIC r = −0.354, P = 0.126; SLC39A8 r = +0.302, P = 0.196).
- Results 3.5 donor-level sentence now gives exact effect sizes: FLS NFIC donor AUC = 0 and macrophage SLC39A8/S100A9 donor AUC = 1 (exact permutation P = 0.1, minimum attainable at 2 vs 3 donors); T-cell NFIC donor AUC = 0.17, P = 0.6 (Table S27). The interpretation remains explicitly underpowered/no donor-level significance.
- script: `scripts/stage33c_evidence_text.py`; backups `_versions/Manuscript_*_pre_stage33c.docx`.

References/metadata:
- Updated both title pages (`Supplementary Tables: S1–S27`), Data Availability workbook path (`S1_to_S27.xlsx`), and added **QTD000031** to the eQTL Catalogue list in both languages.
- SI: Companion workbook file name, guide heading "29 Supplementary Tables (S1–S27...)", `All 29 structured...`, and two new guide rows (S26/S27) added.
- README: "27 numbered tables S1-S27 plus S14b and S23b"; Checklist: S1-S27; word count updated to **12,627** in both manuscripts, README and checklist.
- verified: workbook opens, 30 sheets, S26 35 rows including header, S27 50 rows including header; no remaining S1_to_S25/S1–S25 references in package text/docx.

Still pending:
- Figure/table hard errors (Fig 5B, 6B/6C motif, 6A, Table S25/Fig S6 apo, Fig S5, S10, S11, S13, Table S4, Table 3 mixed tests, etc.).
- Graphical Abstract image still old; text legend fixed.
- Methods/proteomics/repo: QTD fixed; still PXD014666 claim, proteomics subsection, Table 3 source column, Candidate_Set_1 label, repo final scripts/version, Zenodo.
- LDSC rg remains pending (full sumstats unavailable).

Status: evidence tables and text inserted; package NOT submission-ready.
