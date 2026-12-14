# Revision Round 1 — 2026-12-14 (logic / wording pass)

Files modified in place (package manuscript filenames unchanged for now):
- `submission_package/01_Manuscript/Manuscript_EN_JTM_v18.docx`
- `submission_package/01_Manuscript/Manuscript_ZH_v16.docx`
- `submission_package/03_Supplementary/Supplementary_Information.docx`
- `submission_package/04_Documents/Cover_Letter_JTM.docx`
- `submission_package/README.txt`, `.../04_Documents/Submission_Checklist.txt`
- root copies `manuscript_polished_EN_v18.docx`, `manuscript_polished_ZH_v16.docx` kept in sync.
- backups: `_versions/Manuscript_EN_JTM_v18_pre_logic.docx`, `_versions/Manuscript_ZH_v16_pre_logic.docx`.

Scripts: `scripts/stage32_logic_revision.py` (main EN/ZH logic pass); `scripts/revision_round1/` (GA sentence fix, residual phrase, SI/Cover, Table 6 reading, word count).

Changes made:
1. MR/shared polygenicity: removed the claim that MR excludes shared polygenic liability from Abstract Conclusions, Graphical Abstract text, Results 3.4 and Discussion 4.1; now states no detectable causal effect and shared polygenicity not tested.
2. Gate/affinity: removed "gate occupancy, not static affinity" and "only Tasquinimod"; Abstract/GA/Results/Discussion/Conclusions now say Tasquinimod had the highest/most persistent gate occupancy among three candidates, Deferasirox had the most favorable MM interaction energy; "bound most favourably" removed; "pore blockade" softened to pore occupancy / functional blockade remains to be tested. Meloxicam distance updated 0.93→1.16 to 1.04→1.12 nm in main text; SI Figure S6 caption also updated.
3. NFIC two-arm: Abstract/GA mark model; Discussion 4.5 states NFIC arm remains a model because NFIC itself was not functionally perturbed; Table 6 cell-level reading changed to "Cell-level; donor-level underpowered".
4. Pre-specified: removed from Results 3.7 (EN/ZH), Methods 2.7 and 2.10, section 3.10 title (now "Predictions and Outcomes, Including One That Failed"), Table 5 caption, SI Notes/figure captions, Cover Letter; "Six were confirmed" → "Six were supported", "was rejected" → "not supported" where referring to the classifier prediction.
5. ML leakage: Removed "leakage-free 10-fold cross-validation" from Methods 2.3 and Results 3.2; Methods now explains StandardScaler is inside folds but the 289-gene set was derived from the same discovery data, so the CV is a discovery-level ranking, not unbiased performance. Removed "leakage-free" from Discussion 4.4, 4.5, Conclusions and SI; external transfer "zero-leakage" wording left intact (that audit is a separate frozen-model transfer).
6. Subtype: Abstract, Results 3.1 and GA now state the binary high/low split is in GSE89408 and did not replicate in the 20 discovery microarray OA samples (1 high, 19 low); continuous shared-immune score is flagged as the cross-cohort measure. The new continuous meta-analysis and donor-level sensitivity table are NOT yet added (next pass: Table S26/S27 and text).
7. Single-cell: removed "cell-intrinsic" claim; Results 3.5 now reports cell-level results as within-lineage differences and states 2 RA vs 3 KOA donors cannot provide donor-level replication; direction consistency for FLS NFIC and macrophage SLC39A8/S100A9, T-cell NFIC not consistent. No new donor-level numbers/table yet (next pass).
8. Abstract Methods cohort conflation fixed (six bulk cohorts; 17,625 single cells from two additional 10x datasets; separate 10-donor cartilage cohort).
9. Word count updated to 12,531 on both title pages, README and checklist (computed with the established regex over paragraphs 19:151).

Verification done:
- python-docx opened all four DOCX files successfully.
- EN: 36/36 main replacements applied (35 in batch + 1 GA follow-up fix); ZH 34/34 + residual phrase. No remaining `pre-specified`, `leakage-free`, `not static affinity`, `only Tasquinimod`, `cell-intrinsic`, `0.93 nm`, `pore blockade` in main manuscripts after Table 6 reading fix.
- SI and Cover Letter have no remaining hits for those terms; SI Figure S6 caption now 1.04→1.12 nm; SI S1 caption and workbook guide no longer say leakage-free/pre-specified.
- `Submission_Checklist` and `README.txt` word count 12,531.

Known remaining (not done in this pass):
- Add continuous-immune-score meta-analysis (Table S26) and donor-level single-cell table (Table S27) to workbook + SI + main text; add donor-level interpretation numbers.
- Regenerate/edit Graphical Abstract image (still old "Drive"/"Not shared"/"blocks" wording and title); the text legend is fixed but image is not.
- Figure hard errors: Fig 5B missing rows/TCF7L1; Fig 6B/6C motif labels; Fig 6A label collisions/colors; Table S25/Fig S6 apo row and values; Fig S5 six worsened; Fig S10 missing panels; Fig S11 ADAMTS5; Fig S13 nine vs six axes; Table S4 42 rows/20 microarray; etc.
- Methods/proteomics/data availability: QTD000031, proteomics subsection, PXD014666 claim, repo final scripts/version, candidate set label, Table 3 source column.
- Bump package version? currently kept v18/v16 filenames to avoid breaking links while revising; finalize version names and zip at the end.

Status: revision pass 1 done; package NOT submission-ready.
