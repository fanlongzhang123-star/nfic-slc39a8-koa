# Revision Round 3 — 2026-12-14 (main figures + GA + S13/S14)

Figure 5 (re-generated from `A/scripts/make_fig1_fig5.py`):
- Panel B now shows all 11 synovial immune features plus seven cartilage genes including TCF7L1 (18 rows), not the previous 8+6 selection. Annotation/tick fonts adjusted to fit; values unchanged.
- Panel D title changed to "Cell-level contrast"; legend now says cell-level within-lineage comparisons, donor-level sensitivity underpowered, Table S27.

Figure 6 (re-generated from `A/scripts/make_fig6.py`):
- Panel A labels repositioned (Tasquinimod no longer runs into the structure card; Upadacitinib/Paquinimod separated); added MD-candidate marker legend (Tasq/Meloxicam/Deferasirox) to remove category-colour ambiguity; card text changed from "Holds gate"/"Best Energy" to "Highest occupancy (MD)"/"Best MM Energy; Sits Farthest".
- Panel B now includes residues Asp318 and Glu344; corrected motif bars to CDALHNFID (310–318) and EEFPHELGD (343–351); removed wrong HEXPH/EEXPHEXGD labels.
- Panel C labels corrected to EEFPHELGD / CDALHNFID; removed "locks gate"/"exits outward" wording (now highest occupancy/farthest from pore); title now "3D candidate poses & 20-ns dynamics".
- Panel D/legend unaffected.

Graphical Abstract (re-generated from `A/scripts/make_graphical_abstract.py`):
- Title replaced with "NFIC Loss and SLC39A8 (ZIP8) Activation in Inflammatory KOA: Prioritizing Tasquinimod".
- Panel 1 bottom card: "(Not Shared RA→KOA Polygenic Liability)" → "(Shared Polygenicity Not Tested)".
- Panel 3 label "S100A9–TLR4 Blockade" → "S100A9–TLR4 (proposed)".
- Bottom card: "MD Gate Occupancy vs. MM Energy"; "Highest Occupancy (MD)"; "Best MM Energy; Sits Farthest"; added footer "Schematic model: candidate relationships; functional validation pending."
- Note: header "Two Parallel Effector Arms" remains as a schematic label; the footer/legend now mark the model.

S13/S14 (re-generated from `A/scripts/make_supp_s11_s14.py`):
- S13 note: six unique axes from top nine interactions; 8/11 unique genes annotate to seven GO terms (SDC1, SDC4, MMP1 not annotated); x-axis "11 unique L–R genes"; SI legend updated accordingly.
- S14 footer: removed "10-fold CV AUC 0.995"; now "discovery-level 10-fold CV ... ranking only, not external validation".
- SI DOCX embedded S13/S14 images replaced (image13/image14) and S13 caption updated.

Text/legends:
- Removed all remaining HEXPH/HExxH/EEXPHXGD wording from main text, legends and SI; replaced with CDALHNFID (310–318) and EEFPHELGD (343–351) sequence-based nomenclature. Main text paragraphs 93/95 corrected.
- Figure 5 and 6 legends (embedded EN/ZH and external EN/ZH) updated for full 11+7 rows, cell-level wording, 12 pore residues and correct motifs.

Files copied to package:
- `02_Figures/Figure1...tif`, `Figure5...tif`, `Figure6...tif`, `FigureS13...png`, `FigureS14...png`, `GraphicalAbstract.png`; root previews and `supplementary_materials` copies synced.
- root manuscript copies synced.
- all modified DOCX reopened successfully (main 2, SI 1; SI 14 images). No remaining HEXPH/HExxH/EEXPH/nine prioritized/0.995/leakage-free/pre-specified hits in package DOCX; legends text checked.

Still pending: GA panel 2 header wording; Table S5/S6/S10/S11/S13/S25/S4/Table 3; S5/S10/S11 images/legends; Methods/repo/LDSC; package version/zip.
