# NFIC loss and SLC39A8 (ZIP8) activation in inflammation-driven knee osteoarthritis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25220058.svg)](https://doi.org/10.5281/zenodo.25220058)

Code and summary results for a purely computational study that integrates six public bulk  
transcriptomic cohorts, tissue-separated single-cell RNA-seq, bidirectional Mendelian randomisation with 
fine-mapped colocalisation, LDSC cross-trait genetic correlation, two public chondrocyte perturbation transcriptomes, AlphaFold2-based  
structure analysis, docking of a 42-compound library into the SLC39A8 transmembrane vestibule, and  
explicit-membrane molecular dynamics of the full-length receptor.

This repository contains **analysis code, small summary tables and environment files only**.  
Raw public data are not redistributed here; every input is identified by its accession below.

## What is in the repository, and what is not

- `scripts/` — the analysis pipeline as actually run (stages 1 to 43, including LDSC munging and rg scripts; `scripts/final_figures/` holds the final publication figure scripts; docking and MD drivers, data-download helpers).
- `results_summary/` — compact CSV/JSON summaries that back the numbers reported in the manuscript (including `ldsc/` munged HapMap3 sumstats and `added_evidence/LDSC_RESULT_2026-12-15.md`; no expression matrices, no trajectories).
- `env/` — the exact Python environment (`environment.txt`, `requirements.txt`).
- `data_dictionaries/` — column-level description of the summary tables.

**Not included:** raw GEO matrices, single-cell count matrices, full genotype/eQTL summary statistics,  
docking pose files, MD trajectories and system topologies. Sources and accessions are listed below.  
MD trajectories are ~1.5 GB per system and are available from the authors on request.

## Directory layout

```
repo_public/
├── README.md
├── LICENSE                 MIT (code)
├── LICENSE-DATA            CC BY 4.0 (summary tables)
├── ZENODO_DEPOSIT.md       how to publish + how to insert the DOI back into the manuscript
├── MANIFEST.json           every copied file with its byte size
├── scripts/                100 analysis scripts (see the pipeline table below)
├── results_summary/
│   ├── stage1/             cohort metadata (the five analytical datasets, n = 359)
│   ├── stage2/             deconvolution, consensus subtypes, shared-core immune statistics
│   ├── stage3/             candidate set, ML/RRA ranking, master-TF regulons, pathway enrichment
│   ├── stage5/             external validation, external immune coupling, priority / novelty audit
│   ├── hardening/          composition adjustment, null calibration, protein-level and within-celltype checks
│   ├── perturbation/       Table S23 and S23b (mouse chondrocyte perturbations)
│   ├── docking/            Vina screening table, per-residue 3D contacts, ligand library
│   ├── docking_full/       full-length re-docking scores and pose localisation
│   ├── md/                 membrane-MD summaries (energy, occupancy, distance, replica tests)
│   └── scrna/              GSE104782 10-donor cartilage summary
├── env/
└── data_dictionaries/
```

## Reproduction order

Analysis is scripted in the order `stageN`; each stage reads the previous stage's `results/` output  
and the public inputs described below. Run from the repository root with the package layout  
`<project>/scripts`, `<project>/results`, `<project>/data`.

| Stage | Script(s)                                                                                    | Produces                                                                                                  |
| ----- | -------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------- |
| 1     | `stage1_preprocess.py`                                                                       | cohort assembly, ComBat harmonisation, gene-space intersection                                            |
| 2     | `stage2_immune_infiltration.py`                                                              | CIBERSORT / ssGSEA / MCP-counter, Shared_Core features, consensus subtypes                                |
| 3     | `stage3_bulk_screening.py`, `stage3_upstream_regulators.py`, `stage3_scrna_integration.py`   | Candidate_Set_1, four-algorithm ML + RRA, master-TF regulons, single-cell atlas                           |
| 4     | `stage4_*.py`                                                                                | two-sample MR, SuSiE-CS MR, cis-SMR, Steiger, coloc                                                       |
| 5     | `stage5_external_validation.py`, `stage5_fetch_druggability.py`, `stage5_final_synthesis.py` | zero-leakage external validation, Open Targets lookup, composite ranking                                  |
| 6     | `stage6_perturbation_validation.py`                                                          | GSE104795 (Ad-Zip8) and GSE104793 (IL-1beta) differential expression and GSEA                             |
| 7     | `stage7_md_*.py`, `stage7b`-\`stage7n\`                                                      | receptor preparation, membrane grafting, 2 x 20 ns MD, retention / occupancy / MM energy                  |
| 8     | `stage8_redock_full_length.py`, `stage8_pose_localisation.py`, `stage8_merge_redock.py`      | full-length re-docking of all 42 compounds                                                                |
| 9     | `stage9_multidonor_cartilage.py`                                                             | 10-donor cartilage re-analysis (GSE104782)                                                                |
| 10    | `stage10*.py`                                                                                | composition adjustment, null calibration (500 random pairs, 200 label permutations), protein-level checks |
| 21    | `stage21_external_immune_coupling.py`                                                        | shared-immune coupling recomputed in the external GPL570 series                                           |

Docking (`run_slc39a8_docking.py`, `analyze_docking_interactions.py`), figure building  
(`generate_manuscript_figures.py`, `generate_supplementary_figures.py`, `build_figure_s8.py`,  
`add_graphical_abstract.py`, `render_pymol_3d.py`) and the supplementary workbook  
(`build_supplementary_tables.py`) sit downstream of the stages above.  
`export_docx_submission_bundle.py` only assembles the submission files and is included for  
transparency; it is not needed to reproduce the results.

## Data sources (not redistributed)

**GEO (expression):** GSE55235, GSE55457, GSE89408, GSE77298, GSE82107, GSE114007, GSE200815,  
GSE152805, GSE104782, GSE104795, GSE104793.  
**BioProject / SRA (raw 10x):** PRJNA413833, PRJNA413832.  
**GWAS Catalog:** GCST90132223, GCST90132222, GCST90566800, GCST90134290, GCST90476383,  
GCST90018962, GCST90018967, GCST90018968.  
**eQTL Catalogue:** QTD000356, QTD000021, QTD000006, QTD000001, QTD000216.  
**AlphaFold DB:** Q9C0K1 (SLC39A8), P08651 (NFIC).  
**PRIDE:** PXD062696 (RA synovium LCM spatial proteome), PXD014666 (OA cartilage proteome).  
**PubChem:** CIDs for the 42-compound library are in `results_summary/docking/ligand_library.csv`.

Reference gene sets (LM22, DoRothEA, TRRUST, MCP-counter, MSigDB) are fetched by  
`download_references.py` and are not redistributed.

## Environment

Python 3.14 with the pinned packages in `env/requirements.txt` (full `pip freeze` in  
`env/environment.txt`). Key versions: gseapy 1.3.2, OpenMM 8.6.1, RDKit 2026.09.3, scanpy 1.13.0,  
harmonypy 0.0.10, scipy 1.18.1, scikit-learn 1.9.1. AutoDock Vina 1.2.5 is an external binary  
(shipped as `vina_1.2.5` by the authors, not bundled here); OpenBabel and PyMOL are used for  
receptor preparation and figure rendering only.

## Large files

| Item                                     | Size         | Where                   |
| ---------------------------------------- | ------------ | ----------------------- |
| MD trajectories (4 systems x 2 replicas) | ~1.5 GB each | on request              |
| MD system topologies / `system.xml`      | tens of MB   | on request              |
| Raw expression and single-cell matrices  | GB scale     | public accessions above |
| Docking poses (`.pdbqt`)                 | per compound | on request              |

## Licence

- Code: MIT — see `LICENSE`.
- Summary tables and documentation: CC BY 4.0 — see `LICENSE-DATA`.
- Third-party public data remain under their original licences.

## Citation

If you use this code, please cite the manuscript and this repository. A DOI will be minted through  
Zenodo at first release and inserted here (and in the manuscript's Data and Code Availability  
section):

```
10.5281/zenodo.25220058
```

## Contact

Chao Zhan, School of Acupuncture and Orthopedics, Hubei University of Chinese Medicine, E-mail: 130844188@qq.com — see `ZENODO_DEPOSIT.md` for the release  
checklist.

## Known limitations of this snapshot

- results_summary/md/replica_comparison.csv has been refreshed: its mm\_* columns now carry the  
  corrected per-ligand energies (Tasquinimod -137.8/-201.4, Meloxicam -195.5/-195.1, Deferasirox  
  -226.6/-233.9 kJ/mol), identical to mm_energy_summary*.csv and to the manuscript. Non-energy  
  columns (RMSD, centre-of-mass drift, contacts, distances) are unchanged.
- Several scripts contain absolute paths from the authoring machine; see  
  `data_dictionaries/ABSOLUTE_PATHS.md`. They are listed, not rewritten, to preserve provenance.
- `stage11`-\`stage20\` scripts edit manuscript DOCX files and belong to the writing workflow, not to  
  the numerical analysis; they are included so the final text can be traced to a commit.
