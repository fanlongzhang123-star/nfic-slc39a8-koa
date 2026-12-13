# results_summary — provenance and caveats

Each subdirectory mirrors a `results/` subdirectory of the authoring project. Files were copied
unmodified; nothing here is recomputed for the release.

| Folder | Source in the project | What it backs |
|---|---|---|
| `stage1/` | `results/stage1/*_meta.csv` | cohort membership and group labels (five datasets, n = 359) |
| `stage2/` | `results/stage2/` | deconvolution per sample, consensus subtypes, Shared_Core concordance, all pairwise immune statistics |
| `stage3/` | `results/stage3/` | Candidate_Set_1 (289 genes), four-algorithm ML ranking with RRA, 26 master-TF regulons, pathway enrichment |
| `stage5/` | `results/stage5/` | external-cohort validation, shared-immune coupling in the GPL570 series, composite priority ranking, literature-novelty audit |
| `hardening/` | `results/hardening/` | composition-adjusted coefficients, null calibration, protein-level pairs, within-celltype contrasts |
| `perturbation/` | `results/perturbation/` | Tables S23 and S23b (focal genes, module GSEA with cell-cycle depletion) |
| `docking/` | `results/docking/` | 42-compound Vina screen, per-residue 3D contacts, ligand library with CIDs and descriptors |
| `docking_full/` | `results/docking_full/` | full-length re-docking scores and pose localisation |
| `md/` | `results/md/analysis/` | membrane-MD energy, occupancy, pore distance, replica comparisons |
| `scrna/` | `results/scrna/` | GSE104782 10-donor cartilage summary |

## External shared-immune coupling (stage21)

`stage5/external_immune_coupling_tests.csv` is the **recomputation** of the external GPL570
statistics, written by `scripts/stage21_external_immune_coupling.py`. The v17 manuscript sentence
carried numbers that could not be regenerated from the deposited matrices, so this table is the
authoritative source for the revised text. Pearson is the primary statistic (matching the
discovery-cohort convention); Spearman is given as sensitivity.

| Contrast | n | Pearson r | P | Spearman rho |
|---|---|---|---|---|
| NFIC vs shared immune z, GSE77298 + GSE82107 | 40 | −0.639 | 8.94e-06 | −0.652 |
| SLC39A8 vs shared immune z, GSE77298 + GSE82107 | 40 | +0.334 | 0.0349 | +0.310 |
| NFIC vs shared immune z, GSE82107 (all) | 17 | −0.475 | 0.0541 | −0.486 |
| NFIC vs shared immune z, GSE82107 (OA only) | 10 | −0.443 | 0.1993 | −0.564 |
| SLC39A8 vs shared immune z, GSE82107 (OA only) | 10 | +0.483 | 0.1576 | +0.067 |

`external_immune_coupling_group_means.csv` gives the per-group means (GSE82107: Normal −0.416,
OA +0.291; GSE77298: Normal −0.836, RA +0.366). `external_immune_coupling_per_sample.csv` carries
the per-sample z-scores so every correlation above can be re-derived without re-running ssGSEA.

## Known issue: replica_comparison.csv

`md/replica_comparison.csv` holds the **first-pass** `mm_mean_kjmol` / `mm_sd_kjmol` /
`lj_mean_kjmol` / `coul_mean_kjmol` columns from the original energy extraction. An atom-set bug in
that extraction (the receptor atom set included non-receptor atoms for some systems) made the
absolute values wrong — most visibly a positive total for Deferasirox.

**Do not use those four columns.** The corrected values, which are the ones reported in the
manuscript, are in:

* `md/mm_energy_summary.csv` (replica 1, 100 frames) — Tasquinimod −137.8 ± 42.2, Meloxicam
  −195.5 ± 30.1, Deferasirox −226.6 ± 14.6 kJ/mol
* `md/mm_energy_summary_replica.csv` and `md/mm_energy_replica_tests.csv` (replica 2 and the
  cross-replica tests)
* `md/mm_energy_blocks.csv` is not shipped; per-block means are reproducible from
  `scripts/stage7h_mm_energy.py` after the fix.

Every other column of `replica_comparison.csv` (RMSD, centre-of-mass drift, contact fractions, pore
distances) was computed independently of the energy code and is valid.
