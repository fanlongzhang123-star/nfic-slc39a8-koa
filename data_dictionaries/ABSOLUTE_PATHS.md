# Scripts with hard-coded absolute paths

Scan of `scripts/` for Windows drive-letter paths. Listed, not rewritten, so the released
code stays byte-identical to what produced the manuscript numbers.

74 lines in 28 of the 100 scripts are affected; the other 72 use only relative paths.

Most files point at the original authoring checkout `d:\Antigravity-------01\ra_koa_study`;
a few point at the current working copy `D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study`.
Re-running elsewhere needs those constants edited or the same layout recreated.

## Root prefixes seen

- `d:\Antigravity-------01\ra_koa_study` (72 occurrences)
- `C:\Users\12137` (1 occurrences)
- `D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study` (1 occurrences)

## Files

| Script | Line(s) | First offending line |
|---|---|---|
| `analyze_docking_interactions.py` | 12, 15 | L12: `DOCK_DIR = r"d:\Antigravity-------01\ra_koa_study\results\docking"` |
| `download_bulk_and_probe.py` | 4 | L4: `data_dir = r"d:\Antigravity-------01\ra_koa_study\data"` |
| `download_eqtl_cs.py` | 7 | L7: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `download_references.py` | 5 | L5: `REF_DIR = r"d:\Antigravity-------01\ra_koa_study\data\references"` |
| `download_scrna.py` | 4 | L4: `SC_DIR = r"d:\Antigravity-------01\ra_koa_study\data\scrna"` |
| `export_plot_caches.py` | 13 | L13: `ROOT = r"d:\Antigravity-------01\ra_koa_study"` |
| `fetch_docking_and_ligands.py` | 8 | L8: `DOCK_DIR = r"d:\Antigravity-------01\ra_koa_study\results\docking"` |
| `generate_supplementary_figures.py` | 17, 21 | L17: `ROOT = r"d:\Antigravity-------01\ra_koa_study"` |
| `inspect_slc39a8_pore.py` | 5 | L5: `"SLC39A8", r"d:\Antigravity-------01\ra_koa_study\results\option_a\SLC39A8_Q9C0K1_AF.pdb"` |
| `option_a_deep_analysis.py` | 21, 23, 24, 25, 26, 27 | L21: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `option_a_fetch.py` | 10, 11 | L10: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `option_a_fetch_rep.py` | 8, 9 | L8: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `run_slc39a8_docking.py` | 15, 19, 25 | L15: `DOCK_DIR = r"d:\Antigravity-------01\ra_koa_study\results\docking"` |
| `stage1_preprocess.py` | 11, 12, 13 | L11: `DATA_DIR = r"d:\Antigravity-------01\ra_koa_study\data"` |
| `stage2_immune_infiltration.py` | 17, 18, 19, 20 | L17: `S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"` |
| `stage3_bulk_screening.py` | 20, 21, 22, 23 | L20: `S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"` |
| `stage3_scrna_integration.py` | 16, 17, 18, 19, 20 | L16: `SC_DIR = r"d:\Antigravity-------01\ra_koa_study\data\scrna"` |
| `stage3_upstream_regulators.py` | 12, 13, 14, 15, 16 | L12: `S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"` |
| `stage4_fetch_fast.py` | 8 | L8: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage4_fetch_genetic_data.py` | 9 | L9: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage4_fetch_immune_and_ld.py` | 11, 143 | L11: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage4_heidi_and_mediation.py` | 15, 18, 19 | L15: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage4_part1_ra_koa_and_cs_mr.py` | 9, 11 | L9: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage4_smr_coloc_cis_mr.py` | 9, 11 | L9: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage5_external_validation.py` | 15, 16, 17, 18 | L15: `S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"` |
| `stage5_fetch_druggability.py` | 6, 7, 11, 12 | L6: `GWAS_DIR = r"d:\Antigravity-------01\ra_koa_study\data\gwas"` |
| `stage5_final_synthesis.py` | 15, 16, 17, 18, 19, 20 | L15: `S1_DIR = r"d:\Antigravity-------01\ra_koa_study\results\stage1"` |
| `stage7l_replica_status.py` | 6 | L6: `ROOT = r"D:\dsh-fdsfhsdkf------dijfidh\ra_koa_study"` |

## Suggested refactor (not applied)

```python
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
OUT_DIR  = ROOT / "results" / "stage1"
```

Every script already isolates DATA_DIR / OUT_DIR / FIG_DIR, so the substitution is mechanical.
