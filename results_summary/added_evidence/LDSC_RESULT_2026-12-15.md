# LDSC cross-trait genetic correlation: RA (GCST90132223) vs primary KOA (GCST90566800)

Date: 2026-12-15. LDSC v2.0.0 with 1000 Genomes European LD scores (`data/ldsc/eur_w_ld_chr/`, HapMap3 SNPs).

## Inputs / munging
- RA (GCST90132223): 12,651,485 harmonized rows; 1,282,434 HapMap3 SNPs retained; N_eff = 4/(1/22,350 + 1/74,823) = 68,837.8; Z = beta/SE.
- KOA (GCST90566800): 21,617,739 harmonized rows (multiple cohort-level rows per variant). One row per HapMap3 SNP was retained using the largest effective N (4/(1/NCASES + 1/NCONTROLS)); 1,286,867 SNPs. `standard_error` was NA throughout, so SE was derived from the reported 95% CI: SE = [ln(CI_upper) − ln(CI_lower)] / (2 × 1.959964); Z = ln(OR)/SE.
- Allele matching: single-base A/C/G/T alleles only; 1,176,214 SNPs with valid alleles in the primary RA–KOA rg run.

## Results
| Analysis | h2 RA (SE) | h2 KOA (SE) | rg (SE) | P | gcov intercept (SE) |
|---|---|---|---|---|---|
| Primary | 0.1889 (0.0256) | 0.0727 (0.0027) | 0.0584 (0.0240) | 0.0150 | 0.0240 (0.0055) |
| Excluding MHC (chr6:25–35 Mb) | 0.1885 (0.0255) | 0.0724 (0.0028) | 0.0559 (0.0242) | 0.0208 | 0.0244 (0.0056) |

Interpretation: a small positive genome-wide genetic correlation exists; it is robust to excluding the MHC. The significant cross-trait intercept is consistent with the documented partial sample overlap between the RA and KOA GWAS (UK Biobank and other biobanks). The forward MR estimate remained null; the small shared polygenic component does not by itself explain the synovial switch.

## Software compatibility patches
LDSC v2.0.1 was installed with `--no-deps`; `bitarray` was installed separately. For Python 3.14/pandas 3/numpy 2, the following compatibility patches were made in `_review_tmp/ldsc_nodeps`:
- `ldscore/parse.py`: `pd.read_csv(..., sep=r"\s+")` instead of `delim_whitespace=True`.
- `ldscore/sumstats.py`: apply `_filter_alleles` index to `alleles` before `_align_alleles`.
- `ldscore/regressions.py`: convert 1-element arrays with `np.asarray(...).ravel()[0]` before `float`.

## Reproducibility commands
See `scripts/download_full_sumstats.py`, `scripts/stage40_munge_ldsc.py`, `scripts/stage41_ldsc_nomhc.py`; LDSC logs in this directory (`ldsc_RA_KOA_rg.log`, `ldsc_RA_KOA_rg_noMHC.log`, `ldsc_RA_h2_run.log`, `ldsc_KOA_h2_run.log`).
