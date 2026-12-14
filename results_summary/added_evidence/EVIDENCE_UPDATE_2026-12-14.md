# 2026-12-14 补证据分析报告

脚本：`scripts/stage30_continuous_immune.py`、`scripts/stage31_donor_level_scrna.py`
输出目录：`results/added_evidence/`

## 1. 连续 shared-immune score（外部/多队列）

定义：发现期两队列用 11 个 Shared_Core ssGSEA NES 的原始均值（与稿件 `Mean_Shared_Immune_Score` 一致）；外部 GPL570 用同一 11 个 feature 的 cohort 内 z 均值（与 `stage21_external_immune_coupling.py` 一致）。

四队列独立相关性（all samples，Pearson r）：

| cohort | n | NFIC r (P) | SLC39A8 r (P) |
|---|---:|---|---|
| GSE55235+GSE55457 | 63 | -0.498 (3.3e-5) | +0.659 (4.3e-9) |
| GSE89408 | 218 | -0.646 (3.9e-27) | +0.831 (5.4e-57) |
| GSE77298 | 23 | -0.747 (<1e-5) | +0.382 (0.072) |
| GSE82107 | 17 | -0.475 (0.054) | +0.262 (0.309) |

随机效应 Fisher-z meta（4 个独立队列）：
- NFIC: pooled r = -0.611 (95% CI -0.700 to -0.502), P = 1.05e-18, I² = 26.5%
- SLC39A8: pooled r = +0.612 (95% CI 0.285 to 0.812), P = 8.67e-4, I² = 88.0%

OA-only 连续 score：
- GSE89408 OA (n=22): NFIC r = -0.628 (P=0.0018); SLC39A8 r = +0.774 (P<0.001)
- GSE82107 OA (n=10): NFIC r = -0.443 (P=0.199); SLC39A8 r = +0.483 (P=0.158)
- Discovery microarray OA (n=20): NFIC r = -0.354 (P=0.126); SLC39A8 r = +0.302 (P=0.196)

Binary subtype counts:
- GSE89408 OA: High 12 / Low 10
- Discovery microarray OA: High 1 / Low 19
结论：连续 score 的跨队列耦合有 meta 支持（尤其 NFIC），但 **binary high-inflammation subtype 在 discovery microarray 中不复现**；在 20 例 microarray OA 中连续 score 的相关性也不显著。稿件中“KOA synovium split into high/low”应限定为 GSE89408，不能把 binary subtype 说成跨平台重复；外部/多队列证据应改用连续 score 的 meta 分析。

## 2. Donor-level single-cell

数据：GSE200815 (2 RA donors: RA_856, RA_884) + GSE152805 (3 KOA donors: KOA_SY113, KOA_SY116, KOA_SY118)，11,625 synovial cells。

供体水平（donor means；2 vs 3 donors，exact permutation 的最小双侧 P = 0.1，因而任何比较都无法达到 P<0.05）：

| cell type | gene | RA mean | KOA mean | donor AUC (RA>KOA) | perm P | cell-level P |
|---|---|---:|---:|---:|---:|---:|
| FLS | NFIC | 0.802 | 1.162 | 0.000 | 0.1 | 3.6e-99 |
| FLS | SLC39A8 | 0.098 | 0.112 | 0.000 | 0.1 | 0.0032 |
| Macrophage | SLC39A8 | 0.519 | 0.173 | 1.000 | 0.1 | 3.8e-67 |
| Macrophage | S100A9 | 1.298 | 0.564 | 1.000 | 0.1 | 4.4e-108 |
| T cell | NFIC | 0.093 | 0.242 | 0.167 | 0.6 | 1.2e-5 |
| Macrophage | NFIC | 0.405 | 0.360 | 0.667 | 0.6 | 0.84 |

结论：
- FLS NFIC 与 Macrophage SLC39A8/S100A9 在所有 2×3 donor 组合上方向一致（donor AUC 0 或 1），但只有 2 vs 3 donors，permutation P 只能到 0.1；方向性证据支持，但不能给出 donor-level 显著性。
- T cell NFIC 的 donor-level 方向不一致（AUC 0.167, P=0.6），不应作为主结论；cell-level P=1.2e-5 是细胞级伪重复。
- 建议在正文/图注明确：细胞级 P 值不能当 donor-level 证据；主文只报告 FLS NFIC 和 macrophage SLC39A8/S100A9 的 donor-level 方向与效应量；T cell 的 claim 降级或删除。

## 3. 共享多基因/LDSC 状态

- `eur_w_ld_chr`（1000G EUR HDD LD scores, 66 MB）已下载并解压到 `data/ldsc/eur_w_ld_chr/`。
- `ldsc` 2.0.1 Python 包已装到 `_review_tmp/ldsc_nodeps`（无依赖模式；核心 `ldscore` 可 import）。
- 但 RA (GCST90132223, 365 MB) 与 KOA (GCST90566800, 1.12 GB) 的 full harmonized sumstats 未能下载完成：EBI HTTP range 速度约 0.2–0.4 MB/s，后台 32/48 线程任务多次 0 parts/停滞。**LDSC 目前没有跑出结果**。
- 已确认 RA/KOA lead SNP 的 overlap：38 RA vs 68 KOA instruments，±250 kb 仅 1 对（RA rs2812378/CCL21 vs KOA rs2281997/ENHO，188 kb），±1 Mb 2 对；only a locus-level observation, not a substitute for LDSC.
- 待办：拿到两个 `.h.tsv.gz`（或用户提供本地路径）后运行 LDSC；在此之前，摘要/结论的“not shared polygenic liability”必须改为“no detectable causal effect; shared polygenicity not tested”。

## 4. NFIC public perturbation/ChIP 检索

见同目录 `nfic_public_search.md`（由 nfic-search subagent 生成；若文件尚未出现，说明网络查询仍在进行/未完成）。
