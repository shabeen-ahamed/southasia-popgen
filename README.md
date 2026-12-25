# southasia-popgen

Independent computational re-analysis of **1000 Genomes Project Phase 3** chromosome 22 genotypes (`n = 799` across `GIH, PJL, BEB, STU, ITU` and `YRI, CEU, CHB`) plus a targeted *HBB* locus slice (`11:5240000-5260000`), built with **PLINK 2**, **bcftools/tabix**, and **Python**.

> **Scope Caveat:** These small recruited 1000 Genomes cohorts describe **only these specific samples**—not India or South Asia as a whole. All GWAS phenotypes are **synthetic simulations** used to demonstrate population-stratification control.

---

## Key Quantitative Summary

| Analysis Module | Metric / Result |
| :--- | :--- |
| **Dataset & QC** | `799` samples (`489` SAS + `310` continental); `1,055,452` biallelic SNPs → `83,447` QC SNPs → **`6,764` LD-pruned SNPs** |
| **Hudson $F_{st}$ (chr22)** | Within South Asia: **`0.0009 – 0.0048`** \| Cross-continent: **`0.030 – 0.165`** |
| **Targeted *HBB* Counts** | HbS (`rs334`): `30/216` YRI, `0/978` SAS \| HbE (`rs33950507`): `5/172` BEB, `1/204` STU \| IVS-I-5: `0/1598` |
| **Simulated GWAS Control** | Naive confounded scan: $\lambda_{GC} = 20.52$ (**`1,609` false positives**) → PC1–5 adjusted: $\lambda_{GC} = 1.01$ (**`0` false positives**) |

---

## Results Gallery

### 1. Continental & South-Asia-Only PCA

| 8-Population Structure (`n = 799`) | South-Asia-Only Zoom (`n = 489`) |
| :---: | :---: |
| ![8-Population PCA](results/figures/pca_8pops.png) | ![South-Asia-Only PCA](results/figures/pca_southasia.png) |

### 2. Pairwise Hudson $F_{st}$ & Ancestry Clustering (`K = 2..5`)

| Pairwise Hudson $F_{st}$ Matrix | Soft-Assignment Ancestry (`K = 2..5`) |
| :---: | :---: |
| ![Hudson Fst Heatmap](results/figures/fst_heatmap.png) | ![Ancestry Proportions](results/figures/admixture_k2_to_k5.png) |

### 3. Simulated GWAS & Stratification Control

| 3-Panel Manhattan Comparison | QQ Plot & Genomic Inflation ($\lambda_{GC}$) |
| :---: | :---: |
| ![GWAS Manhattan](results/figures/gwas_manhattan.png) | ![GWAS QQ Plot](results/figures/gwas_qq.png) |

---

## Repository Layout
- `metadata/` — Sample lists (`keep_iid.txt`, `keep_sas.txt`, `pop_8pops.tsv`)
- `scripts/` — Reproducible Python scripts for PCA, Hudson $F_{st}$, *HBB* allele counts, ancestry clustering, and simulated GWAS benchmarking
- `results/tables/` — Summary tables (`chr22_fst.fst.summary`, `hbb_variant_counts.tsv`, PCA eigenvectors/eigenvalues)
- `results/figures/` — All 6 publication-quality figures (`180 DPI`)
- `writeup/summary.md` — Full methods, quantitative results, and scope caveats
