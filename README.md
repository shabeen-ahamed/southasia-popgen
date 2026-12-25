# southasia-popgen

Independent computational re-analysis of **1000 Genomes Project Phase 3** chromosome 22 genotypes (`n = 799` across `GIH, PJL, BEB, STU, ITU` and `YRI, CEU, CHB`) plus a targeted *HBB* locus slice (`11:5240000-5260000`), built with **PLINK 2**, **bcftools/tabix**, and **Python**.

## Repository Layout
- `metadata/` — Sample lists (`keep_iid.txt`, `keep_sas.txt`, `pop_8pops.tsv`)
- `scripts/` — Reproducible Python scripts for PCA, Hudson $F_{st}$, *HBB* allele counts, ancestry clustering, and simulated GWAS benchmarking
- `results/tables/` — Summary tables (`chr22_fst.fst.summary`, `hbb_variant_counts.tsv`, PCA eigenvectors/eigenvalues)
- `results/figures/` — All 6 publication-quality figures (`pca_8pops.png`, `fst_heatmap.png`, `pca_southasia.png`, `admixture_k2_to_k5.png`, `gwas_manhattan.png`, `gwas_qq.png`)
- `writeup/summary.md` — Full methods, quantitative results, and scope caveats

> **Note:** Raw genotype files (`data/`) are excluded via `.gitignore` and can be regenerated directly from the 1000 Genomes FTP using the pipeline steps.
