# southasia-popgen

Independent computational re-analysis of **1000 Genomes Project Phase 3** chromosome 22 genotypes (`n = 799` across `GIH, PJL, BEB, STU, ITU` and `YRI, CEU, CHB`) plus a targeted *HBB* locus slice (`11:5240000-5260000`), built with **PLINK 2**, **bcftools/tabix**, and **Python**.

> **Scope Caveat:** These small recruited 1000 Genomes cohorts describe **only these specific samples**—not India or South Asia as a whole. All GWAS phenotypes are **synthetic simulations** used to demonstrate population-stratification control.

---

## Key Quantitative Summary

| Analysis Module | Metric / Result |
| :--- | :--- |
| **Dataset & QC** | `799` samples (`489` SAS + `310` continental); `1,055,452` biallelic SNPs → `83,447` QC SNPs → **`6,764` LD-pruned SNPs** |
| **Hudson $F_{st}$ (chr22)** | Within South Asia: **`0.0009 – 0.0048`** \| Cross-continent: **`0.030 – 0.165`** |
| **Targeted *HBB* Counts** | HbS (`rs334`): `30/216` YRI, `0/978` SAS \| HbE (`rs33950507`): `3/206` GIH, `1/192` PJL, `2/172` BEB, `0/204` STU \| IVS-I-5: `0/1598` |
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

## How to run

Run every command from the repository root. The raw 1000 Genomes files are large and are not stored here (`data/` is listed in `.gitignore`). The PCA, Fst and ancestry figures can be redrawn from the committed tables straight after cloning; the simulated GWAS and the *HBB* counts need the downloaded genotypes.

### 1. Install tools

- **PLINK 2**, **bcftools** and **tabix/bgzip** (for example `conda install -c bioconda plink2 bcftools htslib`)
- Python packages:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
mkdir -p data
```

### 2. Download the 1000 Genomes Phase 3 data

```bash
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502
curl -o data/chr22.vcf.gz $BASE/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz

# Targeted HBB slice on chromosome 11 (only this small region is downloaded)
tabix -h $BASE/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz 11:5240000-5260000 \
  | bgzip > data/hbb_region_all.vcf.gz
```

### 3. Chromosome 22 QC, LD pruning, PCA and Hudson Fst (PLINK 2)

```bash
# Keep the 799 samples in the 8 populations and biallelic SNPs only
plink2 --vcf data/chr22.vcf.gz --max-alleles 2 --snps-only just-acgt \
  --keep metadata/keep_iid.txt --make-pgen --out data/chr22_8pops

# Variant and sample QC (retains 83,447 common SNPs)
plink2 --pfile data/chr22_8pops --maf 0.05 --geno 0.02 --mind 0.02 --hwe 1e-6 midp \
  --make-pgen --out data/chr22_qc

# LD pruning (retains 6,764 independent SNPs)
plink2 --pfile data/chr22_qc --indep-pairwise 50 5 0.2 --out data/chr22_prune
plink2 --pfile data/chr22_qc --extract data/chr22_prune.prune.in \
  --make-pgen --out data/chr22_pruned

# PCA on all 8 populations, and on the 489 South Asian samples only
plink2 --pfile data/chr22_pruned --pca 10 --out results/tables/chr22_pca
plink2 --pfile data/chr22_pruned --keep metadata/keep_sas.txt --pca 10 \
  --out results/tables/chr22_sas_pca

# Pairwise Hudson Fst between populations
plink2 --pfile data/chr22_pruned --fst POP method=hudson report-variants \
  --pheno metadata/pop_8pops.tsv --pheno-name POP --out results/tables/chr22_fst
```

### 4. Targeted *HBB* allele counts (bcftools)

```bash
# Keep only the same 799 samples, then count ALT alleles per population
tail -n +2 metadata/keep_iid.txt > data/keep_iid_samples.txt
bcftools view -S data/keep_iid_samples.txt --force-samples data/hbb_region_all.vcf.gz \
  -Oz -o data/hbb_region.vcf.gz
python scripts/hbb_counts.py    # writes results/tables/hbb_variant_counts.tsv
```

### 5. Simulated GWAS (synthetic phenotypes)

```bash
python scripts/sim_gwas.py      # writes data/sim_pheno.tsv and data/sim_covar.tsv

# Causal trait, adjusted for PC1-PC5
plink2 --pfile data/chr22_pruned --glm allow-no-covars hide-covar \
  --pheno data/sim_pheno.tsv --pheno-name Y_causal \
  --covar data/sim_covar.tsv --covar-name PC1-PC5 \
  --out results/tables/gwas_causal

# Ancestry-confounded trait, no covariates
plink2 --pfile data/chr22_pruned --glm allow-no-covars \
  --pheno data/sim_pheno.tsv --pheno-name Y_conf \
  --out results/tables/gwas_conf_naive

# Ancestry-confounded trait, adjusted for PC1-PC5
plink2 --pfile data/chr22_pruned --glm allow-no-covars hide-covar \
  --pheno data/sim_pheno.tsv --pheno-name Y_conf \
  --covar data/sim_covar.tsv --covar-name PC1-PC5 \
  --out results/tables/gwas_conf_adj
```

`scripts/plot_gwas.py` reads the association results `results/tables/gwas_causal.Y_causal.glm.linear`, `results/tables/gwas_conf_naive.Y_conf.glm.linear` and `results/tables/gwas_conf_adj.Y_conf.glm.linear`.

### 6. Figures

```bash
python scripts/plot_pca.py         # results/figures/pca_8pops.png
python scripts/plot_pca_sa.py      # results/figures/pca_southasia.png
python scripts/plot_fst.py         # results/figures/fst_heatmap.png
python scripts/plot_admixture.py   # results/figures/admixture_k2_to_k5.png
python scripts/plot_gwas.py        # results/figures/gwas_manhattan.png and gwas_qq.png
```

## Repository Layout
- `LICENSE` — MIT license
- `requirements.txt` — Python packages used by the scripts
- `metadata/` — Sample lists (`keep_iid.txt`, `keep_sas.txt`, `pop_8pops.tsv`)
- `scripts/` — Reproducible Python scripts for PCA, Hudson $F_{st}$, *HBB* allele counts, ancestry clustering, and simulated GWAS benchmarking
- `results/tables/` — Summary tables (`chr22_fst.fst.summary`, `hbb_variant_counts.tsv`, PCA eigenvectors/eigenvalues)
- `results/figures/` — All 6 publication-quality figures (`180 DPI`)
- `writeup/summary.md` — Full methods, quantitative results, and scope caveats
