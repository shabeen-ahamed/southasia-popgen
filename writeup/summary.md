# South Asian Population Structure & GWAS Confounding Demo (1000 Genomes Phase 3)

## 1. Dataset & Scope Caveats
- **Source:** Public 1000 Genomes Project Phase 3 (GRCh37) chromosome 22 genotypes and a targeted 20 kb slice around *HBB* on chromosome 11 (`11:5240000-5260000`).
- **Cohort (`n = 799`):** Five South Asian groups (`GIH` n=103, `PJL` n=96, `BEB` n=86, `STU` n=102, `ITU` n=102; total `SAS = 489`) and three continental comparison groups (`YRI` n=108, `CEU` n=99, `CHB` n=103).
- **Important Scope Note:** These small recruited 1000 Genomes cohorts describe **only these specific samples**—not India or South Asia as a whole. All GWAS phenotypes are **synthetic simulations** used to demonstrate population-stratification control.

## 2. Quality Control & LD Pruning (Chromosome 22)
- Imported `1,055,452` biallelic SNPs across `799` individuals into PLINK 2.
- Applied variant/sample QC (`--maf 0.05 --geno 0.02 --mind 0.02 --hwe 1e-6 midp`), retaining `83,447` common SNPs.
- Applied LD pruning (`--indep-pairwise 50 5 0.2`), retaining **`6,764` independent SNPs** (`6,205` in the SAS-only subset).

## 3. Key Quantitative Findings
1. **Continental & Regional PCA (`Figures 1 & 3`):**
   - Across all 8 populations, `PC1` separates African (`YRI`) from non-African groups, and `PC2` separates European (`CEU`) from East Asian (`CHB`), with the five South Asian cohorts forming one cohesive overlapping cluster intermediate between `CEU` and `CHB`.
   - Zooming into the `489` South Asian samples reveals a subtle north-west-to-east/south gradient along SAS-only `PC1` (mean `PC1`: `GIH +0.0414`, `PJL +0.0192`, `ITU -0.0182`, `STU -0.0188`, `BEB -0.0271`).
2. **Pairwise Hudson $F_{st}$ (`Figure 2`):**
   - Differentiation among the five South Asian groups on chromosome 22 is very low (**`0.0009` to `0.0048`**), compared to **`0.030–0.042`** vs `CEU`, **`0.055–0.073`** vs `CHB`, and **`0.119–0.123`** vs `YRI` (`0.165` for `CHB–YRI`).
3. **Ancestry Proportions (`Figure 4`):**
   - Soft-assignment `k-means` clustering across top-10 PCs (`K=2..5`) cleanly resolves continental ancestry components at `K=3..4` and illustrates shared ancestry profiles across the five South Asian cohorts.
4. **Targeted *HBB* Variant Check (`11:5240000-5260000`):**
   - **HbS (`rs334`, `11:5248232`, `T>A`):** `30/216` alleles in `YRI`; `0/978` across the five South Asian cohorts, `0/198` in `CEU`, `0/206` in `CHB`.
   - **HbE (`rs33950507`, `11:5248155`, `C>G`):** `3/206` alleles in `GIH`, `1/192` in `PJL` and `2/172` in `BEB`; `0` in `STU`, `ITU`, `CEU`, `CHB` and `YRI`.
   - **IVS-I-5 (`rs33915217`, `11:5248159`, `C>T`):** `0` alleles across all `799` individuals (`0/1598`).
5. **Simulated GWAS & Stratification Control (`Figures 5 & 6`):**
   - **Causal trait (`PC1–PC5` covariates):** $\lambda_{GC} = 0.92$, `2` genome-wide significant SNPs ($p < 5 \times 10^{-8}$) at the planted locus.
   - **Ancestry-confounded trait (no covariates):** $\lambda_{GC} = 20.52$, **`1,609` false-positive hits** ($p < 5 \times 10^{-8}$).
   - **Ancestry-confounded trait (`PC1–PC5` covariates):** $\lambda_{GC} = 1.01$, **`0` false-positive hits**.
