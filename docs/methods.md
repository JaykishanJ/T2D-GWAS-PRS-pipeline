# Methods — GWAS + PRS with SBayesR

This document describes the statistical models and software steps used in the pipeline.

## 1. Quality control (PLINK)

Standard per-sample and per-variant filters are applied before any association analysis:

| Filter | PLINK flag | Default | Purpose |
|--------|-----------|---------|---------|
| Sample missingness | `--mind` | 0.02 | Remove samples with >2% missing genotypes |
| SNP missingness | `--geno` | 0.02 | Remove SNPs with >2% missing genotypes |
| Minor allele frequency | `--maf` | 0.01 | Remove SNPs with MAF < 1% |
| Hardy-Weinberg equilibrium | `--hwe` | 1e-6 | Remove SNPs deviating from HWE |
| Sex check | `--check-sex` | optional | Identify sample sex discrepancies |
| Relatedness | KING `--king cut-off` | 0.05 | Flag related sample pairs |

These steps follow standard GWAS practice (e.g. Anderson et al., 2010; *PLINK* documentation).

## 2. Single-SNP association (GWAS)

PLINK performs one SNP at a time:

* **Quantitative trait:** linear regression (`--assoc`)
* **Binary trait:** logistic regression (`--logistic`)

Covariates (e.g. sex, age, principal components) are included via `--covar` / `--covar-name`. Each SNP yields an effect size, standard error, test statistic, and p-value.

## 3. Genomic relationship matrix (GCTA)

The GRM captures genome-wide genetic similarity between all pairs of samples. It is required for GREML heritability and for SBayesR. GCTA constructs it from QC'd genotypes using the method of Yang et al. (2011).

## 4. SNP heritability (GCTA-GREML)

GREML (Genomic-Relatedness-Matrix Restricted Maximum Likelihood) partitions phenotypic variance into:

* additive genetic variance captured by all SNPs (via the GRM)
* residual variance

SNP heritability is h²_snp = V_g / (V_g + V_e). This estimates how much of the trait's variation is tagged by the genotyped SNPs, not the total narrow-sense heritability.

## 5. SBayesR SNP effect estimation

SBayesR is a Bayesian variable-selection model implemented in GCTA. It assumes each SNP effect β_j comes from a mixture of four normal distributions:

β_j ~ π₀·N(0, 0) + π₁·N(0, σ₁²) + π₂·N(0, σ₂²) + π₃·N(0, σ₃²)

where component 0 has exactly zero effect and components 1–3 have small, medium, and large variances respectively. The mixture proportions π and component variances are estimated jointly across all SNPs via MCMC.

Key references:
* Mak TSH, et al. (2017). "Gene and pathway-based joint association analysis using summary association statistics." *Nature Genetics*.
* GCTA manual: https://cnsgenomics.com/software/gcta/#SbaysesR

The posterior mean effect for each SNP is written to `.snpRes`. These are the effect estimates used for PRS construction.

## 6. Polygenic risk score (PRS)

For each individual i, the PRS is:

PRS_i = Σ_j G_ij × β̂_j

where G_ij is the genotype (0/1/2) and β̂_j is the SBayesR posterior mean effect for SNP j. PLINK `--score` computes this directly from `.snpRes`.

Optionally, SNPs can be LD-clumped with PLINK before scoring so that only approximately independent SNPs contribute, reducing double-counting of correlated signals.

## 7. Simulated data (testing only)

`scripts/01_simulate_data.R` generates synthetic genotypes with block-like LD and a phenotype (or 21-trait T2D/biochemistry panel with `--biochem`) driven by causal SNPs with a target SNP heritability. This is for testing the pipeline end-to-end and should not be used on real data.

## Recommended citation

If you use SBayesR in published work, cite:

* Yang J, et al. (2011). Common SNPs explain a large proportion of the heritability for human height. *Nature Genetics*, 42(7), 565–569.
* Lloyd-Jones LR, et al. (2019). Improved polygenic prediction by Bayesian multiple regression on summary statistics. *Nature Communications*, 10, 5086.
* Yang J, et al. (2011). GCTA: a tool for genome-wide complex trait analysis. *American Journal of Human Genetics*, 88(1), 76–82.
