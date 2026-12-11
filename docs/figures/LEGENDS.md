# Pipeline Figure Legends

All figures are generated deterministically (`set.seed(42)`) as both PDF and PNG via `make figures` (`scripts/utils/generate_figures.R`).

| Figure | Script / Inputs | Description |
|---|---|---|
| `workflow_overview.jpg` | Pipeline overview | Main end-to-end architecture diagram covering raw genotypes/summary stats/LD reference, QC, GRM/PCA, GREML heritability, SBayesR, PRS evaluation, and publication outputs. |
| `01_qc_diagnostics.{pdf,png}` | `02_plink_qc.sh` (`.smiss`, `.vmiss`, `.afreq`, `.het`) | Sample and SNP missingness distributions (`0.02` thresholds), post-QC MAF spectrum (`0.01`), and heterozygosity $F$ vs. call rate ($\pm 3\text{ SD}$). |
| `02_qc_attrition_pca.{pdf,png}` | `02_plink_qc.sh` (`.qc_attrition.txt`) & `04_gcta_grm.sh` (`.pca.eigenvec`) | Step-by-step variant and sample attrition across QC filters, paired with `PC1` vs `PC2` population structure scatter. |
| `03_gwas_manhattan_qq.{pdf,png}` | `03_plink_gwas.sh` (`.glm.linear` / `.glm.logistic.hybrid`) | Genome-wide $-\log_{10}(P)$ Manhattan plot ($5\times 10^{-8}$ and $1\times 10^{-5}$ lines) and QQ plot with $\lambda_{\text{GC}}$. |
| `04_harmonization.{pdf,png}` | `06_gcta_sbayesr.sh` (`.af_concordance.tsv`, `.harm_stats.tsv`) | Non-palindromic allele-matched AF concordance scatter ($y=x$, Pearson $r$) and exact/swapped/flipped/mismatch/palindromic breakdown. |
| `05_prs_evaluation.{pdf,png}` | `07_prs_from_sbayesr.sh` (`.sscore` / `.profile` + `.pheno`) | 4-panel binary PRS evaluation: ROC curve (AUC + 95% CI), decile calibration plot (with 95% CI & bin counts), case/control PRS density, and decile odds ratios vs. decile 1. |
| `06_null_controls.{pdf,png}` | `07_prs_from_sbayesr.sh` + `tests/test_null_controls.sh` | 200-permutation phenotype null AUC distribution vs. `0.50` and observed AUC. |
| `07_sbayesr_internals.{pdf,png}` | `06_gcta_sbayesr.sh` (`.snpRes`) | Posterior inclusion probability (PIP) distribution, per-chromosome genetic variance share, and $|\hat{\beta}|$ vs. MAF. |
| `08_clinical_utility.{pdf,png}` | `07_prs_from_sbayesr.sh` (`.sscore` + `.pheno` + `.covar`) | 5-fold out-of-fold CV decision curve analysis (net benefit at 5%/10% annotated), quintile odds ratio vs. middle quintile, and OOF reclassification (continuous NRI & IDI with 100-bootstrap 95% CI). |
| `09_regional_loci.{pdf,png}` | `03_plink_gwas.sh` (`.glm.*` / `.assoc.*`) | Regional $-\log_{10}(P)$ vs. position (no LD coloring without an LD panel) around *TCF7L2* (chr10) and *KCNQ1* (chr11), or the top 2 lead loci labeled by chromosome, lead SNP ID, and $P$-value. |
| `10_cross_ancestry.{pdf,png}` | `07_prs_from_sbayesr.sh` (`--ancestry-col`) | Requires `--ancestry-col` ($\ge 2$ strata with $n \ge 20$, $\ge 10$ cases, $\ge 10$ controls); plots ancestry-stratified AUC (95% CI) and overlaid calibration curves. |
