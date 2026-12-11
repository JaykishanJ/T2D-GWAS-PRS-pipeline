# PRS-RS & STREGA Reporting Checklist

Maps the **PRS Reporting Standards (PRS-RS; Wand et al., 2021)** and **STREGA** reporting items to pipeline outputs and required study-specific inputs.

## 1. Pipeline-Generated Items

| Domain | Item | Pipeline Output / Flag |
|---|---|---|
| **Genotyping & QC (STREGA)** | Sample/variant call rates, MAF, HWE, heterozygosity, relatedness | `02_plink_qc.sh` → `<out>.qc_attrition.txt`, `<out>.smiss`/`.vmiss`/`.afreq`/`.het`, `<out>_summary.pdf` |
| **Sex & Relatedness (STREGA)** | X-chromosome sex check & KING pruning | `02_plink_qc.sh` (`--check-sex`, `--king 0.05`) |
| **Population Stratification** | GRM & 20 genetic principal components | `04_gcta_grm.sh` (`--pca`) → `<out>.pca.eigenval`/`.eigenvec` |
| **GWAS & Harmonization** | Allele/strand match, palindromic drops, AF correlation, $\lambda_{\text{GC}}$ | `06_gcta_sbayesr.sh` logs + `<out>.ma` |
| **PRS Construction** | Bayesian SBayesR weights, mixture $\pi/\gamma$, MCMC length | `06_gcta_sbayesr.sh` → `<out>.snpRes`, `<out>.parRes`, `<out>.log` |
| **Missing Data & Overlap** | Non-overlapping discovery/target IDs, complete-case evaluation counts | `07_prs_from_sbayesr.sh` (`--discovery-fam`), `n=` reported |
| **Discrimination** | Marginal AUC, $R^2_{\text{obs}}$, liability-scale $R^2_{\text{liab}}$ | `07_prs_from_sbayesr.sh` (`--prevalence K`) |
| **Incremental Value** | Covariate-adjusted $\Delta R^2$ over age, sex, PCs | `07_prs_from_sbayesr.sh` (`--covar`, `--covar-name`) |
| **Calibration & Risk Stratification** | Standardized PRS logistic intercept, log-OR slope, top-vs-bottom decile OR | `07_prs_from_sbayesr.sh` evaluation output |
| **Software Provenance** | Pinned tool versions & conda environment | `environment.yml` + PLINK/R versions logged in stdout/logs |
| **Negative / Null Controls** | Sample-overlap guard, phenotype permutation null, random-SNP null | `tests/test_null_controls.sh` |

## 2. Study-Specific / Real-Data Acceptance Checks (User-Supplied)

Before publication, run the pipeline on your target real T2D cohort and record:

1. **Ancestry & generalizability (PRS-RS):** Run `07_prs_from_sbayesr.sh` separately per ancestry stratum and report stratum-specific AUC, $\Delta R^2$, and calibration.
2. **Positive controls:** Verify known T2D loci (e.g., *TCF7L2* `rs7903146`, *KCNQ1*) have literature-consistent effect directions in `.ma` and `.snpRes`.
3. **Published benchmark:** Compare GREML $h^2_{\text{liab}}$ and out-of-sample T2D AUC against published benchmarks for the same ancestry (e.g., DIAMANTE European T2D AUC $\approx 0.60\text{--}0.70$).
4. **Cross-tool agreement:** Compare `07_prs_from_sbayesr.sh` `.sscore` against an independent method (e.g., PRS-CS or PLINK C+T) and verify $r > 0.90$.
5. **Sensitivity analyses:** Re-run with alternative `--pi` / `--ldm` reference panels and report score stability.
