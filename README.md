# T2D & Complex-Trait GWAS + PRS Pipeline (Bash + R)

[![CI](https://github.com/JaykishanJ/t2d-gwas-prs-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/JaykishanJ/t2d-gwas-prs-pipeline/actions/workflows/ci.yml)

A pure **Bash + R** pipeline (zero Python dependencies) for **genotype quality control**, **single-SNP GWAS**, **GRM/PCA**, **GREML SNP heritability**, **GCTB SBayesR Bayesian effect estimation**, and **Polygenic Risk Score (PRS)** construction and evaluation.

![Pipeline Workflow Overview](docs/figures/workflow_overview.jpg)

---

## 1. Pipeline Overview

```text
  [Step 0] 01_simulate_data.R ──► (Optional, --simulate) .bed/.bim/.fam + .pheno + .covar
                 │
                 ▼
  [Step 1] 02_plink_qc.sh ──────► QC'd genotypes (*_qc.bed/.bim/.fam) + QC stats
                 │                └─► utils/summarize_qc.R ─► QC metrics + 2x2 PDF plot
                 ▼
  [Step 2] 03_plink_gwas.sh ────► GWAS summary stats (*.glm.linear / .glm.logistic.hybrid / .assoc.*)
                 │
                 ├──────────────────────────────┐
                 ▼                              ▼
  [Step 3] 04_gcta_grm.sh                [Step 5] 06_gcta_sbayesr.sh (GCTB)
           GCTA GRM (*.grm.*)                     ├─ Converts PLINK / .txt.gz / .ma ─► COJO .ma
                 │                                ├─ Builds sparse LD matrix (*.ldm.sparse.*)
                 ▼                                └─ Fits SBayesR (--sbayes R) ─► *.snpRes
  [Step 4] 05_gcta_greml.sh                     │
           GCTA-GREML h² (*.hsq)                ▼
                                         [Step 6] 07_prs_from_sbayesr.sh (PLINK --score)
                                                  Individual PRS (*.sscore / *.profile)
                                                  + Quantitative R² OR Binary AUC & R²_liab
```

All steps can be run individually or end-to-end via `scripts/run_pipeline.sh`.

---

## 2. Software Requirements

| Tool | Role | Notes |
|---|---|---|
| **Bash + `awk`** | Pipeline orchestration & text processing | Standard Linux / WSL environment |
| **R / `Rscript` (4.0+)** | Simulation, table formatting, QC plots, PRS metrics | Base R works out of the box (`data.table` used if installed) |
| **PLINK 2** (`plink2`) or **PLINK 1.9** (`plink`) | Genotype QC, GWAS, LD clumping, `--score` PRS | Auto-detected (`plink` falls back to `plink2`) |
| **GCTA** (`gcta64` 1.94.1) | GRM (`--make-grm`), PCA (`--pca`), GREML (`--reml`) | Installed in WSL conda env `gwas` (`~/.local/bin`) |
| **GCTB** (`gctb` 2.01) | Sparse LDM (`--make-sparse-ldm`) & SBayesR (`--sbayes R`) | Installed in WSL conda env `gwas` (`~/.local/bin`) |

---

## 3. Step-by-Step Pipeline Report

### Step 0 (Optional) — Data Simulation (`scripts/01_simulate_data.R`)
* **Purpose:** Generate synthetic genotypes and traits for testing (not for biological inference).
* **How it works:**
  * Simulates genotypes (`0/1/2`) across `20` LD blocks using an AR(1) Gaussian copula (`rho = 0.7`) at target MAFs and writes valid PLINK 2-bit `.bed` (`00`/`10`/`11`), `.bim`, `.fam`.
  * Default mode simulates 1 quantitative trait (`pheno`) + 2 covariates (`cov1`, `cov2`).
  * `--biochem` mode simulates **21 T2D & clinical biochemistry phenotypes** (`T2D_WHO_BIN`, `T2D_WHO_CLASS`, `FPG`, `HbA1c`, `Triglycerides`, `HDL`, `SBP`, `DBP`, `Fasting_Insulin`, `LDL`, `Total_Cholesterol`, `OGTT_2hr`, `Uric_Acid`, `Creatinine`, `SGPT_ALT`, `SGOT_AST`, `ALP`, `Hemoglobin`, `Hematocrit`, `Platelets`, `BMI`) + `sex` and `age` covariates.
* **Outputs:** `<out>.bed/.bim/.fam`, `<out>.pheno`, `<out>.covar`, `<out>.causal`.

### Step 1 — Genotype Quality Control (`scripts/02_plink_qc.sh` + `scripts/utils/summarize_qc.R`)
* **Purpose:** Filter low-quality variants/samples and produce diagnostic QC summaries.
* **How it works:**
  1. Restricts to autosomal biallelic variants (`--chr 1-22 --max-alleles 2 --min-alleles 2` on PLINK 2; `--chr 1-22 --biallelic-only strict` on PLINK 1.9; disable via `--keep-nonauto`).
  2. Filters sample missingness (`--mind 0.02`), SNP missingness (`--geno 0.02`), minor allele frequency (`--maf 0.01`), and Hardy-Weinberg equilibrium (`--hwe 1e-6`).
  3. Optional real-cohort checks: heterozygosity outlier removal (`--het-cutoff 0.20`), sex check (`--check-sex` on PLINK 1.9), and KING relatedness pruning (`--king-cutoff 0.05` on PLINK 2).
  4. Computes `--missing --freq --het` and plots a 4-panel PDF (`Sample Missingness`, `SNP Missingness`, `MAF Distribution`, `Het vs Missingness`) via `summarize_qc.R`.
* **Outputs:** `<out>.bed/.bim/.fam`, `<out>.smiss/.vmiss/.afreq/.het` (or `.imiss/.lmiss/.frq/.het`), `<out>_summary.pdf`.

### Step 2 — Single-SNP GWAS (`scripts/03_plink_gwas.sh`)
* **Purpose:** Test per-SNP association with a quantitative or binary phenotype.
* **How it works:**
  * Selects trait via `--pheno-name <Name>` or `--mpheno <N>` and covariates via `--covar` / `--covar-name`.
  * Runs `--glm` on PLINK 2 (or `--linear`/`--logistic` on PLINK 1.9).
  * Supports both `1/2` and `0/1` binary case-control coding (`--pheno-01`, or auto-detected under `--model logistic`).
* **Outputs:** `<out>.<pheno>.glm.linear` / `<out>.<pheno>.glm.logistic.hybrid` (PLINK 2) or `<out>.assoc.linear` / `<out>.assoc.logistic` (PLINK 1.9).

### Step 3 — Genomic Relationship Matrix & PCA (`scripts/04_gcta_grm.sh`)
* **Purpose:** Quantify pairwise genetic relatedness and population structure.
* **How it works:**
  * Runs `gcta64 --make-grm` on QC'd genotypes (`--maf 0.01`).
  * Optionally prunes related samples (`--rel-cutoff <F>` via `--grm-cutoff`) and computes 20 principal components (`--pca`).
* **Outputs:** `<out>.grm.bin`, `<out>.grm.N.bin`, `<out>.grm.id` (and `.pca.eigenval/.eigenvec` if `--pca`).

### Step 4 — SNP Heritability via GREML (`scripts/05_gcta_greml.sh`)
* **Purpose:** Estimate narrow-sense SNP heritability ($h^2_{\text{snp}} = V_G / V_P$).
* **How it works:**
  * Strips `FID`/`IID` headers from phenotype/covariate files, resolves `--pheno-name` to `--mpheno`, and automatically splits discrete covariates (`--covar`) from continuous covariates (`--qcovar`).
  * Runs `gcta64 --grm ... --reml --reml-alg 0` (AI-REML by default; `1`=Fisher, `2`=EM).
* **Outputs:** `<out>.hsq`.

### Step 5 — Bayesian Joint Effect Estimation via SBayesR (`scripts/06_gcta_sbayesr.sh`)
* **Purpose:** Estimate joint posterior SNP effects accounting for linkage disequilibrium (LD).
* **How it works:**
  1. Accepts GWAS summary stats from Step 2, COJO `.ma`, or external `.txt.gz` GWAS-Catalog/METAL files (`rsid`/`variant_id`, `effect_allele`, `other_allele`, `effect_allele_frequency`, `beta`/`OR`, `standard_error`, `p_value`, `neff`/`n_case`+`n_control`). If omitted, runs Step 2 automatically.
  2. Formats summary stats into COJO `.ma` (`SNP A1 A2 freq b se p N`).
  3. Builds a sparse LD matrix with `gctb --make-sparse-ldm` (or uses pre-built `--ldm`).
  4. Fits `gctb --sbayes R` across 4 mixture components ($\pi = [0.95, 0.02, 0.02, 0.01]$, $\gamma = [0, 0.01, 0.1, 1.0]$).
* **Outputs:** `<out>.ma`, `<out>_ldm.ldm.sparse.*`, `<out>.snpRes`.

### Step 6 — PRS Scoring & Evaluation (`scripts/07_prs_from_sbayesr.sh`)
* **Purpose:** Compute individual-level polygenic risk scores and evaluate predictive accuracy.
* **How it works:**
  * Optionally LD-clumps SNPs (`--clump`, prioritized by `1 - PIP` from `.snpRes`).
  * Scores target genotypes using PLINK `--score` (`Name`, `A1`, `A1Effect` columns `2 5 8`).
  * When `--pheno` is provided:
    * **Quantitative traits:** reports sample count `n`, Pearson `r`, and `R^2`.
    * **Binary traits (`0/1` or `1/2`):** reports `n`, cases/controls, **AUC** (Mann–Whitney U), observed-scale `R^2_obs`, and Lee et al. (2012) **liability-scale `R^2_liab`** (`--prevalence`, default `0.05`; use `0.10` for T2D).
* **Outputs:** `<out>.sscore` (PLINK 2) or `<out>.profile` (PLINK 1.9).

---

## 4. Repository Structure & Included Datasets

```text
t2d-gwas-prs-pipeline/
├── README.md                        # Step-by-step pipeline report (this file)
├── LICENSE                          # MIT License
├── config.yaml.example              # Reference parameter template
├── .shellcheckrc                    # ShellCheck lint config
├── .github/workflows/ci.yml         # CI: ShellCheck + bash tests/test_pipeline.sh
├── docs/methods.md                  # Statistical methods summary
├── data/
│   ├── example/                     # 300 samples x 2,000 SNPs (1 quantitative trait)
│   └── simulated_10k/               # 10,000 samples x 5,000 SNPs (21 T2D & biochem traits)
├── results/
│   └── sim10k/                      # Verified 10k QC, GRM, LDM, GWAS, SBayesR, PRS outputs
├── scripts/
│   ├── run_pipeline.sh              # Master runner (Step 0 optional → Steps 1–6)
│   ├── 01_simulate_data.R           # Genotype + phenotype simulator
│   ├── 02_plink_qc.sh               # PLINK QC
│   ├── 03_plink_gwas.sh             # PLINK GWAS
│   ├── 04_gcta_grm.sh               # GCTA GRM / PCA
│   ├── 05_gcta_greml.sh             # GCTA-GREML h²
│   ├── 06_gcta_sbayesr.sh           # GCTB SBayesR
│   ├── 07_prs_from_sbayesr.sh       # PLINK PRS scoring & evaluation
│   └── utils/summarize_qc.R         # QC summary & 2x2 PDF plot
└── tests/
    └── test_pipeline.sh             # End-to-end 8-step smoke test
```

---

## 5. Verified Benchmark Results

All checks below passed in WSL (`Ubuntu-24.04`, `R 4.3.3`, `plink2 v2.00a6`, `gcta64 1.94.1`, `gctb 2.01 Beta`):

| Run | Dataset | Key Verified Output |
|---|---|---|
| **Smoke Test** (`tests/test_pipeline.sh`) | 300 × 2,000 | `SMOKE TEST: ALL CHECKS PASSED` (all 8 steps, `PRS r = 0.8531`, `R^2 = 0.7277`) |
| **10k HbA1c** (`--simulate --biochem`) | 10,000 × 5,000 | 58 GWAS hits ($P < 5\times10^{-8}$), SBayesR `hsq = 0.4419`, PRS `r = 0.6524`, `R^2 = 0.4257` |
| **10k LDL** (`03` + `06` + `07`) | 10,000 × 5,000 | 47 GWAS hits ($P < 5\times10^{-8}$), SBayesR `hsq = 0.3209`, PRS `r = 0.5671`, `R^2 = 0.3216` |
| **10k T2D Binary** (`T2D_WHO_BIN`, `--model logistic`) | 2,923 cases / 4,229 ctrls | 31 GWAS hits ($P < 5\times10^{-8}$), SBayesR `hsq = 0.3163`, PRS `r = 0.5613`, `R^2_obs = 0.3151` |
| **1k LDL + GREML** (`run_pipeline.sh`) | 1,000 × 2,000 | GREML `V(G)/Vp = 0.3840` (`SE = 0.0585`, `P = 4.95e-12`), PRS `R^2 = 0.4802` |
| **Real-style `0/1` Binary + `.txt.gz`** | 1,000 × 2,000 | Auto `--1`, `AUC = 0.9012`, `R^2_liab = 0.5189` (`K = 0.05`), `.txt.gz` → `.ma` → `.snpRes` |

---

## 6. Quick-Start Commands

### 1. Run Smoke Test
```bash
bash tests/test_pipeline.sh
```

### 2. Simulate + Run T2D (`T2D_WHO_BIN`) End-to-End
```bash
bash scripts/run_pipeline.sh \
  --simulate --biochem \
  --sim-ind 10000 --sim-snp 5000 \
  --pheno-name T2D_WHO_BIN \
  --model logistic --prevalence 0.10 \
  --out results/sim10k_t2d \
  --burnin 1000 --chain 4000 --threads 4 --skip-greml
```

### 3. Run on Real Discovery Cohort
```bash
bash scripts/run_pipeline.sh \
  --geno data/raw/discovery.bed \
  --pheno data/raw/discovery.pheno \
  --pheno-name T2D_WHO_BIN \
  --covar data/raw/discovery.covar \
  --covar-name sex,age,PC1,PC2 \
  --model logistic --het-cutoff 0.20 --prevalence 0.10 \
  --out results/t2d_discovery --threads 4
```

### 4. Score PRS on Independent Target Cohort
```bash
bash scripts/07_prs_from_sbayesr.sh \
  data/raw/target_qc \
  results/t2d_discovery_sbayesr \
  --pheno data/raw/target.pheno \
  --pheno-name T2D_WHO_BIN \
  --prevalence 0.10 \
  --out results/t2d_target_prs --threads 4
```

### 5. Fit SBayesR from External Published Summary Stats (`.txt.gz`)
```bash
bash scripts/06_gcta_sbayesr.sh \
  data/raw/target_qc \
  --gwas-summary data/raw/t2d_sumstats.txt.gz \
  --out results/t2d_external_sbayesr --threads 4
```

---

## 7. Diagnostic & Evaluation Figures

Regenerate all stage-by-stage figures (PDF + PNG in `docs/figures/`, documented in [LEGENDS.md](docs/figures/LEGENDS.md)) deterministically via:

```bash
make figures
```

![QC Diagnostics](docs/figures/01_qc_diagnostics.png)
![GWAS Manhattan & QQ](docs/figures/03_gwas_manhattan_qq.png)

---

## 8. Data Availability & Citation

* **Included datasets:** Only synthetic test datasets (`data/example/`, `data/simulated_10k/`) are included in this repository. Individual-level genotype and clinical data from real T2D cohorts are **not** redistributed due to participant privacy and data-access restrictions.
* **Public summary statistics:** To benchmark or fit SBayesR on published T2D GWAS summary statistics, download publicly available datasets such as the **DIAMANTE** T2D consortium summary statistics (via the GWAS Catalog or T2D Knowledge Portal) and pass the `.txt.gz` file to `scripts/06_gcta_sbayesr.sh --gwas-summary ...`.
* **Citation & License:** Released under the [MIT License](LICENSE). See [CITATION.cff](CITATION.cff) for citation metadata, and [PRS_RS_STREGA_CHECKLIST.md](docs/PRS_RS_STREGA_CHECKLIST.md) for reporting compliance.


