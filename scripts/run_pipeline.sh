#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — Master runner for the GWAS + PRS (SBayesR) pipeline
#
# Runs the full end-to-end workflow:
#   0. (Optional, with --simulate) Simulate genotypes, phenotypes & covariates
#   1. PLINK QC (+ QC summary PDF if matplotlib/pandas available)
#   2. PLINK GWAS (single-SNP association)
#   3. GCTA GRM construction
#   4. GCTA-GREML SNP heritability (skippable via --skip-greml)
#   5. GCTB-SBayesR SNP effect estimation  <-- core SBayesR step
#   6. PRS calculation from SBayesR effects
#
# Usage (simulate first, then run full analysis in one command):
#   bash scripts/run_pipeline.sh \
#     --simulate --biochem --sim-ind 10000 --sim-snp 5000 \
#     --pheno-name HbA1c --out results/sim10k_hba1c --skip-greml --threads 4
#
# Usage (existing simulated or real data):
#   bash scripts/run_pipeline.sh \
#     --geno data/example/example.bed \
#     --pheno data/example/example.pheno \
#     --covar data/example/example.covar \
#     --covar-name cov1,cov2 \
#     --out results/example \
#     --model linear
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

# --- defaults ---
GENO=""
PHENO=""
COVAR=""
COVAR_NAMES=""
DISCRETE_COVAR_NAMES=""
MODEL="linear"
OUT="results/pipeline"
PLINK="${PLINK:-plink}"
GCTA="${GCTA:-gcta64}"
GCTB="${GCTB:-gctb}"
RSCRIPT="${RSCRIPT:-Rscript}"
MPHENO=""
PHENO_NAME=""
THREADS=1
BURNIN=10000
CHAIN=50000
SKIP_GCTA=false
SKIP_GREML=false
HET_CUTOFF=""
KING_CUTOFF=""
CHECK_SEX=false
RUN_PCA=false
LDM=""
MLDM=""
TARGET_GENO=""
TARGET_PHENO=""
TARGET_COVAR=""
KEEP_NONAUTO=false
PHENO_01=false
PREVALENCE="0.05"

# --- simulation defaults (used when --simulate is set) ---
SIMULATE=false
SIM_BIOCHEM=false
SIM_IND=1000
SIM_SNP=5000
SIM_CHR=1
SIM_BLOCKS=20
SIM_CAUSAL=40
SIM_H2=0.3
SIM_MAF_MIN=0.01
SIM_MAF_MAX=0.5
SIM_MISSINGNESS=0.02
SIM_MISSINGNESS_SAMPLE=0.02
SIM_RELATEDNESS=0.05
SIM_POP_STRUCTURE=false
SIM_BINARY=false
SIM_PREVALENCE=0.10
SIM_TARGET=false
SIM_TARGET_IND=1000
SIM_SEX_ERROR=0.01
SIM_SEED=42

# --- parse arguments ---
usage() {
  echo "Usage: $0 [--geno <prefix> | --simulate] [options]"
  echo ""
  echo "Input (provide --geno OR --simulate):"
  echo "  --geno PREFIX      PLINK binary genotype prefix (bed/bim/fam)"
  echo "  --simulate         Generate simulated data first (Step 0), then run analysis"
  echo ""
  echo "Simulation options (with --simulate):"
  echo "  --biochem          Simulate 21-phenotype T2D/biochemistry panel"
  echo "  --binary           Binary case/control trait via liability threshold"
  echo "  --pop-structure    Simulate 2 ancestry subpopulations"
  echo "  --target           Simulate an independent target cohort"
  echo "  --sim-ind N        Number of simulated individuals (default: $SIM_IND)"
  echo "  --sim-snp N        Number of simulated SNPs (default: $SIM_SNP)"
  echo "  --sim-chr N        Number of chromosomes (default: $SIM_CHR)"
  echo "  --sim-blocks N     LD blocks per chromosome (default: $SIM_BLOCKS)"
  echo "  --sim-causal N     Number of causal SNPs (default: $SIM_CAUSAL)"
  echo "  --sim-h2 F         Target SNP heritability (default: $SIM_H2)"
  echo "  --sim-maf-min F    Minimum MAF (default: $SIM_MAF_MIN)"
  echo "  --sim-maf-max F    Maximum MAF (default: $SIM_MAF_MAX)"
  echo "  --sim-missingness F  Genotype missingness rate (default: $SIM_MISSINGNESS)"
  echo "  --sim-missingness-sample F  Per-sample missingness rate (default: $SIM_MISSINGNESS_SAMPLE)"
  echo "  --sim-relatedness F  Fraction of samples in related pairs (default: $SIM_RELATEDNESS)"
  echo "  --sim-prevalence F   Disease prevalence for binary trait (default: $SIM_PREVALENCE)"
  echo "  --sim-target-ind N   Target cohort size (default: $SIM_TARGET_IND)"
  echo "  --sim-sex-error F    Sex misclassification / missing rate (default: $SIM_SEX_ERROR)"
  echo "  --sim-seed N       Random seed (default: $SIM_SEED)"
  echo "  --rscript PATH     Path to Rscript executable (default: Rscript)"
  echo ""
  echo "Analysis options:"
  echo "  --pheno FILE       Phenotype file (FID IID pheno1 ...)"
  echo "  --pheno-name NAME  Phenotype column name (for multi-phenotype files)"
  echo "  --covar FILE       Covariate file (FID IID cov1 ...)"
  echo "  --covar-name NAMES Comma-separated covariate names"
  echo "  --discrete-covar N Comma-separated covariates forced to discrete in GREML"
  echo "  --mpheno N         Phenotype column number"
  echo "  --model MODE       linear or logistic (default: linear)"
  echo "  --out PREFIX       Output prefix for all results (default: results/pipeline)"
  echo "  --plink PATH       Path to PLINK executable (default: plink, falls back to plink2)"
  echo "  --gcta PATH        Path to gcta64 executable (default: gcta64)"
  echo "  --gctb PATH        Path to gctb executable (default: gctb)"
  echo "  --threads N        Number of threads for GCTA/GCTB/PRS (default: $THREADS)"
  echo "  --burnin N         SBayesR burn-in iterations (default: $BURNIN)"
  echo "  --chain N          SBayesR MCMC chain length (default: $CHAIN)"
  echo "  --skip-greml       Skip GCTA-GREML step (recommended for quick >5k-sample runs)"
  echo "  --skip-gcta        Stop after PLINK QC and GWAS (skip GCTA GRM/GREML/SBayesR/PRS)"
  echo "  --het-cutoff F     Remove samples with |F_het| > F during QC (e.g. 0.20)"
  echo "  --king-cutoff F    Enable KING relatedness pruning at cutoff F (e.g. 0.05)"
  echo "  --check-sex        Enable PLINK 1.9 sex check during QC"
  echo "  --pca              Compute 20 PCs during GCTA GRM step"
  echo "  --ldm PREFIX       Pre-built GCTB LD matrix prefix for SBayesR"
  echo "  --mldm FILE        File listing per-chromosome GCTB LD matrices (--mldm)"
  echo "  --target-geno PFX  Independent target cohort PLINK prefix for out-of-sample PRS"
  echo "  --target-pheno F   Target cohort phenotype file for PRS evaluation"
  echo "  --target-covar F   Target cohort covariate file for incremental R^2"
  echo "  --keep-nonauto     Keep non-autosomal / multiallelic variants in QC"
  echo "  --pheno-01         Use PLINK --1 for 0/1 binary phenotype coding"
  echo "  --prevalence K     Population prevalence for binary liability R^2 (default: $PREVALENCE)"
  echo "  -h, --help         Show this help message"
  exit 0
}

if [[ $# -lt 1 ]]; then usage; fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --geno)        GENO="$2"; shift 2 ;;
    --simulate)    SIMULATE=true; shift ;;
    --biochem)     SIM_BIOCHEM=true; shift ;;
    --binary)      SIM_BINARY=true; shift ;;
    --pop-structure) SIM_POP_STRUCTURE=true; shift ;;
    --target)      SIM_TARGET=true; shift ;;
    --sim-ind)     SIM_IND="$2"; shift 2 ;;
    --sim-snp)     SIM_SNP="$2"; shift 2 ;;
    --sim-chr)     SIM_CHR="$2"; shift 2 ;;
    --sim-blocks)  SIM_BLOCKS="$2"; shift 2 ;;
    --sim-causal)  SIM_CAUSAL="$2"; shift 2 ;;
    --sim-h2)      SIM_H2="$2"; shift 2 ;;
    --sim-maf-min) SIM_MAF_MIN="$2"; shift 2 ;;
    --sim-maf-max) SIM_MAF_MAX="$2"; shift 2 ;;
    --sim-missingness)      SIM_MISSINGNESS="$2"; shift 2 ;;
    --sim-missingness-sample) SIM_MISSINGNESS_SAMPLE="$2"; shift 2 ;;
    --sim-relatedness)      SIM_RELATEDNESS="$2"; shift 2 ;;
    --sim-prevalence)       SIM_PREVALENCE="$2"; shift 2 ;;
    --sim-target-ind)       SIM_TARGET_IND="$2"; shift 2 ;;
    --sim-sex-error)        SIM_SEX_ERROR="$2"; shift 2 ;;
    --sim-seed)    SIM_SEED="$2"; shift 2 ;;
    --rscript)     RSCRIPT="$2"; shift 2 ;;
    --pheno)       PHENO="$2"; shift 2 ;;
    --pheno-name)  PHENO_NAME="$2"; shift 2 ;;
    --covar)       COVAR="$2"; shift 2 ;;
    --covar-name)  COVAR_NAMES="$2"; shift 2 ;;
    --discrete-covar) DISCRETE_COVAR_NAMES="$2"; shift 2 ;;
    --mpheno)      MPHENO="$2"; shift 2 ;;
    --model)       MODEL="$2"; shift 2 ;;
    --out)         OUT="$2"; shift 2 ;;
    --plink)       PLINK="$2"; shift 2 ;;
    --gcta)        GCTA="$2"; shift 2 ;;
    --gctb)        GCTB="$2"; shift 2 ;;
    --threads)     THREADS="$2"; shift 2 ;;
    --burnin)      BURNIN="$2"; shift 2 ;;
    --chain)       CHAIN="$2"; shift 2 ;;
    --skip-greml)  SKIP_GREML=true; shift ;;
    --skip-gcta)   SKIP_GCTA=true; shift ;;
    --het-cutoff)  HET_CUTOFF="$2"; shift 2 ;;
    --king-cutoff) KING_CUTOFF="$2"; shift 2 ;;
    --check-sex)   CHECK_SEX=true; shift ;;
    --pca)         RUN_PCA=true; shift ;;
    --ldm)         LDM="$2"; shift 2 ;;
    --mldm)        MLDM="$2"; shift 2 ;;
    --target-geno) TARGET_GENO="$2"; shift 2 ;;
    --target-pheno) TARGET_PHENO="$2"; shift 2 ;;
    --target-covar) TARGET_COVAR="$2"; shift 2 ;;
    --keep-nonauto) KEEP_NONAUTO=true; shift ;;
    --pheno-01)    PHENO_01=true; shift ;;
    --prevalence)  PREVALENCE="$2"; shift 2 ;;
    -h|--help)     usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  echo "Unexpected argument: $1" >&2; usage ;;
  esac
done

# --- validate ---
if [[ "$SIMULATE" == true ]]; then
  if ! command -v "$RSCRIPT" >/dev/null 2>&1; then
    echo "Error: Rscript '$RSCRIPT' is required for --simulate (pass --rscript)." >&2; exit 1
  fi
  STEM="${GENO%.bed}"
  if [[ -z "$STEM" ]]; then
    STEM="${OUT}_sim"
  fi
  if [[ -z "$PHENO" ]]; then PHENO="${STEM}.pheno"; fi
  if [[ -z "$COVAR" ]]; then COVAR="${STEM}.covar"; fi
  if [[ "$SIM_BIOCHEM" == true ]]; then
    if [[ -z "$COVAR_NAMES" ]]; then COVAR_NAMES="sex,age"; fi
    if [[ -z "$PHENO_NAME" && -z "$MPHENO" ]]; then PHENO_NAME="HbA1c"; fi
  else
    if [[ -z "$COVAR_NAMES" ]]; then COVAR_NAMES="cov1,cov2"; fi
  fi
else
  if [[ -z "$GENO" ]]; then
    echo "Error: --geno (or --simulate) is required." >&2; exit 1
  fi
  # Derive stem (strip .bed if present) before checking file existence
  STEM="${GENO%.bed}"
  if [[ ! -f "${STEM}.bed" ]]; then
    echo "Error: ${STEM}.bed not found." >&2; exit 1
  fi
fi

if ! command -v "$PLINK" >/dev/null 2>&1; then
  if [[ "$PLINK" == "plink" ]] && command -v plink2 >/dev/null 2>&1; then
    PLINK="plink2"
  else
    echo "Error: PLINK '$PLINK' not found in PATH. Set --plink or PLINK env var." >&2; exit 1
  fi
fi
if [[ "$SKIP_GCTA" != true ]] && ! command -v "$GCTA" >/dev/null 2>&1; then
  echo "Error: GCTA '$GCTA' not found in PATH. Set --gcta, GCTA env var, or pass --skip-gcta." >&2; exit 1
fi
if [[ "$SKIP_GCTA" != true ]] && ! command -v "$GCTB" >/dev/null 2>&1; then
  echo "Error: GCTB '$GCTB' not found in PATH. Set --gctb, GCTB env var, or pass --skip-gcta." >&2; exit 1
fi
if [[ "$MODEL" != "linear" && "$MODEL" != "logistic" ]]; then
  echo "Error: --model must be linear or logistic." >&2; exit 1
fi

mkdir -p "$(dirname "$OUT")" "$(dirname "$STEM")"

echo "============================================================================="
echo "GWAS + PRS (SBayesR) Pipeline — Master Runner"
echo "============================================================================="
echo " Simulate  : $SIMULATE (biochem=$SIM_BIOCHEM, N=$SIM_IND, SNPs=$SIM_SNP)"
echo " Genotypes : $STEM"
echo " Phenotype : ${PHENO:-<from .fam>}  (name: ${PHENO_NAME:-default}, mpheno: ${MPHENO:-none})"
echo " Covariates: ${COVAR:-none}  (names: ${COVAR_NAMES:-none})"
echo " Model     : $MODEL"
echo " Output    : $OUT"
echo " PLINK     : $PLINK"
echo " GCTA      : $GCTA"
echo " GCTB      : $GCTB"
echo " Threads   : $THREADS"
echo "============================================================================="

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

# =============================================================================
# Step 0 — Optional data simulation
# =============================================================================
if [[ "$SIMULATE" == true ]]; then
  echo ""
  echo "-------------------------------------------------------------------------"
  echo "Step 0: Simulating genotype + phenotype dataset"
  echo "-------------------------------------------------------------------------"
  SIM_ARGS=(
    "$SCRIPT_DIR/01_simulate_data.R"
    --n-ind "$SIM_IND"
    --n-snp "$SIM_SNP"
    --n-chr "$SIM_CHR"
    --n-blocks-chr "$SIM_BLOCKS"
    --n-causal "$SIM_CAUSAL"
    --h2 "$SIM_H2"
    --maf-min "$SIM_MAF_MIN"
    --maf-max "$SIM_MAF_MAX"
    --missingness "$SIM_MISSINGNESS"
    --missingness-sample "$SIM_MISSINGNESS_SAMPLE"
    --relatedness "$SIM_RELATEDNESS"
    --prevalence "$SIM_PREVALENCE"
    --target-ind "$SIM_TARGET_IND"
    --sex-error "$SIM_SEX_ERROR"
    --seed "$SIM_SEED"
    --out "$STEM"
  )
  if [[ "$SIM_BIOCHEM" == true ]]; then
    SIM_ARGS+=(--biochem)
  fi
  if [[ "$SIM_BINARY" == true ]]; then
    SIM_ARGS+=(--binary)
  fi
  if [[ "$SIM_POP_STRUCTURE" == true ]]; then
    SIM_ARGS+=(--pop-structure)
  fi
  if [[ "$SIM_TARGET" == true ]]; then
    SIM_ARGS+=(--target)
  fi
  "$RSCRIPT" "${SIM_ARGS[@]}"
fi

# =============================================================================
# Step 1 — PLINK QC
# =============================================================================
echo ""
echo "-------------------------------------------------------------------------"
echo "Step 1: PLINK QC"
echo "-------------------------------------------------------------------------"
QC="${OUT}_qc"
QC_ARGS=("--out" "$QC" --plink "$PLINK")
if [[ "$CHECK_SEX" != true ]]; then QC_ARGS+=(--skip-sex); fi
if [[ -n "$KING_CUTOFF" ]]; then
  QC_ARGS+=(--king "$KING_CUTOFF")
else
  QC_ARGS+=(--skip-king)
fi
if [[ -n "$HET_CUTOFF" ]]; then QC_ARGS+=(--het-cutoff "$HET_CUTOFF"); fi
if [[ "$KEEP_NONAUTO" == true ]]; then QC_ARGS+=(--keep-nonauto); fi
bash "$SCRIPT_DIR/02_plink_qc.sh" "$STEM.bed" "${QC_ARGS[@]}"

if command -v "$RSCRIPT" >/dev/null 2>&1; then
  "$RSCRIPT" "$SCRIPT_DIR/utils/summarize_qc.R" "$QC" --out "${QC}_summary.pdf"
fi

# =============================================================================
# Step 2 — PLINK GWAS
# =============================================================================
echo ""
echo "-------------------------------------------------------------------------"
echo "Step 2: PLINK GWAS ($MODEL association)"
echo "-------------------------------------------------------------------------"
GWAS="${OUT}_gwas"
GWAS_ARGS=("$QC" --model "$MODEL" --out "$GWAS" --plink "$PLINK")
if [[ "$PHENO_01" == true ]]; then GWAS_ARGS+=(--pheno-01); fi
if [[ -n "$PHENO" ]]; then GWAS_ARGS+=(--pheno "$PHENO"); fi
if [[ -n "$PHENO_NAME" ]]; then
  GWAS_ARGS+=(--pheno-name "$PHENO_NAME")
elif [[ -n "$MPHENO" ]]; then
  GWAS_ARGS+=(--mpheno "$MPHENO")
fi
if [[ -n "$COVAR" ]]; then
  GWAS_ARGS+=(--covar "$COVAR")
  if [[ -n "$COVAR_NAMES" ]]; then GWAS_ARGS+=(--covar-name "$COVAR_NAMES"); fi
fi
bash "$SCRIPT_DIR/03_plink_gwas.sh" "${GWAS_ARGS[@]}"

if [[ "$SKIP_GCTA" == true ]]; then
  echo ""
  echo "============================================================================="
  echo "PIPELINE COMPLETE (PLINK QC + GWAS; GCTA steps skipped)"
  echo "============================================================================="
  echo " Key outputs:"
  echo "   QC   : ${QC}.bed / ${QC}.bim / ${QC}.fam"
  echo "   GWAS : ${GWAS}.assoc.${MODEL} (or ${GWAS}.*.glm.${MODEL}*)"
  echo "============================================================================="
  exit 0
fi

# =============================================================================
# Step 3 — GCTA GRM construction
# =============================================================================
echo ""
echo "-------------------------------------------------------------------------"
echo "Step 3: GCTA GRM construction"
echo "-------------------------------------------------------------------------"
GRM="${OUT}_grm"
GRM_ARGS=("$QC" --out "$GRM" --gcta "$GCTA" --threads "$THREADS")
if [[ "$RUN_PCA" == true ]]; then GRM_ARGS+=(--pca); fi
bash "$SCRIPT_DIR/04_gcta_grm.sh" "${GRM_ARGS[@]}"

# =============================================================================
# Step 4 — GCTA-GREML SNP heritability
# =============================================================================
HSQ="${OUT}_hsq"
if [[ "$SKIP_GREML" == true ]]; then
  echo ""
  echo "-------------------------------------------------------------------------"
  echo "Step 4: GCTA-GREML skipped (--skip-greml)"
  echo "-------------------------------------------------------------------------"
else
  echo ""
  echo "-------------------------------------------------------------------------"
  echo "Step 4: GCTA-GREML SNP heritability"
  echo "-------------------------------------------------------------------------"
  GREML_ARGS=("$QC" "$GRM" --out "$HSQ" --gcta "$GCTA" --threads "$THREADS")
  if [[ "$MODEL" == "logistic" && -n "$PREVALENCE" ]]; then GREML_ARGS+=(--prevalence "$PREVALENCE"); fi
  if [[ -n "$PHENO" ]]; then GREML_ARGS+=(--pheno "$PHENO"); fi
  if [[ -n "$PHENO_NAME" ]]; then
    GREML_ARGS+=(--pheno-name "$PHENO_NAME")
  elif [[ -n "$MPHENO" ]]; then
    GREML_ARGS+=(--mpheno "$MPHENO")
  fi
  if [[ -n "$COVAR" ]]; then
    GREML_ARGS+=(--covar "$COVAR")
    if [[ -n "$COVAR_NAMES" ]]; then GREML_ARGS+=(--covar-name "$COVAR_NAMES"); fi
    if [[ -n "$DISCRETE_COVAR_NAMES" ]]; then GREML_ARGS+=(--discrete-covar "$DISCRETE_COVAR_NAMES"); fi
  fi
  bash "$SCRIPT_DIR/05_gcta_greml.sh" "${GREML_ARGS[@]}"
fi

# =============================================================================
# Step 5 — GCTB-SBayesR (CORE STEP — SNP effect estimation)
# =============================================================================
echo ""
echo "-------------------------------------------------------------------------"
echo "Step 5: GCTB-SBayesR (Bayesian SNP effect estimation)"
echo "-------------------------------------------------------------------------"
SB="${OUT}_sbayesr"
if [[ -n "$PHENO_NAME" ]]; then
  GWAS_FILE="$(find "$(dirname "$GWAS")" -maxdepth 1 \( -name "$(basename "$GWAS").${PHENO_NAME}.glm.*" -o -name "$(basename "$GWAS").assoc.${MODEL}" \) | head -n 1)"
else
  GWAS_FILE="$(find "$(dirname "$GWAS")" -maxdepth 1 \( -name "$(basename "$GWAS")*.glm.${MODEL}*" -o -name "$(basename "$GWAS").assoc.${MODEL}" \) | head -n 1)"
fi
SB_ARGS=("$QC" "$GRM" --out "$SB" --gctb "$GCTB" --plink "$PLINK" --model "$MODEL" --threads "$THREADS"
         --burnin "$BURNIN" --chain "$CHAIN" --out-freq 100
         --pi "0.95,0.02,0.02,0.01")
if [[ -n "$LDM" ]]; then SB_ARGS+=(--ldm "$LDM"); fi
if [[ -n "$MLDM" ]]; then SB_ARGS+=(--mldm "$MLDM"); fi
if [[ -n "$GWAS_FILE" && -f "$GWAS_FILE" ]]; then SB_ARGS+=(--gwas-summary "$GWAS_FILE"); fi
if [[ -n "$PHENO" ]]; then SB_ARGS+=(--pheno "$PHENO"); fi
if [[ -n "$PHENO_NAME" ]]; then
  SB_ARGS+=(--pheno-name "$PHENO_NAME")
elif [[ -n "$MPHENO" ]]; then
  SB_ARGS+=(--mpheno "$MPHENO")
fi
if [[ -n "$COVAR" ]]; then
  SB_ARGS+=(--covar "$COVAR")
  if [[ -n "$COVAR_NAMES" ]]; then SB_ARGS+=(--covar-name "$COVAR_NAMES"); fi
fi
bash "$SCRIPT_DIR/06_gcta_sbayesr.sh" "${SB_ARGS[@]}"

# =============================================================================
# Step 6 — PRS calculation from SBayesR effects
# =============================================================================
echo ""
echo "-------------------------------------------------------------------------"
echo "Step 6: PRS calculation from SBayesR effects"
echo "-------------------------------------------------------------------------"
PRS="${OUT}_prs"
PRS_GENO="$QC"
PRS_PHENO="$PHENO"
PRS_COVAR="$COVAR"
PRS_PREVALENCE="$PREVALENCE"
if [[ -n "$TARGET_GENO" ]]; then
  PRS_GENO="${TARGET_GENO%.bed}"
  if [[ -n "$TARGET_PHENO" ]]; then PRS_PHENO="$TARGET_PHENO"; fi
  if [[ -n "$TARGET_COVAR" ]]; then PRS_COVAR="$TARGET_COVAR"; else PRS_COVAR=""; fi
  echo "PRS evaluation: independent real target cohort ($PRS_GENO)"
elif [[ "$SIMULATE" == true && "$SIM_TARGET" == true ]]; then
  # Out-of-sample evaluation on the independent simulated target cohort.
  PRS_GENO="${STEM}_target"
  PRS_PHENO="${STEM}_target.pheno"
  PRS_COVAR="${STEM}_target.covar"
  if [[ "$SIM_BINARY" == true ]]; then PRS_PREVALENCE="$SIM_PREVALENCE"; fi
  echo "PRS evaluation: independent target cohort ($PRS_GENO)"
elif [[ "$SIMULATE" == true ]]; then
  echo "WARNING: no --target cohort; PRS evaluation is in-sample and R^2 will be optimistic." >&2
else
  echo "WARNING: no --target-geno provided; PRS evaluation is in-sample on discovery cohort." >&2
fi
PRS_ARGS=("$PRS_GENO" "$SB" --out "$PRS" --plink "$PLINK" --prevalence "$PRS_PREVALENCE" --threads "$THREADS")
if [[ -n "$PRS_PHENO" ]]; then PRS_ARGS+=(--pheno "$PRS_PHENO"); fi
if [[ -n "$PRS_COVAR" && -f "$PRS_COVAR" ]]; then
  PRS_ARGS+=(--covar "$PRS_COVAR")
  if [[ -n "$COVAR_NAMES" ]]; then PRS_ARGS+=(--covar-name "$COVAR_NAMES"); fi
fi
if [[ "$PRS_GENO" == "$QC" ]]; then
  if [[ -n "$PHENO_NAME" ]]; then
    PRS_ARGS+=(--pheno-name "$PHENO_NAME")
  elif [[ -n "$MPHENO" ]]; then
    PRS_ARGS+=(--mpheno "$MPHENO")
  fi
else
  if [[ -n "$PHENO_NAME" ]]; then
    PRS_ARGS+=(--pheno-name "$PHENO_NAME")
  elif [[ -n "$MPHENO" ]]; then
    PRS_ARGS+=(--mpheno "$MPHENO")
  fi
  PRS_ARGS+=(--discovery-fam "${STEM}.fam")
  if [[ -f "${STEM}.sim.log" ]]; then
    REALIZED_H2="$(awk 'NR==1 {for (i=1;i<=NF;i++) if ($i=="h2_realized") c=i} NR==2 && c {print $c}' "${STEM}.sim.log")"
    if [[ -n "${REALIZED_H2:-}" && "$REALIZED_H2" != "NA" ]]; then
      PRS_ARGS+=(--realized-h2 "$REALIZED_H2")
    fi
  fi
fi
bash "$SCRIPT_DIR/07_prs_from_sbayesr.sh" "${PRS_ARGS[@]}"

# =============================================================================
# Done
# =============================================================================
echo ""
echo "============================================================================="
echo "PIPELINE COMPLETE"
echo "============================================================================="
echo " Key outputs:"
echo "   GWAS : ${GWAS_FILE:-${GWAS}.assoc.${MODEL}}"
echo "   GRM  : ${GRM}.grm.bin"
if [[ "$SKIP_GREML" != true ]]; then
  echo "   h2   : ${HSQ}.hsq"
fi
echo "   SBayesR effects: ${SB}.snpRes"
echo "   PRS  : ${PRS}.sscore  (or .profile)"
echo "============================================================================="