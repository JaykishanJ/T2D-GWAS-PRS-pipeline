#!/usr/bin/env bash
# =============================================================================
# 03_plink_gwas.sh — Single-SNP association testing (GWAS) with PLINK
#
# Runs PLINK association analysis on QC'd genotype data.
#   - Quantitative trait: --assoc (linear regression)
#   - Binary trait:       --logistic (logistic regression)
#
# Covariates can be supplied via --covar (PLINK .covar format: FID IID cov1 ...)
# and --covar-name to select which covariates to include.
#
# Usage:
#   bash scripts/03_plink_gwas.sh <prefix_qc> [--pheno <file>] [--covar <file>] \
#       [--covar-name C1,C2] [--model linear|logistic] [--out <prefix>] \
#       [--plink plink] [--mpheno N]
#
# Output: <out>.assoc.linear or <out>.assoc.logistic
# =============================================================================
set -euo pipefail

# --- defaults ---
INPUT=""
PHENO=""
COVAR=""
COVAR_NAMES=""
MODEL="linear"
OUT=""
PLINK="plink"
MPHENO=""
PHENO_NAME=""
PHENO_01=false

usage() {
  echo "Usage: $0 <prefix_qc> [options]"
  echo ""
  echo "Required:"
  echo "  prefix_qc      PLINK binary file prefix (bed/bim/fam) after QC"
  echo ""
  echo "Options:"
  echo "  --pheno FILE       Phenotype file (FID IID pheno1 pheno2 ...)"
  echo "  --pheno-name NAME  Phenotype column name (for multi-phenotype files)"
  echo "  --pheno-01         Use 0/1 case-control phenotype coding (PLINK --1)"
  echo "  --covar FILE       Covariate file (FID IID cov1 cov2 ...)"
  echo "  --covar-name NAMES Comma-separated covariate names to include"
  echo "  --model MODE       Association model: linear or logistic (default: linear)"
  echo "  --mpheno N         Phenotype column number (for multi-phenotype files)"
  echo "  --out PREFIX       Output prefix (default: input + _gwas)"
  echo "  --plink PATH       Path to PLINK executable (default: plink)"
  echo "  -h, --help         Show this help message"
  exit 0
}

# --- parse arguments ---
if [[ $# -lt 1 ]]; then usage; fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pheno)      PHENO="$2"; shift 2 ;;
    --pheno-name) PHENO_NAME="$2"; shift 2 ;;
    --pheno-01)   PHENO_01=true; shift ;;
    --covar)      COVAR="$2"; shift 2 ;;
    --covar-name) COVAR_NAMES="$2"; shift 2 ;;
    --model)      MODEL="$2"; shift 2 ;;
    --mpheno)     MPHENO="$2"; shift 2 ;;
    --out)        OUT="$2"; shift 2 ;;
    --plink)      PLINK="$2"; shift 2 ;;
    -h|--help)    usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  INPUT="$1"; shift ;;
  esac
done

# --- validate ---
if [[ -z "$INPUT" ]]; then echo "Error: input prefix required." >&2; exit 1; fi
if [[ ! -f "${INPUT}.bed" ]]; then echo "Error: ${INPUT}.bed not found." >&2; exit 1; fi
if ! command -v "$PLINK" &>/dev/null; then
  if [[ "$PLINK" == "plink" ]] && command -v plink2 &>/dev/null; then
    PLINK="plink2"
  else
    echo "Error: PLINK '$PLINK' not found." >&2; exit 1
  fi
fi

IS_PLINK2=false
if "$PLINK" --version 2>/dev/null | grep -qi "PLINK v2"; then
  IS_PLINK2=true
fi

if [[ "$MODEL" != "linear" && "$MODEL" != "logistic" ]]; then
  echo "Error: --model must be linear or logistic." >&2; exit 1
fi
if [[ -z "$OUT" ]]; then OUT="${INPUT}_gwas"; fi

if [[ -z "$PHENO" ]]; then
  echo "Warning: no phenotype file provided. PLINK will use the last column of .fam."
fi

echo "============================================================="
echo "PLINK GWAS"
echo "  Input:    $INPUT"
echo "  Output:   $OUT"
echo "  Model:    $MODEL"
echo "  PLINK:    $PLINK (PLINK2=$IS_PLINK2)"
echo "  Phenotype: ${PHENO:-<from .fam>}  Name: ${PHENO_NAME:-none}  MPHENO: ${MPHENO:-none}"
echo "============================================================="

# Auto-detect 0/1 coding for logistic regression when --pheno is supplied
if [[ "$PHENO_01" != true && "$MODEL" == "logistic" && -n "$PHENO" && -f "$PHENO" ]]; then
  IS_01="$(awk -v pname="$PHENO_NAME" -v mp="${MPHENO:-1}" '
    NR == 1 {
      col = 2 + mp
      if (toupper($1) ~ /^#?FID$/) {
        if (pname != "") {
          for (i = 3; i <= NF; i++) if ($i == pname) col = i
        }
        next
      }
    }
    NR <= 1000 {
      v = $col
      if (v == "" || v == "NA" || v == "nan" || v == "-9") next
      if (v == "0") has0 = 1
      else if (v == "1") has1 = 1
      else { other = 1; exit }
    }
    END { print (!other && has0 && has1 ? "1" : "0") }
  ' "$PHENO")"
  if [[ "$IS_01" == "1" ]]; then
    PHENO_01=true
    echo "Note: detected 0/1 binary phenotype coding; enabling PLINK --1."
  fi
fi

# --- build PLINK command ---
ARGS=(--bfile "$INPUT")
if [[ -n "$PHENO" ]]; then ARGS+=(--pheno "$PHENO"); fi
if [[ "$PHENO_01" == true ]]; then ARGS+=(--1); fi
if [[ -n "$PHENO_NAME" ]]; then
  ARGS+=(--pheno-name "$PHENO_NAME")
elif [[ -n "$MPHENO" ]]; then
  ARGS+=(--mpheno "$MPHENO")
fi
if [[ -n "$COVAR" ]]; then
  ARGS+=(--covar "$COVAR")
  if [[ -n "$COVAR_NAMES" ]]; then ARGS+=(--covar-name "$COVAR_NAMES"); fi
fi

if [[ "$IS_PLINK2" == true ]]; then
  if [[ -n "$COVAR" ]]; then
    ARGS+=(--glm hide-covar --out "$OUT")
  else
    ARGS+=(--glm allow-no-covars --out "$OUT")
  fi
else
  if [[ "$MODEL" == "linear" ]]; then
    ARGS+=(--linear)
  else
    ARGS+=(--logistic)
  fi
  if [[ -n "$COVAR" ]]; then ARGS+=(hide-covar); fi
  ARGS+=(--ci 0.95 --out "$OUT")
fi

echo "Running: $PLINK ${ARGS[*]}"
"$PLINK" "${ARGS[@]}"

echo ""
echo "============================================================="
if [[ "$IS_PLINK2" == true ]]; then
  echo "GWAS complete. Results: ${OUT}.*.glm.${MODEL}*"
else
  echo "GWAS complete. Results: ${OUT}.assoc.${MODEL}"
fi
echo "============================================================="
