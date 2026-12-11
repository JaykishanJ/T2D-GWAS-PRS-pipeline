#!/usr/bin/env bash
# =============================================================================
# 04_gcta_grm.sh — Construct genomic relationship matrix (GRM) with GCTA
#
# Builds a GRM from QC'd genotype data for downstream GREML heritability and
# SBayesR analyses. Optionally performs PCA first and removes close relatives
# based on GRM off-diagonal values.
#
# Usage:
#   bash scripts/04_gcta_grm.sh <prefix_qc> [--out <prefix>] [--gcta gcta64] \
#       [--maf 0.01] [--threads N] [--rel-cutoff 0.05] [--pca]
#
# Output: <out>.grm.bin / .grm.N.bin / .grm.id  (and .eigenval/.eigenvec if --pca)
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

# --- defaults ---
INPUT=""
OUT=""
GCTA="gcta64"
MAF=0.01
THREADS=1
REL_CUTOFF=""
PCA=false

usage() {
  echo "Usage: $0 <prefix_qc> [options]"
  echo ""
  echo "Required:"
  echo "  prefix_qc      PLINK binary file prefix (bed/bim/fam)"
  echo ""
  echo "Options:"
  echo "  --out PREFIX       Output prefix (default: input + _grm)"
  echo "  --gcta PATH        Path to gcta64 executable (default: gcta64)"
  echo "  --maf F            MAF threshold for GRM SNPs (default: $MAF)"
  echo "  --threads N        Number of threads (default: $THREADS)"
  echo "  --rel-cutoff F     GRM off-diagonal relatedness cutoff for pruning (optional)"
  echo "  --pca              Also run PCA on the GRM"
  echo "  -h, --help         Show this help message"
  exit 0
}

# --- parse arguments ---
if [[ $# -lt 1 ]]; then usage; fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out)        OUT="$2"; shift 2 ;;
    --gcta)       GCTA="$2"; shift 2 ;;
    --maf)        MAF="$2"; shift 2 ;;
    --threads)    THREADS="$2"; shift 2 ;;
    --rel-cutoff) REL_CUTOFF="$2"; shift 2 ;;
    --pca)        PCA=true; shift ;;
    -h|--help)    usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  INPUT="$1"; shift ;;
  esac
done

# --- validate ---
if [[ -z "$INPUT" ]]; then echo "Error: input prefix required." >&2; exit 1; fi
if [[ ! -f "${INPUT}.bed" ]]; then echo "Error: ${INPUT}.bed not found." >&2; exit 1; fi
if ! command -v "$GCTA" &>/dev/null; then echo "Error: GCTA '$GCTA' not found." >&2; exit 1; fi
if [[ -z "$OUT" ]]; then OUT="${INPUT}_grm"; fi

echo "============================================================="
echo "GCTA GRM construction"
echo "  Input:       $INPUT"
echo "  Output:      $OUT"
echo "  MAF:         $MAF  Threads: $THREADS"
echo "  Rel cutoff:  ${REL_CUTOFF:-none}  PCA: $PCA"
echo "============================================================="

# --- Step 1: make GRM ---
echo "[1/3] Making GRM..."
"$GCTA" --bfile "$INPUT" --make-grm --maf "$MAF" --thread-num "$THREADS" --out "$OUT"

# --- Step 2: optional relatedness pruning ---
if [[ -n "$REL_CUTOFF" ]]; then
  echo "[2/3] Pruning related individuals at GRM cutoff $REL_CUTOFF..."
  "$GCTA" --grm "$OUT" --grm-cutoff "$REL_CUTOFF" --make-grm --thread-num "$THREADS" --out "${OUT}.pruned"
  for ext in grm.bin grm.N.bin grm.id; do
    if [[ -f "${OUT}.pruned.${ext}" ]]; then
      mv "${OUT}.pruned.${ext}" "${OUT}.${ext}"
    fi
  done
else
  echo "[2/3] Skipping relatedness pruning."
fi

# --- Step 3: optional PCA ---
if [[ "$PCA" == true ]]; then
  echo "[3/3] Running PCA on GRM..."
  "$GCTA" --grm "$OUT" --pca 20 --out "${OUT}.pca" --thread-num "$THREADS"
else
  echo "[3/3] Skipping PCA."
fi

echo ""
echo "============================================================="
echo "GRM complete: ${OUT}.grm.bin / ${OUT}.grm.N.bin / ${OUT}.grm.id"
echo "============================================================="
