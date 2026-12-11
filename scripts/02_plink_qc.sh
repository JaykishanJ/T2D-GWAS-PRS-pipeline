#!/usr/bin/env bash
# =============================================================================
# 02_plink_qc.sh — PLINK genotype quality control pipeline
#
# Performs standard GWAS QC on PLINK binary genotype files:
#   1. Sample call-rate filter (--mind)
#   2. SNP call-rate filter (--geno)
#   3. Minor allele frequency filter (--maf)
#   4. Hardy-Weinberg equilibrium filter (--hwe)
#   5. Sex check (--check-sex) — optional, skipped if no sex info
#   6. Relatedness pruning via KING (--king cut-off) — optional
#
# Usage:
#   bash scripts/02_plink_qc.sh <input.bed> [--out <prefix>] [--maf 0.01] \
#       [--geno 0.02] [--mind 0.02] [--hwe 1e-6] [--king 0.05] \
#       [--plink plink] [--skip-sex] [--skip-king]
#
# Output: <out>_qc.bed/.bim/.fam plus QC report files (*.imiss, *.lmiss, *.frq,
# *.het, *.king, etc.)
# =============================================================================
set -euo pipefail

# --- defaults ---
OUT=""
PLINK="plink"
MAF=0.01
GENO=0.02
MIND=0.02
HWE=0.000001
KING=0.05
HET_CUTOFF=""
AUTOSOMES_BIALLELIC=true
SKIP_SEX=false
SKIP_KING=false

usage() {
  echo "Usage: $0 <input.bed> [options]"
  echo ""
  echo "Required:"
  echo "  input.bed      PLINK binary genotype file (bed/bim/fam)"
  echo ""
  echo "Options:"
  echo "  --out PREFIX       Output prefix (default: input stem + _qc)"
  echo "  --plink PATH       Path to PLINK executable (default: plink)"
  echo "  --maf F            Minor allele frequency threshold (default: $MAF)"
  echo "  --geno F           Per-SNP missingness threshold (default: $GENO)"
  echo "  --mind F           Per-sample missingness threshold (default: $MIND)"
  echo "  --hwe P            Hardy-Weinberg equilibrium p-value threshold (default: $HWE)"
  echo "  --king F           KING relatedness cutoff (default: $KING)"
  echo "  --het-cutoff F     Remove samples with |F_het| > F (e.g. 0.20)"
  echo "  --keep-nonauto     Keep non-autosomal / multiallelic variants"
  echo "  --skip-sex         Skip sex-check step"
  echo "  --skip-king        Skip relatedness pruning step"
  echo "  -h, --help         Show this help message"
  exit 0
}

# --- parse arguments ---
if [[ $# -lt 1 ]]; then usage; fi

INPUT=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --out)           OUT="$2"; shift 2 ;;
    --plink)         PLINK="$2"; shift 2 ;;
    --maf)           MAF="$2"; shift 2 ;;
    --geno)          GENO="$2"; shift 2 ;;
    --mind)          MIND="$2"; shift 2 ;;
    --hwe)           HWE="$2"; shift 2 ;;
    --king)          KING="$2"; shift 2 ;;
    --het-cutoff)    HET_CUTOFF="$2"; shift 2 ;;
    --keep-nonauto)  AUTOSOMES_BIALLELIC=false; shift ;;
    --skip-sex)      SKIP_SEX=true; shift ;;
    --skip-king)     SKIP_KING=true; shift ;;
    -h|--help)       usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  INPUT="$1"; shift ;;
  esac
done

# --- validate input ---
if [[ -z "$INPUT" ]]; then
  echo "Error: input .bed file is required." >&2; exit 1
fi
STEM="${INPUT%.bed}"
if [[ ! -f "$INPUT" ]]; then
  if [[ -f "${STEM}.pgen" || -f "${STEM}.bgen" ]]; then
    echo "Error: ${INPUT} not found, but .pgen/.bgen detected for ${STEM}. Convert to PLINK1 binary (.bed/.bim/.fam) first (e.g. plink2 --pfile ${STEM} --make-bed --out ${STEM})." >&2
  else
    echo "Error: file not found: $INPUT" >&2
  fi
  exit 1
fi
if ! command -v "$PLINK" &>/dev/null; then
  if [[ "$PLINK" == "plink" ]] && command -v plink2 &>/dev/null; then
    PLINK="plink2"
  else
    echo "Error: PLINK executable '$PLINK' not found in PATH." >&2; exit 1
  fi
fi

IS_PLINK2=false
if "$PLINK" --version 2>/dev/null | grep -qi "PLINK v2"; then
  IS_PLINK2=true
fi

# Strip .bed extension if present for the stem
if [[ -z "$OUT" ]]; then
  OUT="${STEM}_qc"
fi

ATTRITION_FILE="${OUT}.qc_attrition.txt"
log_attrition() {
  local step="$1" prefix="$2"
  local n_ind=0 n_snp=0
  if [[ -f "${prefix}.fam" ]]; then n_ind=$(wc -l < "${prefix}.fam"); fi
  if [[ -f "${prefix}.bim" ]]; then n_snp=$(wc -l < "${prefix}.bim"); fi
  printf "%s\t%s\t%s\n" "$step" "$n_ind" "$n_snp" >> "$ATTRITION_FILE"
}
printf "Step\tSamples\tVariants\n" > "$ATTRITION_FILE"
log_attrition "input" "$STEM"

echo "============================================================="
echo "PLINK QC pipeline"
echo "  Input:    $STEM"
echo "  Output:   $OUT"
echo "  MAF:      $MAF  GENO: $GENO  MIND: $MIND  HWE: $HWE  KING: $KING"
echo "============================================================="

# --- Step 0 (optional): sex check before autosome-only filtering strips chrX ---
if [[ "$SKIP_SEX" == true ]]; then
  echo "[0/6] Skipping sex check."
elif [[ "$IS_PLINK2" == true ]]; then
  echo "[0/6] Skipping sex check (--check-sex is not supported in PLINK 2)."
else
  echo "[0/6] Sex check (--check-sex) on input genotypes..."
  "$PLINK" --bfile "$STEM" --check-sex --out "${OUT}.step0_sex" || true
fi

# --- Step 1: pre-filter extreme missing SNPs (>0.10) then sample missingness (--mind) ---
echo "[1/6] Sample missingness filter (--mind $MIND)..."
PRE_BFILE="$STEM"
PRE_ARGS=(--bfile "$STEM")
if [[ "$AUTOSOMES_BIALLELIC" == true ]]; then
  if [[ "$IS_PLINK2" == true ]]; then
    PRE_ARGS+=(--chr 1-22 --max-alleles 2 --min-alleles 2)
  else
    PRE_ARGS+=(--chr 1-22 --biallelic-only strict)
  fi
fi
# Avoid letting a handful of >10% missing SNPs drop otherwise clean samples
if awk -v g="$GENO" 'BEGIN{exit !(g < 0.10)}'; then
  "$PLINK" "${PRE_ARGS[@]}" --geno 0.10 --make-bed --out "${OUT}.step1_pregeno"
  log_attrition "step1_pregeno_0.10" "${OUT}.step1_pregeno"
  PRE_BFILE="${OUT}.step1_pregeno"
  STEP1_ARGS=(--bfile "$PRE_BFILE" --mind "$MIND" --make-bed --out "${OUT}.step1_mind")
else
  STEP1_ARGS=("${PRE_ARGS[@]}" --mind "$MIND" --make-bed --out "${OUT}.step1_mind")
fi
"$PLINK" "${STEP1_ARGS[@]}"
log_attrition "step1_mind_${MIND}" "${OUT}.step1_mind"

# --- Step 2: SNP missingness (--geno) ---
echo "[2/6] SNP missingness filter (--geno $GENO)..."
"$PLINK" --bfile "${OUT}.step1_mind" --geno "$GENO" --make-bed --out "${OUT}.step2_geno"
log_attrition "step2_geno_${GENO}" "${OUT}.step2_geno"

# --- Step 3: MAF filter ---
echo "[3/6] Minor allele frequency filter (--maf $MAF)..."
"$PLINK" --bfile "${OUT}.step2_geno" --maf "$MAF" --make-bed --out "${OUT}.step3_maf"
log_attrition "step3_maf_${MAF}" "${OUT}.step3_maf"

# --- Step 4: HWE filter (+ optional |F_het| outlier removal on LD-pruned SNPs) ---
echo "[4/6] Hardy-Weinberg equilibrium filter (--hwe $HWE)..."
"$PLINK" --bfile "${OUT}.step3_maf" --hwe "$HWE" --make-bed --out "${OUT}.step4_hwe"
log_attrition "step4_hwe_${HWE}" "${OUT}.step4_hwe"

if [[ -n "$HET_CUTOFF" ]]; then
  echo "[4b] Checking heterozygosity outliers (|F| > $HET_CUTOFF)..."
  HET_BFILE="${OUT}.step4_hwe"
  if "$PLINK" --bfile "${OUT}.step4_hwe" --chr 1-22 --indep-pairwise 200 50 0.2 --out "${OUT}.step4_prune" >/dev/null 2>&1 \
     && [[ -s "${OUT}.step4_prune.prune.in" ]] \
     && [[ "$(wc -l < "${OUT}.step4_prune.prune.in")" -ge 200 ]]; then
    "$PLINK" --bfile "${OUT}.step4_hwe" --extract "${OUT}.step4_prune.prune.in" --het --out "${OUT}.step4_het"
  else
    echo "  Note: <200 LD-pruned autosomal SNPs; computing --het on unpruned post-HWE SNPs."
    "$PLINK" --bfile "$HET_BFILE" --het --out "${OUT}.step4_het"
  fi
  awk -v cut="$HET_CUTOFF" 'NR>1 {f=$NF+0; if (f > cut || f < -cut) print $1, $2}' "${OUT}.step4_het.het" > "${OUT}.step4_het_outliers.txt"
  if [[ -s "${OUT}.step4_het_outliers.txt" ]]; then
    echo "  Removing $(wc -l < "${OUT}.step4_het_outliers.txt") heterozygosity outlier(s)..."
    "$PLINK" --bfile "${OUT}.step4_hwe" --remove "${OUT}.step4_het_outliers.txt" --make-bed --out "${OUT}.step4_hwe_het"
    mv "${OUT}.step4_hwe_het.bed" "${OUT}.step4_hwe.bed"
    mv "${OUT}.step4_hwe_het.bim" "${OUT}.step4_hwe.bim"
    mv "${OUT}.step4_hwe_het.fam" "${OUT}.step4_hwe.fam"
    log_attrition "step4b_het_${HET_CUTOFF}" "${OUT}.step4_hwe"
  fi
fi

# --- Step 5: preserve step5_sex intermediate for downstream compatibility ---
cp "${OUT}.step4_hwe.bed" "${OUT}.step5_sex.bed"
cp "${OUT}.step4_hwe.bim" "${OUT}.step5_sex.bim"
cp "${OUT}.step4_hwe.fam" "${OUT}.step5_sex.fam"

# --- Step 6: relatedness pruning via KING (optional) ---
if [[ "$SKIP_KING" == true ]]; then
  echo "[6/6] Skipping relatedness pruning."
  cp "${OUT}.step5_sex.bed" "$OUT.bed"
  cp "${OUT}.step5_sex.bim" "$OUT.bim"
  cp "${OUT}.step5_sex.fam" "$OUT.fam"
elif [[ "$IS_PLINK2" == true ]]; then
  echo "[6/6] Relatedness pruning (--king-cutoff $KING)..."
  "$PLINK" --bfile "${OUT}.step5_sex" --king-cutoff "$KING" --make-bed --out "$OUT"
else
  echo "[6/6] Skipping KING relatedness pruning (--king-cutoff requires PLINK 2)."
  cp "${OUT}.step5_sex.bed" "$OUT.bed"
  cp "${OUT}.step5_sex.bim" "$OUT.bim"
  cp "${OUT}.step5_sex.fam" "$OUT.fam"
fi

# --- Generate QC summary tables (.imiss/.lmiss/.frq or .smiss/.vmiss/.afreq + .het) ---
log_attrition "final_qc" "$OUT"
echo "[QC summary] Computing missingness, allele frequencies, and heterozygosity..."
"$PLINK" --bfile "$OUT" --missing --freq --het --out "$OUT"

echo ""
echo "============================================================="
echo "QC complete. Final QC'd data: ${OUT}.bed / ${OUT}.bim / ${OUT}.fam"
echo "Attrition summary: ${ATTRITION_FILE}"
echo "Intermediate files prefixed with ${OUT}.step*"
echo "============================================================="
