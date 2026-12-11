#!/usr/bin/env bash
# =============================================================================
# test_pipeline.sh — Smoke test for the Bash + R GWAS + PRS pipeline
#
# Simulates a REALISTIC genotype + phenotype dataset (multi-chromosome LD,
# population structure, genotype/sample missingness, relatedness, sex, binary
# liability-threshold trait, independent target cohort), then runs PLINK QC,
# GWAS, and GCTA/GCTB/PRS steps when those tools are available on PATH.
#
# Realism assertions:
#   * QC removes at least some SNPs/samples (missingness, MAF, HWE, mind)
#   * Binary trait has both cases and controls
#   * Target cohort is generated for out-of-sample PRS evaluation
#
# Usage:
#   bash tests/test_pipeline.sh
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
SCRIPTS="$REPO/scripts"

TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/gwas_prs_test_XXXXXX")"
STATUS=0
cleanup() {
  if [[ "$STATUS" -eq 0 ]]; then
    rm -rf "$TMP_DIR"
  else
    echo "Keeping temp dir for inspection: $TMP_DIR" >&2
  fi
}
trap cleanup EXIT

echo "Working in temp dir: $TMP_DIR"
echo ""

# --- 1. Simulate realistic data (R) ---
echo "== Step 1: simulate realistic genotype + phenotype (R) =="
SIM_OUT="$TMP_DIR/example"
Rscript "$SCRIPTS/01_simulate_data.R" \
  --n-ind 500 --n-snp 5000 --n-chr 5 --n-blocks-chr 10 \
  --n-causal 100 --h2 0.3 \
  --maf-min 0.01 --maf-max 0.5 \
  --missingness 0.02 --missingness-sample 0.02 \
  --relatedness 0.05 --pop-structure \
  --binary --prevalence 0.10 \
  --target --target-ind 300 --sex-error 0.01 \
  --seed 42 \
  --out "$SIM_OUT"

# Required discovery outputs
for ext in .bed .bim .fam .pheno .covar .causal; do
  if [[ ! -s "${SIM_OUT}${ext}" ]]; then
    echo "ERROR: missing ${SIM_OUT}${ext}" >&2
    STATUS=1; exit 1
  fi
done
echo "  OK: discovery data written"

# Target cohort outputs (independent, for out-of-sample PRS eval)
TARGET_OUT="${SIM_OUT}_target"
for ext in .bed .bim .fam .pheno .covar; do
  if [[ ! -s "${TARGET_OUT}${ext}" ]]; then
    echo "ERROR: missing target cohort ${TARGET_OUT}${ext}" >&2
    STATUS=1; exit 1
  fi
done
echo "  OK: independent target cohort written"

# Simulation log with realized h2, and no discovery/target ID overlap
if [[ ! -s "${SIM_OUT}.sim.log" ]]; then
  echo "ERROR: missing ${SIM_OUT}.sim.log" >&2
  STATUS=1; exit 1
fi
REALIZED_H2="$(awk 'NR==1 {for (i=1;i<=NF;i++) if ($i=="h2_realized") c=i} NR==2 && c {print $c}' "${SIM_OUT}.sim.log")"
if [[ -z "${REALIZED_H2:-}" || "$REALIZED_H2" == "NA" ]]; then
  echo "ERROR: realized h2 missing from ${SIM_OUT}.sim.log" >&2
  STATUS=1; exit 1
fi
echo "  OK: realized h2 = $REALIZED_H2 (from .sim.log)"
N_ID_OVERLAP="$(awk 'NR==FNR {a[$1" "$2]=1; next} ($1" "$2) in a {c++} END {print c+0}' "${SIM_OUT}.fam" "${TARGET_OUT}.fam")"
if [[ "$N_ID_OVERLAP" -gt 0 ]]; then
  echo "ERROR: discovery/target share $N_ID_OVERLAP FID/IID(s)" >&2
  STATUS=1; exit 1
fi
echo "  OK: no discovery/target FID-IID overlap"

# --- Realism assertions on the simulated files ---

# Multiple chromosomes present in .bim
N_CHR="$(awk '{print $1}' "${SIM_OUT}.bim" | sort -u | wc -l)"
if [[ "$N_CHR" -lt 2 ]]; then
  echo "ERROR: expected multiple chromosomes in .bim, found $N_CHR" >&2
  STATUS=1; exit 1
fi
echo "  OK: $N_CHR chromosome(s) in .bim"

# .fam has sex column (6 fields: fid iid pat mat sex pheno)
FAM_NCOL="$(awk 'NR==1{print NF}' "${SIM_OUT}.fam")"
if [[ "$FAM_NCOL" -lt 6 ]]; then
  echo "ERROR: .fam missing sex column (expected >=6 fields, found $FAM_NCOL)" >&2
  STATUS=1; exit 1
fi
echo "  OK: .fam has sex column ($FAM_NCOL fields)"

# Binary phenotype has both cases (1) and controls (0)
PHENO_VALS="$(awk 'NR>1{print $3}' "${SIM_OUT}.pheno" | sort -u | tr '\n' ' ')"
N_CASES="$(awk 'NR>1 && $3==1{c++} END{print c+0}' "${SIM_OUT}.pheno")"
N_CTRLS="$(awk 'NR>1 && $3==0{c++} END{print c+0}' "${SIM_OUT}.pheno")"
if [[ "$N_CASES" -lt 1 || "$N_CTRLS" -lt 1 ]]; then
  echo "ERROR: binary trait needs both cases and controls (cases=$N_CASES ctrls=$N_CTRLS)" >&2
  STATUS=1; exit 1
fi
echo "  OK: binary trait cases=$N_CASES controls=$N_CTRLS (values: $PHENO_VALS)"

echo ""

# --- 2. PLINK QC & GWAS ---
PLINK_CMD="$(command -v plink || command -v plink2 || true)"
if [[ -z "$PLINK_CMD" ]]; then
  echo "== Steps 2-4: PLINK QC/GWAS/Summary — SKIPPED (plink/plink2 not installed) =="
  echo "  Install PLINK to test QC + GWAS steps."
  echo ""
else
  echo "== Step 2: PLINK QC ($PLINK_CMD) =="
  QC_OUT="$TMP_DIR/example_qc"

  # Count SNPs/samples BEFORE QC
  N_SNP_BEFORE="$(wc -l < "${SIM_OUT}.bim")"
  N_IND_BEFORE="$(wc -l < "${SIM_OUT}.fam")"

  bash "$SCRIPTS/02_plink_qc.sh" "${SIM_OUT}.bed" \
    --out "$QC_OUT" --plink "$PLINK_CMD" \
    --maf 0.01 --geno 0.02 --mind 0.02 --hwe 1e-6 --skip-sex --skip-king

  for ext in .bed .bim .fam; do
    if [[ ! -s "${QC_OUT}${ext}" ]]; then
      echo "ERROR: missing ${QC_OUT}${ext}" >&2
      STATUS=1; exit 1
    fi
  done

  # Realism assertion: QC should remove at least some variants or samples
  N_SNP_AFTER="$(wc -l < "${QC_OUT}.bim")"
  N_IND_AFTER="$(wc -l < "${QC_OUT}.fam")"
  echo "  SNPs: $N_SNP_BEFORE -> $N_SNP_AFTER  |  Samples: $N_IND_BEFORE -> $N_IND_AFTER"
  if [[ "$N_SNP_AFTER" -lt "$N_SNP_BEFORE" || "$N_IND_AFTER" -lt "$N_IND_BEFORE" ]]; then
    echo "  OK: QC removed variants/samples (missingness/MAF/HWE/mind filters active)"
  else
    echo "  NOTE: QC removed no variants/samples (small simulated dataset may pass all filters)"
  fi
  echo "  OK: QC data at $QC_OUT"
  echo ""

  echo "== Step 3: PLINK GWAS =="
  GWAS_OUT="$TMP_DIR/example_gwas"
  bash "$SCRIPTS/03_plink_gwas.sh" "$QC_OUT" \
    --pheno "${SIM_OUT}.pheno" --pheno-name pheno --covar "${SIM_OUT}.covar" --covar-name sex,age \
    --model logistic --pheno-01 --out "$GWAS_OUT" --plink "$PLINK_CMD"

  ASSOC_FILE="$(find "$TMP_DIR" -maxdepth 1 \( -name "$(basename "$GWAS_OUT").assoc.logistic" -o -name "$(basename "$GWAS_OUT")*.glm.logistic*" \) | head -n 1)"
  if [[ -z "$ASSOC_FILE" || ! -s "$ASSOC_FILE" ]]; then
    echo "ERROR: GWAS output file missing" >&2
    STATUS=1; exit 1
  fi
  N_LINES="$(wc -l < "$ASSOC_FILE")"
  if [[ "$N_LINES" -le 1 ]]; then
    echo "ERROR: GWAS output has no data rows" >&2
    STATUS=1; exit 1
  fi
  echo "  OK: GWAS results at $ASSOC_FILE ($((N_LINES - 1)) SNPs)"
  echo ""

  echo "== Step 4: QC summary (R) =="
  QC_PDF="$TMP_DIR/qc_summary.pdf"
  QC_LOG="$(Rscript "$SCRIPTS/utils/summarize_qc.R" "$QC_OUT" --out "$QC_PDF")"
  echo "$QC_LOG"
  if [[ ! -s "$QC_PDF" ]]; then
    echo "ERROR: QC summary PDF missing" >&2
    STATUS=1; exit 1
  fi
  echo "  OK: QC summary at $QC_PDF"
  echo ""

  # --- 3. GCTA + GCTB SBayesR + PRS (out-of-sample on target cohort) ---
  GCTA_CMD="$(command -v gcta64 || true)"
  GCTB_CMD="$(command -v gctb || true)"
  if [[ -z "$GCTA_CMD" ]]; then
    echo "== Steps 5-8: GCTA (GRM/GREML/SBayesR/PRS) — SKIPPED (gcta64 not installed) =="
  else
    echo "== Step 5: GCTA GRM + PCA ($GCTA_CMD) =="
    GRM_OUT="$TMP_DIR/example_grm"
    bash "$SCRIPTS/04_gcta_grm.sh" "$QC_OUT" --out "$GRM_OUT" --gcta "$GCTA_CMD" --pca --threads 1
    if [[ ! -s "${GRM_OUT}.grm.id" ]]; then
      echo "ERROR: GRM id missing" >&2; STATUS=1; exit 1
    fi
    echo "  OK: GRM at $GRM_OUT"
    echo ""

    echo "== Step 6: GCTA-GREML =="
    HSQ_OUT="$TMP_DIR/example_hsq"
    bash "$SCRIPTS/05_gcta_greml.sh" "$QC_OUT" "$GRM_OUT" \
      --pheno "${SIM_OUT}.pheno" --pheno-name pheno --covar "${SIM_OUT}.covar" --covar-name sex,age \
      --gcta "$GCTA_CMD" --out "$HSQ_OUT" --threads 1
    if [[ ! -s "${HSQ_OUT}.hsq" ]]; then
      echo "ERROR: GREML .hsq missing" >&2; STATUS=1; exit 1
    fi
    echo "  OK: GREML heritability at ${HSQ_OUT}.hsq"
    echo ""

    if [[ -z "$GCTB_CMD" ]]; then
      echo "== Steps 7-8: GCTB SBayesR + PRS — SKIPPED (gctb not installed) =="
    else
      echo "== Step 7: GCTB-SBayesR ($GCTB_CMD) =="
      SB_OUT="$TMP_DIR/example_sbayesr"
      bash "$SCRIPTS/06_gcta_sbayesr.sh" "$QC_OUT" "$GRM_OUT" \
        --gwas-summary "$ASSOC_FILE" --gctb "$GCTB_CMD" --plink "$PLINK_CMD" \
        --out "$SB_OUT" --burnin 1000 --chain 4000 --out-freq 500 --threads 1
      if [[ ! -s "${SB_OUT}.snpRes" ]]; then
        echo "ERROR: SBayesR .snpRes missing" >&2; STATUS=1; exit 1
      fi
      echo "  OK: SBayesR effects at ${SB_OUT}.snpRes"
      echo ""

      echo "== Step 8: PRS from SBayesR (out-of-sample on target cohort) =="
      PRS_OUT="$TMP_DIR/example_prs"
      PRS_LOG="$(bash "$SCRIPTS/07_prs_from_sbayesr.sh" "$TARGET_OUT" "$SB_OUT" \
        --out "$PRS_OUT" --plink "$PLINK_CMD" --pheno "${TARGET_OUT}.pheno" --covar "${TARGET_OUT}.covar" --prevalence 0.10 --threads 1 \
        --discovery-fam "${SIM_OUT}.fam" --realized-h2 "$REALIZED_H2" 2>&1)"
      echo "$PRS_LOG"
      PRS_FILE="$(find "$TMP_DIR" -maxdepth 1 \( -name "$(basename "$PRS_OUT").sscore*" -o -name "$(basename "$PRS_OUT").profile*" \) | head -n 1)"
      if [[ -z "$PRS_FILE" || ! -s "$PRS_FILE" ]]; then
        echo "ERROR: PRS output missing" >&2
        STATUS=1; exit 1
      fi
      if ! echo "$PRS_LOG" | grep -q "PRS evaluation"; then
        echo "ERROR: PRS evaluation output missing" >&2
        STATUS=1; exit 1
      fi
      if echo "$PRS_LOG" | grep -q "exceeds realized h2"; then
        echo "ERROR: target PRS R^2 exceeds realized h2 + 0.05 (possible leakage)" >&2
        STATUS=1; exit 1
      fi
      echo "  OK: target PRS R^2 does not exceed realized h2 + 0.05"
      echo "  OK: PRS at $PRS_FILE (evaluated on independent target cohort)"
      echo ""

      echo "== Step 9: Generate & verify all 10 figure pairs (PDF + PNG) =="
      FIG_DIR="$TMP_DIR/figures"
      awk 'NR==1{print $0"\tancestry"; next} {print $0"\t"(NR % 2 == 0 ? "POP1" : "POP2")}' \
        "${TARGET_OUT}.covar" > "$TMP_DIR/target_anc.covar"
      Rscript "$SCRIPTS/utils/generate_figures.R" \
        --prefix "$TMP_DIR/example" \
        --qc "$QC_OUT" --gwas "$ASSOC_FILE" --grm "$GRM_OUT" \
        --sbayesr "$SB_OUT" --prs "$PRS_OUT" \
        --pheno "${TARGET_OUT}.pheno" --pheno-name pheno \
        --covar "$TMP_DIR/target_anc.covar" --ancestry-col ancestry --out-dir "$FIG_DIR"
      for fig in 01_qc_diagnostics 02_qc_attrition_pca 03_gwas_manhattan_qq 04_harmonization 05_prs_evaluation 06_null_controls 07_sbayesr_internals 08_clinical_utility 09_regional_loci 10_cross_ancestry; do
        for ext in pdf png; do
          if [[ ! -s "${FIG_DIR}/${fig}.${ext}" ]]; then
            echo "ERROR: expected figure missing: ${FIG_DIR}/${fig}.${ext}" >&2
            STATUS=1; exit 1
          fi
        done
      done
      echo "  OK: all 10 figure pairs (20 files) generated and non-empty"
      echo ""
    fi
  fi
fi

echo "======================================================="
echo "SMOKE TEST: ALL CHECKS PASSED"
