#!/usr/bin/env bash
# =============================================================================
# test_null_controls.sh — Negative / null-control tests for the PRS pipeline
#
# Verifies:
#   1. Discovery/target sample-overlap guard fails when FID/IID overlap exists
#   2. 200-permutation phenotype null: mean AUC in [0.48, 0.52] & 95% CI covers 0.50
#   3. 50-draw random-SNP PRS null: mean AUC in [0.48, 0.52] & 95% CI covers 0.50
#
# Usage:
#   bash tests/test_null_controls.sh
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
SCRIPTS="$REPO/scripts"

PLINK_CMD="$(command -v plink || command -v plink2 || true)"
if [[ -z "$PLINK_CMD" ]]; then
  echo "SKIP: plink/plink2 not installed."
  exit 0
fi
IS_PLINK2=false
if "$PLINK_CMD" --version 2>/dev/null | grep -qi "PLINK v2"; then IS_PLINK2=true; fi

TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/gwas_prs_null_XXXXXX")"
trap 'rm -rf "$TMP_DIR"' EXIT

echo "Working in temp dir: $TMP_DIR"

# Simulate discovery + independent target cohort
Rscript "$SCRIPTS/01_simulate_data.R" \
  --n-ind 400 --n-snp 2000 --n-chr 2 --n-blocks-chr 5 \
  --n-causal 40 --h2 0.3 --binary --prevalence 0.10 \
  --target --target-ind 400 --seed 123 --out "$TMP_DIR/sim" >/dev/null

# Build a synthetic .snpRes from .bim
awk 'BEGIN{print "Id Name Chrom Position A1 A2 A1Frq A1Effect SE PIP"}
     NR<=200 { eff = (NR % 2 == 0 ? 0.05 : -0.05); printf "%d %s %s %d %s %s 0.5 %.6f 0.01 0.1\n", NR, $2, $1, $4, $5, $6, eff }' \
  "$TMP_DIR/sim.bim" > "$TMP_DIR/null_rand.snpRes"

# --- Test 1: Discovery/target overlap guard must fail ---
echo "[1/3] Testing discovery/target overlap guard..."
if bash "$SCRIPTS/07_prs_from_sbayesr.sh" "$TMP_DIR/sim" "$TMP_DIR/null_rand" \
     --discovery-fam "$TMP_DIR/sim.fam" --plink "$PLINK_CMD" --out "$TMP_DIR/overlap_fail" >/dev/null 2>&1; then
  echo "ERROR: overlap guard did not fail on identical discovery/target .fam" >&2
  exit 1
fi
echo "  PASS: overlap guard rejected shared FID/IID"

# --- Test 2: 200-permutation phenotype null ---
echo "[2/3] Testing 200-permutation phenotype null..."
bash "$SCRIPTS/07_prs_from_sbayesr.sh" "$TMP_DIR/sim_target" "$TMP_DIR/null_rand" \
  --discovery-fam "$TMP_DIR/sim.fam" --pheno "$TMP_DIR/sim_target.pheno" \
  --prevalence 0.10 --plink "$PLINK_CMD" --out "$TMP_DIR/base_prs" >/dev/null

PRS_FILE="$TMP_DIR/base_prs.sscore"
if [[ ! -f "$PRS_FILE" ]]; then PRS_FILE="$TMP_DIR/base_prs.profile"; fi

Rscript -e '
args <- commandArgs(trailingOnly = TRUE)
prs_path <- args[1]; pheno_path <- args[2]
hdr <- strsplit(sub("^#+", "", trimws(readLines(prs_path, n = 1L))), "\\s+")[[1L]]
prs <- read.table(prs_path, skip = 1L, header = FALSE, colClasses = c("character", "character", rep(NA, length(hdr) - 2L)))
names(prs)[seq_along(hdr)] <- hdr
sc <- intersect(c("SCORE1_SUM", "SCORESUM", "SCORE1_AVG", "SCORE"), names(prs))[1L]
ph <- read.table(pheno_path, header = TRUE, colClasses = c("character", "character", NA))
m <- merge(prs[, c("FID", "IID", sc)], ph, by = c("FID", "IID"))
y <- m[[4L]]; s <- m[[3L]]
n1 <- sum(y == 1); n0 <- sum(y == 0)
rk <- rank(s)

set.seed(42)
aucs <- replicate(200L, {
  yp <- sample(y)
  (sum(rk[yp == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
})
mu <- mean(aucs); qs <- quantile(aucs, c(0.025, 0.975))
cat(sprintf("  200-perm AUC: mean=%.4f, 95%% interval=[%.4f, %.4f]\n", mu, qs[1], qs[2]))
if (mu < 0.48 || mu > 0.52 || qs[1] > 0.50 || qs[2] < 0.50) {
  stop("Permutation null failed: mean outside [0.48, 0.52] or 95% interval excludes 0.50")
}
' "$PRS_FILE" "$TMP_DIR/sim_target.pheno"
echo "  PASS: 200-permutation null centered at 0.50"

# --- Test 3: 50-draw random-SNP PRS null ---
echo "[3/3] Testing 50-draw random-SNP PRS null..."
head -n 500 "$TMP_DIR/sim_target.bim" | awk '{print $2}' > "$TMP_DIR/rand500.snplist"
if [[ "$IS_PLINK2" == true ]]; then
  "$PLINK_CMD" --bfile "$TMP_DIR/sim_target" --extract "$TMP_DIR/rand500.snplist" --export A --out "$TMP_DIR/target_raw" >/dev/null
else
  "$PLINK_CMD" --bfile "$TMP_DIR/sim_target" --extract "$TMP_DIR/rand500.snplist" --recode A --out "$TMP_DIR/target_raw" >/dev/null
fi

Rscript - "$TMP_DIR/target_raw.raw" "$TMP_DIR/sim_target.pheno" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
raw <- read.table(args[1], header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
ph  <- read.table(args[2], header = TRUE, colClasses = c("character", "character", NA))
raw$FID <- as.character(raw$FID); raw$IID <- as.character(raw$IID)
m <- merge(ph, raw, by = c("FID", "IID"))
y <- m[[3L]]; n1 <- sum(y == 1); n0 <- sum(y == 0)
G <- as.matrix(m[, 8:ncol(m)])
for (j in seq_len(ncol(G))) {
  na_idx <- is.na(G[, j])
  if (any(na_idx)) G[na_idx, j] <- mean(G[!na_idx, j])
}
set.seed(99)
aucs <- replicate(50L, {
  idx <- sample(ncol(G), 100L)
  w <- rnorm(100L, 0, 0.05)
  s <- as.numeric(G[, idx] %*% w)
  rk <- rank(s)
  (sum(rk[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
})
mu <- mean(aucs); qs <- quantile(aucs, c(0.025, 0.975))
cat(sprintf("  50-draw random-SNP AUC: mean=%.4f, 95%% interval=[%.4f, %.4f]\n", mu, qs[1], qs[2]))
if (mu < 0.48 || mu > 0.52 || qs[1] > 0.50 || qs[2] < 0.50) {
  stop("Random-SNP null failed: mean outside [0.48, 0.52] or 95% interval excludes 0.50")
}
RS
echo "  PASS: 50-draw random-SNP PRS null centered at 0.50"

echo ""
echo "NULL CONTROLS: ALL CHECKS PASSED"
