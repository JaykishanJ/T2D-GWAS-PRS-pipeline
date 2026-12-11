#!/usr/bin/env bash
# =============================================================================
# 05_gcta_greml.sh — SNP heritability estimation with GCTA-GREML
#
# Estimates the proportion of phenotypic variance explained by all SNPs
# (SNP heritability, h2_snp) using a genomic relationship matrix.
#
# Usage:
#   bash scripts/05_gcta_greml.sh <prefix_qc> <grm_prefix> [--pheno <file>] \
#       [--covar <file>] [--covar-name C1,C2] [--mpheno N] [--out <prefix>] \
#       [--gcta gcta64] [--threads N] [--reml-algo average]
#
# Output: <out>.hsq (heritability estimate), <out>.log
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

# --- defaults ---
GENO=""
GRM=""
PHENO=""
COVAR=""
QCOVAR=""
COVAR_NAMES=""
DISCRETE_COVAR_NAMES=""
MPHENO=""
PHENO_NAME=""
OUT=""
GCTA="gcta64"
THREADS=1
REML_ALGO="0"
PREVALENCE=""

usage() {
  echo "Usage: $0 <prefix_qc> <grm_prefix> [options]"
  echo ""
  echo "Required:"
  echo "  prefix_qc    PLINK binary file prefix (bed/bim/fam)"
  echo "  grm_prefix   GCTA GRM prefix (from 04_gcta_grm.sh)"
  echo ""
  echo "Options:"
  echo "  --pheno FILE       Phenotype file (FID IID pheno1 pheno2 ...)"
  echo "  --pheno-name NAME  Phenotype column name (for multi-phenotype files)"
  echo "  --covar FILE       Covariate file (FID IID cov1 cov2 ...; auto-splits discrete/quantitative)"
  echo "  --qcovar FILE    Quantitative covariate file (FID IID qcov1 ...)"
  echo "  --covar-name NAMES  Comma-separated covariate names"
  echo "  --discrete-covar NAMES  Comma-separated covariates forced to discrete --covar"
  echo "  --mpheno N       Phenotype column number (1-based after FID IID)"
  echo "  --out PREFIX     Output prefix (default: grm_prefix + _hsq)"
  echo "  --gcta PATH      Path to gcta64 executable (default: gcta64)"
  echo "  --threads N      Number of threads (default: $THREADS)"
  echo "  --reml-algo ALGO REML algorithm: 0|average (AI), 1|fisher, 2|em (default: $REML_ALGO)"
  echo "  --prevalence K   Disease prevalence (0-1) for binary-trait liability-scale h2"
  echo "  -h, --help       Show this help message"
  exit 0
}

# --- parse arguments ---
if [[ $# -lt 2 ]]; then usage; fi

GENO="$1"; shift
GRM="$1"; shift

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pheno)       PHENO="$2"; shift 2 ;;
    --pheno-name)  PHENO_NAME="$2"; shift 2 ;;
    --covar)       COVAR="$2"; shift 2 ;;
    --qcovar)      QCOVAR="$2"; shift 2 ;;
    --covar-name)  COVAR_NAMES="$2"; shift 2 ;;
    --discrete-covar) DISCRETE_COVAR_NAMES="$2"; shift 2 ;;
    --mpheno)      MPHENO="$2"; shift 2 ;;
    --out)         OUT="$2"; shift 2 ;;
    --gcta)        GCTA="$2"; shift 2 ;;
    --threads)     THREADS="$2"; shift 2 ;;
    --reml-algo)   REML_ALGO="$2"; shift 2 ;;
    --prevalence)  PREVALENCE="$2"; shift 2 ;;
    -h|--help)     usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  echo "Unexpected argument: $1" >&2; usage ;;
  esac
done

case "$REML_ALGO" in
  0|average|ai|AI) REML_ALG_NUM="0" ;;
  1|fisher)        REML_ALG_NUM="1" ;;
  2|em|EM)         REML_ALG_NUM="2" ;;
  *) echo "Error: --reml-algo must be 0|average, 1|fisher, or 2|em." >&2; exit 1 ;;
esac

# --- validate ---
if [[ ! -f "${GENO}.bed" ]]; then echo "Error: ${GENO}.bed not found." >&2; exit 1; fi
if [[ ! -f "${GRM}.grm.id" ]]; then echo "Error: ${GRM}.grm.id not found." >&2; exit 1; fi
if ! command -v "$GCTA" &>/dev/null; then echo "Error: GCTA '$GCTA' not found." >&2; exit 1; fi
if [[ -z "$OUT" ]]; then OUT="${GRM}_hsq"; fi

if [[ -z "$PHENO" ]]; then
  echo "Warning: no phenotype file. GREML will use .fam phenotype."
fi

echo "============================================================="
echo "GCTA-GREML SNP heritability"
echo "  Genotypes:   $GENO"
echo "  GRM:         $GRM"
echo "  Output:      $OUT"
echo "  Phenotype:   ${PHENO:-<from .fam>}  MPHENO: ${MPHENO:-none}"
echo "  Threads:     $THREADS  REML alg: $REML_ALG_NUM"
echo "============================================================="

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

ARGS=(--grm "$GRM" --reml --reml-alg "$REML_ALG_NUM" --thread-num "$THREADS" --out "$OUT")
if [[ -n "$PREVALENCE" ]]; then ARGS+=(--prevalence "$PREVALENCE"); fi

if [[ -n "$PHENO" ]]; then
  cat > "$TMP_DIR/prep_pheno.R" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
inp <- args[1]; outp <- args[2]; pname <- args[3]; mpheno <- args[4]
lines <- readLines(inp, warn = FALSE)
lines <- lines[nzchar(trimws(lines))]
resolved <- mpheno
if (length(lines) > 0L) {
  hdr <- strsplit(trimws(lines[1L]), "\\s+")[[1L]]
  if (toupper(sub("^#+", "", hdr[1L])) == "FID") {
    if (nzchar(pname)) {
      pcols <- hdr[-c(1L, 2L)]
      idx <- match(pname, pcols)
      if (is.na(idx)) stop(sprintf("Phenotype '%s' not found in %s", pname, inp))
      resolved <- as.character(idx)
    }
    lines <- lines[-1L]
  }
}
writeLines(lines, outp)
cat(resolved)
RS
  RESOLVED_MPHENO="$(Rscript "$TMP_DIR/prep_pheno.R" "$PHENO" "$TMP_DIR/pheno.txt" "$PHENO_NAME" "$MPHENO")"
  ARGS+=(--pheno "$TMP_DIR/pheno.txt")
  if [[ -n "$RESOLVED_MPHENO" ]]; then ARGS+=(--mpheno "$RESOLVED_MPHENO"); fi
fi

if [[ -n "$COVAR" ]]; then
  cat > "$TMP_DIR/prep_covar.R" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
inp <- args[1]; names_arg <- args[2]; d_out <- args[3]; q_out <- args[4]
force_disc_arg <- if (length(args) >= 5L) args[5] else ""
first_line <- readLines(inp, n = 1L, warn = FALSE)
if (length(first_line) == 0L) quit(status = 0L)

first_parts <- strsplit(trimws(first_line[1L]), "\\s+")[[1L]]
hdr <- NULL
has_hdr <- toupper(sub("^#+", "", first_parts[1L])) == "FID"
if (has_hdr) {
  hdr <- first_parts
  df <- read.table(inp, skip = 1L, header = FALSE, comment.char = "",
                   colClasses = "character", stringsAsFactors = FALSE, fill = TRUE)
} else {
  df <- read.table(inp, header = FALSE, comment.char = "",
                   colClasses = "character", stringsAsFactors = FALSE, fill = TRUE)
}
if (nrow(df) == 0L || ncol(df) < 3L) quit(status = 0L)

n_cols <- ncol(df)
if (nzchar(names_arg) && !is.null(hdr)) {
  want <- trimws(strsplit(names_arg, ",")[[1L]])
  want <- want[nzchar(want)]
  col_idx <- match(want, hdr)
  col_idx <- col_idx[!is.na(col_idx)]
} else {
  col_idx <- seq(3L, n_cols)
}

known_cat <- c("sex", "gender", "batch", "array", "site", "centre", "center", "cohort", "ancestry", "pop", "chip")
if (nzchar(force_disc_arg)) {
  forced <- trimws(strsplit(force_disc_arg, ",")[[1L]])
  forced <- forced[nzchar(forced)]
  if (!is.null(hdr)) {
    missing_dc <- setdiff(forced, hdr)
    if (length(missing_dc) > 0L) {
      stop(sprintf("--discrete-covar column(s) not found in %s: %s", inp, paste(missing_dc, collapse = ", ")))
    }
  }
  known_cat <- unique(c(known_cat, tolower(forced)))
}
disc_idx <- integer(0)
quant_idx <- integer(0)
for (c in col_idx) {
  cname <- if (!is.null(hdr) && c <= length(hdr)) tolower(hdr[c]) else ""
  vals <- df[[c]]
  vals <- vals[!is.na(vals) & nzchar(vals) & !vals %in% c("NA", "nan", "NaN", "-9")]
  if (length(vals) == 0L) next
  if (cname %in% known_cat) {
    disc_idx <- c(disc_idx, c)
    next
  }
  nums <- suppressWarnings(as.numeric(vals))
  if (any(is.na(nums))) {
    # Non-numeric strings must go to discrete --covar
    disc_idx <- c(disc_idx, c)
  } else {
    is_float <- any(grepl("\\.", vals) & (nums %% 1 != 0))
    if (is_float || length(unique(vals)) > 10L) {
      quant_idx <- c(quant_idx, c)
    } else {
      disc_idx <- c(disc_idx, c)
    }
  }
}

if (length(disc_idx) > 0L) {
  d_mat <- df[, c(1L, 2L, disc_idx), drop = FALSE]
  write.table(d_mat, file = d_out, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}
if (length(quant_idx) > 0L) {
  q_mat <- df[, c(1L, 2L, quant_idx), drop = FALSE]
  write.table(q_mat, file = q_out, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}
cat(sprintf("[covar] Routed %d discrete (--covar) and %d quantitative (--qcovar) covariate(s).\n",
            length(disc_idx), length(quant_idx)), file = stderr())
RS
  Rscript "$TMP_DIR/prep_covar.R" "$COVAR" "$COVAR_NAMES" "$TMP_DIR/covar.txt" "$TMP_DIR/qcovar_from_cov.txt" "$DISCRETE_COVAR_NAMES"
  if [[ -s "$TMP_DIR/covar.txt" ]]; then ARGS+=(--covar "$TMP_DIR/covar.txt"); fi
  if [[ -s "$TMP_DIR/qcovar_from_cov.txt" ]]; then ARGS+=(--qcovar "$TMP_DIR/qcovar_from_cov.txt"); fi
fi

if [[ -n "$QCOVAR" ]]; then
  awk 'NR==1 && toupper($1) ~ /^#?FID$/ {next} NF>0 {print}' "$QCOVAR" > "$TMP_DIR/qcovar_explicit.txt"
  ARGS+=(--qcovar "$TMP_DIR/qcovar_explicit.txt")
fi

echo "Running: $GCTA ${ARGS[*]}"
"$GCTA" "${ARGS[@]}"

echo ""
echo "============================================================="
echo "GREML complete. Heritability report: ${OUT}.hsq"
echo "============================================================="
