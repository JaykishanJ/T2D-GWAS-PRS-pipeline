#!/usr/bin/env bash
# =============================================================================
# 06_gcta_sbayesr.sh — SBayesR SNP effect estimation with GCTB
#
# Runs GCTB-SBayesR (--sbayes R), a Bayesian variable-selection model that
# jointly estimates SNP effects under a 4-component mixture prior (zero, small,
# medium, large variances). Builds a sparse LD matrix if --ldm is not provided
# and converts PLINK GWAS summary statistics to COJO .ma format if needed.
#
# Reference: Lloyd-Jones LR et al. (2019) Nature Communications; GCTB manual.
#
# Usage:
#   bash scripts/06_gcta_sbayesr.sh <prefix_qc> [<grm_prefix>] [--pheno <file>] \
#       [--covar <file>] [--covar-name C1,C2] [--mpheno N] [--gwas-summary <file>] \
#       [--ldm <prefix>] [--out <prefix>] [--gctb gctb] [--plink plink] \
#       [--burnin 10000] [--chain 50000] [--out-freq 100] \
#       [--pi 0.95,0.02,0.02,0.01] [--gamma 0.0,0.01,0.1,1.0] [--threads N]
#
# Output: <out>.snpRes (posterior SNP effects), <out>.mcmcsamples*, .log
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

# --- defaults ---
GENO=""
GRM=""
PHENO=""
COVAR=""
COVAR_NAMES=""
MPHENO=""
PHENO_NAME=""
GWAS_SUMMARY=""
LDM=""
MLDM=""
MODEL="linear"
OUT=""
GCTB="gctb"
PLINK="plink"
BURNIN=10000
CHAIN=50000
OUT_FREQ=100
PI="0.95,0.02,0.02,0.01"
GAMMA="0.0,0.01,0.1,1.0"
THREADS=1
MIN_INFO="0.8"
ALLOW_ZERO_EFFECTS=false

usage() {
  echo "Usage: $0 <prefix_qc> [<grm_prefix>] [options]"
  echo ""
  echo "Required:"
  echo "  prefix_qc    PLINK binary file prefix (bed/bim/fam)"
  echo "  grm_prefix   Optional GCTA GRM prefix (kept for pipeline compatibility)"
  echo ""
  echo "Options:"
  echo "  --gwas-summary FILE  GWAS summary stats (.ma or PLINK .glm.linear/.assoc.linear)"
  echo "  --ldm PREFIX         Pre-built GCTB LD matrix prefix (e.g. prefix.ldm.sparse)"
  echo "  --mldm FILE          File listing per-chromosome GCTB LD matrix prefixes (--mldm)"
  echo "  --model MODE         GWAS model when --gwas-summary omitted: linear|logistic (default: $MODEL)"
  echo "  --pheno FILE         Phenotype file (used to run GWAS if --gwas-summary omitted)"
  echo "  --pheno-name NAME    Phenotype column name (for multi-phenotype files)"
  echo "  --covar FILE         Covariate file (FID IID cov1 cov2 ...)"
  echo "  --covar-name NAMES   Comma-separated covariate names"
  echo "  --mpheno N           Phenotype column number"
  echo "  --out PREFIX         Output prefix (default: prefix_qc_sbayesr or grm_prefix_sbayesr)"
  echo "  --gctb PATH          Path to gctb executable (default: gctb)"
  echo "  --gcta PATH          Alias retained for compatibility (unused; GCTB runs SBayesR)"
  echo "  --plink PATH         Path to PLINK executable (default: plink, falls back to plink2)"
  echo "  --burnin N           MCMC burn-in iterations (default: $BURNIN)"
  echo "  --chain N            MCMC chain length (default: $CHAIN)"
  echo "  --out-freq N         Output frequency (default: $OUT_FREQ)"
  echo "  --save-freq N        Accepted for compatibility"
  echo "  --pi V1,V2,V3,V4     Mixture proportions for 4 components (default: $PI)"
  echo "  --gamma G1,G2,G3,G4  Variance scaling factors (default: $GAMMA)"
  echo "  --threads N          Number of threads (default: $THREADS)"
  echo "  --min-info F         Min imputation INFO/R2 when column present (default: $MIN_INFO)"
  echo "  --allow-zero-effects Do not fail if all posterior effects are zero (tiny smoke tests only)"
  echo "  -h, --help           Show this help message"
  exit 0
}

# --- parse arguments ---
if [[ $# -lt 1 ]]; then usage; fi

GENO="$1"; shift
if [[ $# -gt 0 && "$1" != -* ]]; then
  GRM="$1"; shift
fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --gwas-summary) GWAS_SUMMARY="$2"; shift 2 ;;
    --ldm)          LDM="$2"; shift 2 ;;
    --mldm)         MLDM="$2"; shift 2 ;;
    --model)        MODEL="$2"; shift 2 ;;
    --pheno)        PHENO="$2"; shift 2 ;;
    --pheno-name)   PHENO_NAME="$2"; shift 2 ;;
    --covar)        COVAR="$2"; shift 2 ;;
    --covar-name)   COVAR_NAMES="$2"; shift 2 ;;
    --mpheno)       MPHENO="$2"; shift 2 ;;
    --out)          OUT="$2"; shift 2 ;;
    --gctb)         GCTB="$2"; shift 2 ;;
    --gcta)         shift 2 ;;
    --plink)        PLINK="$2"; shift 2 ;;
    --burnin)       BURNIN="$2"; shift 2 ;;
    --chain)        CHAIN="$2"; shift 2 ;;
    --out-freq)     OUT_FREQ="$2"; shift 2 ;;
    --save-freq)    shift 2 ;;
    --pi)           PI="$2"; shift 2 ;;
    --gamma)        GAMMA="$2"; shift 2 ;;
    --threads)      THREADS="$2"; shift 2 ;;
    --min-info)     MIN_INFO="$2"; shift 2 ;;
    --allow-zero-effects) ALLOW_ZERO_EFFECTS=true; shift ;;
    -h|--help)      usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  echo "Unexpected argument: $1" >&2; usage ;;
  esac
done

# --- validate ---
if [[ -z "$LDM" && -z "$MLDM" ]] || [[ -z "$GWAS_SUMMARY" ]]; then
  if [[ ! -f "${GENO}.bed" ]]; then echo "Error: ${GENO}.bed not found." >&2; exit 1; fi
fi
if [[ -n "$MLDM" && ! -f "$MLDM" ]]; then
  echo "Error: --mldm file not found: $MLDM" >&2; exit 1
fi
if ! command -v "$GCTB" &>/dev/null; then echo "Error: GCTB '$GCTB' not found in PATH." >&2; exit 1; fi
if ! command -v "$PLINK" &>/dev/null; then
  if [[ "$PLINK" == "plink" ]] && command -v plink2 &>/dev/null; then
    PLINK="plink2"
  else
    echo "Error: PLINK '$PLINK' not found." >&2; exit 1
  fi
fi
if [[ -z "$OUT" ]]; then
  if [[ -n "$GRM" ]]; then OUT="${GRM}_sbayesr"; else OUT="${GENO}_sbayesr"; fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

echo "============================================================="
echo "GCTB-SBayesR SNP effect estimation"
echo "  Genotypes:   $GENO"
echo "  Output:      $OUT"
echo "  Burn-in:     $BURNIN  Chain: $CHAIN  Out freq: $OUT_FREQ"
echo "  Pi:          $PI  Gamma: $GAMMA  Threads: $THREADS"
echo "  GCTB:        $("$GCTB" --version 2>/dev/null | head -n 1 || echo "$GCTB")"
log_sha256() {
  local label="$1" path="$2"
  if [[ -f "$path" ]]; then
    if command -v sha256sum >/dev/null 2>&1; then
      echo "  SHA256 ($label): $(sha256sum "$path" | awk '{print $1}')"
    elif command -v md5sum >/dev/null 2>&1; then
      echo "  MD5 ($label): $(md5sum "$path" | awk '{print $1}')"
    fi
  fi
}
if [[ -n "$GWAS_SUMMARY" ]]; then log_sha256 "gwas-summary" "$GWAS_SUMMARY"; fi
if [[ -n "$MLDM" ]]; then log_sha256 "mldm" "$MLDM"; fi
if [[ -n "$LDM" ]]; then log_sha256 "ldm.info" "${LDM}.info"; fi
echo "============================================================="

# --- Step 1: obtain GWAS summary stats if not supplied ---
if [[ -z "$GWAS_SUMMARY" ]]; then
  echo "[1/3] Running single-SNP GWAS ($MODEL) to generate summary stats for SBayesR..."
  GWAS_ARGS=("$GENO" --model "$MODEL" --out "$TMP_DIR/gwas" --plink "$PLINK")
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
  if [[ -n "$PHENO_NAME" ]]; then
    GWAS_SUMMARY="$(find "$TMP_DIR" -maxdepth 1 \( -name "gwas.${PHENO_NAME}.glm.*" -o -name "gwas.assoc.*" \) | head -n 1)"
  fi
  if [[ -z "$GWAS_SUMMARY" ]]; then
    GWAS_SUMMARY="$(find "$TMP_DIR" -maxdepth 1 \( -name 'gwas*.glm.linear' -o -name 'gwas.assoc.linear' -o -name 'gwas*.glm.logistic*' -o -name 'gwas.assoc.logistic' \) | head -n 1)"
  fi
  if [[ -z "$GWAS_SUMMARY" || ! -f "$GWAS_SUMMARY" ]]; then
    echo "Error: failed to produce GWAS summary file." >&2; exit 1
  fi
else
  if [[ ! -f "$GWAS_SUMMARY" ]]; then
    echo "Error: GWAS summary file not found: $GWAS_SUMMARY" >&2; exit 1
  fi
fi

# --- Step 2: ensure allele frequencies and COJO .ma summary file ---
FREQ_FILE=""
if [[ -f "${GENO}.afreq" ]]; then
  FREQ_FILE="${GENO}.afreq"
elif [[ -f "${GENO}.frq" ]]; then
  FREQ_FILE="${GENO}.frq"
elif [[ -f "${GENO}.bed" ]]; then
  "$PLINK" --bfile "$GENO" --freq --out "$TMP_DIR/freq" >/dev/null
  if [[ -f "$TMP_DIR/freq.afreq" ]]; then
    FREQ_FILE="$TMP_DIR/freq.afreq"
  elif [[ -f "$TMP_DIR/freq.frq" ]]; then
    FREQ_FILE="$TMP_DIR/freq.frq"
  fi
fi

BIM_PATH=""
if [[ -f "${GENO}.bim" ]]; then
  BIM_PATH="${GENO}.bim"
fi

MA_FILE="${OUT}.ma"
cat > "$TMP_DIR/make_ma.R" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
gwas_path <- args[1]; freq_path <- args[2]; bim_path <- args[3]; out_path <- args[4]
min_info <- if (length(args) >= 5L) suppressWarnings(as.numeric(args[5])) else 0.8
harm_prefix <- sub("\\.ma$", "", out_path)

read_header_meta <- function(path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  skip_n <- 0L
  hdr_line <- ""
  repeat {
    ln <- readLines(con, n = 1L, warn = FALSE)
    if (length(ln) == 0L) break
    if (grepl("^##", ln)) {
      skip_n <- skip_n + 1L
      next
    }
    hdr_line <- ln
    skip_n <- skip_n + 1L
    break
  }
  list(skip = skip_n, hdr = strsplit(sub("^#+", "", trimws(hdr_line)), "\\s+")[[1L]])
}

read_tbl <- function(path, header = TRUE) {
  is_gz <- grepl("\\.gz$", path, ignore.case = TRUE)
  meta <- if (header) read_header_meta(path) else list(skip = 0L, hdr = character(0))
  if (requireNamespace("data.table", quietly = TRUE)) {
    use_fread <- !is_gz || requireNamespace("R.utils", quietly = TRUE) || nzchar(Sys.which("gzip"))
    if (use_fread) {
      src <- if (is_gz && !requireNamespace("R.utils", quietly = TRUE)) {
        list(cmd = paste("gzip -dc", shQuote(path)))
      } else {
        list(file = path)
      }
      fread_args <- c(src, list(skip = meta$skip, header = FALSE, data.table = FALSE, na.strings = c("NA", "nan", "NaN", ".")))
      df <- tryCatch(as.data.frame(do.call(data.table::fread, fread_args)), error = function(e) NULL)
      if (!is.null(df)) {
        if (header && ncol(df) >= length(meta$hdr)) names(df)[seq_along(meta$hdr)] <- meta$hdr
        return(df)
      }
    }
  }
  con <- if (is_gz) gzfile(path, "rt") else path
  df <- read.table(con, skip = meta$skip, header = FALSE, comment.char = "", stringsAsFactors = FALSE, fill = TRUE)
  if (inherits(con, "connection")) close(con)
  if (header && ncol(df) >= length(meta$hdr)) names(df)[seq_along(meta$hdr)] <- meta$hdr
  df
}

pick_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) > 0L) return(df[[hit[1L]]])
  low_map <- setNames(names(df), tolower(names(df)))
  low_hit <- intersect(tolower(candidates), names(low_map))
  if (length(low_hit) > 0L) return(df[[low_map[[low_hit[1L]]]]])
  NULL
}

gwas <- read_tbl(gwas_path, header = TRUE)
if (ncol(gwas) >= 8L && identical(names(gwas)[1:8], c("SNP", "A1", "A2", "freq", "b", "se", "p", "N"))) {
  gwas$freq <- suppressWarnings(as.numeric(gwas$freq))
  gwas <- gwas[!is.na(gwas$SNP) & nzchar(gwas$SNP) & !duplicated(gwas[, c("SNP", "A1", "A2")]), 1:8, drop = FALSE]
  gwas <- gwas[!duplicated(gwas$SNP), , drop = FALSE]
  gwas <- gwas[!is.na(gwas$freq) & gwas$freq > 0 & gwas$freq < 1, , drop = FALSE]
  if (nrow(gwas) == 0L) stop(paste("No valid rows with allele frequency in", gwas_path))
  write.table(gwas, file = out_path, sep = " ", row.names = FALSE, col.names = TRUE, quote = FALSE)
  quit(status = 0L)
}

bim_map <- NULL
if (nzchar(bim_path) && file.exists(bim_path)) {
  bim <- read_tbl(bim_path, header = FALSE)
  names(bim)[1:6] <- c("CHR", "SNP", "CM", "POS", "BIM_A1", "BIM_A2")
  bim$BIM_A1 <- as.character(bim$BIM_A1)
  bim$BIM_A2 <- as.character(bim$BIM_A2)
  bim_map <- bim[!duplicated(bim$SNP), c("SNP", "BIM_A1", "BIM_A2"), drop = FALSE]
}

freq_df <- NULL
if (nzchar(freq_path) && file.exists(freq_path)) {
  ftbl <- read_tbl(freq_path, header = TRUE)
  if ("ALT_FREQS" %in% names(ftbl)) {
    freq_df <- data.frame(SNP = ftbl$ID, REF_A = as.character(ftbl$ALT), REF_F = as.numeric(ftbl$ALT_FREQS), stringsAsFactors = FALSE)
  } else if ("MAF" %in% names(ftbl)) {
    freq_df <- data.frame(SNP = ftbl$SNP, REF_A = as.character(ftbl$A1), REF_F = as.numeric(ftbl$MAF), stringsAsFactors = FALSE)
  }
  if (!is.null(freq_df)) freq_df <- freq_df[!duplicated(freq_df$SNP), , drop = FALSE]
}

if ("TEST" %in% names(gwas)) {
  gwas <- gwas[gwas$TEST == "ADD", , drop = FALSE]
}

info_raw <- pick_col(gwas, c("INFO", "info", "R2", "r2", "IMPUTE_INFO", "RSQ", "rsq"))
if (!is.null(info_raw) && !is.na(min_info) && min_info > 0) {
  info_v <- suppressWarnings(as.numeric(info_raw))
  keep_info <- is.na(info_v) | info_v >= min_info
  n_drop_info <- sum(!keep_info)
  if (n_drop_info > 0L) {
    cat(sprintf("[qc] Dropped %d SNP(s) with INFO/R2 < %.2f.\n", n_drop_info, min_info), file = stderr())
    gwas <- gwas[keep_info, , drop = FALSE]
  }
}

snp <- pick_col(gwas, c("rsid", "SNP", "ID", "variant_id", "MarkerName"))
a1  <- pick_col(gwas, c("effect_allele", "A1", "Allele1", "EA"))
a2  <- pick_col(gwas, c("other_allele", "A2", "OMITTED", "Allele2", "OA", "NEA"))

if (is.null(snp) || is.null(a1)) {
  stop(paste("Could not identify SNP / effect-allele columns in", gwas_path))
}
a1 <- as.character(a1)
if (!is.null(a2)) {
  a2 <- as.character(a2)
  if (!any(toupper(a1) == toupper(a2) & a1 != a2, na.rm = TRUE)) {
    a1 <- toupper(a1)
    a2 <- toupper(a2)
    if (!is.null(bim_map)) {
      bim_map$BIM_A1 <- toupper(bim_map$BIM_A1)
      bim_map$BIM_A2 <- toupper(bim_map$BIM_A2)
    }
    if (!is.null(freq_df)) freq_df$REF_A <- toupper(freq_df$REF_A)
  }
}

if (is.null(a2) && !is.null(bim_map)) {
  m <- merge(data.frame(SNP = snp, A1 = a1, ord = seq_along(snp)), bim_map, by = "SNP", all.x = TRUE)
  m <- m[order(m$ord), ]
  a2 <- ifelse(m$BIM_A1 == m$A1, m$BIM_A2, m$BIM_A1)
}
if (is.null(a2)) stop(paste("Could not determine other allele (A2) for", gwas_path))

b_raw  <- pick_col(gwas, c("beta", "BETA", "Effect", "b"))
or_raw <- pick_col(gwas, c("OR", "odds_ratio"))
b <- if (!is.null(b_raw)) suppressWarnings(as.numeric(b_raw)) else log(suppressWarnings(as.numeric(or_raw)))

se_raw <- pick_col(gwas, c("standard_error", "SE", "LOG(OR)_SE", "StdErr", "se"))
if (!is.null(se_raw)) {
  se <- suppressWarnings(as.numeric(se_raw))
} else {
  stat_raw <- pick_col(gwas, c("STAT", "T_STAT", "Z_STAT", "Z"))
  stat_v <- if (!is.null(stat_raw)) suppressWarnings(as.numeric(stat_raw)) else rep(NA_real_, length(b))
  se <- ifelse(!is.na(stat_v) & stat_v != 0 & !is.na(b) & b != 0, abs(b / stat_v), NA_real_)
}

p_raw <- pick_col(gwas, c("p_value", "P", "P-value", "p"))
p <- suppressWarnings(as.numeric(p_raw))

n_raw <- pick_col(gwas, c("neff", "N", "N_eff", "total_n", "OBS_CT", "NMISS", "n"))
if (!is.null(n_raw)) {
  n <- suppressWarnings(as.numeric(n_raw))
} else {
  nc <- pick_col(gwas, c("n_case", "n_cases", "N_CASES"))
  nu <- pick_col(gwas, c("n_control", "n_controls", "N_CONTROLS"))
  if (!is.null(nc) && !is.null(nu)) {
    nc <- suppressWarnings(as.numeric(nc)); nu <- suppressWarnings(as.numeric(nu))
    n <- 4.0 / (1.0 / nc + 1.0 / nu)
  } else {
    stop(paste("Could not identify sample size (N / neff) column in", gwas_path))
  }
}

af_raw <- pick_col(gwas, c("effect_allele_frequency", "A1_FREQ", "Freq1", "freq", "EAF", "AF"))
af <- if (!is.null(af_raw)) suppressWarnings(as.numeric(af_raw)) else rep(NA_real_, length(snp))

if (any(is.na(af)) && !is.null(freq_df)) {
  fm <- merge(data.frame(SNP = snp, A1 = a1, ord = seq_along(snp)), freq_df, by = "SNP", all.x = TRUE)
  fm <- fm[order(fm$ord), ]
  calc_af <- ifelse(fm$A1 == fm$REF_A, fm$REF_F, 1.0 - fm$REF_F)
  af[is.na(af)] <- calc_af[is.na(af)]
}
n_total_snps <- length(snp)
n_miss_af <- sum(is.na(af) | af <= 0 | af >= 1)
if (n_miss_af > 0L) {
  pct_miss_af <- 100.0 * n_miss_af / max(1L, n_total_snps)
  cat(sprintf("Warning: dropping %d / %d SNP(s) (%.2f%%) with missing/out-of-range allele frequency (never defaulting to 0.5).\n",
              n_miss_af, n_total_snps, pct_miss_af), file = stderr())
  if (pct_miss_af > 5.0 && is.null(freq_df)) {
    stop(sprintf("%.2f%% of SNPs lack allele frequencies and no reference .afreq/.frq was available.", pct_miss_af))
  }
}

# Harmonize alleles against .bim if available (strand-flip non-palindromic, drop mismatches & ambiguous palindromics)
drop_harm <- rep(FALSE, length(snp))
if (!is.null(bim_map)) {
  b_idx <- match(snp, bim_map$SNP)
  has_b <- !is.na(b_idx)
  if (any(has_b)) {
    case_distinct <- any(toupper(a1[has_b]) == toupper(a2[has_b]) & a1[has_b] != a2[has_b], na.rm = TRUE)
    u1 <- if (case_distinct) a1[has_b] else toupper(a1[has_b])
    u2 <- if (case_distinct) a2[has_b] else toupper(a2[has_b])
    b1 <- if (case_distinct) bim_map$BIM_A1[b_idx[has_b]] else toupper(bim_map$BIM_A1[b_idx[has_b]])
    b2 <- if (case_distinct) bim_map$BIM_A2[b_idx[has_b]] else toupper(bim_map$BIM_A2[b_idx[has_b]])
    is_pal <- (toupper(u1) == "A" & toupper(u2) == "T") | (toupper(u1) == "T" & toupper(u2) == "A") |
              (toupper(u1) == "C" & toupper(u2) == "G") | (toupper(u1) == "G" & toupper(u2) == "C")
    exact_m <- (u1 == b1 & u2 == b2)
    swap_m  <- (u1 == b2 & u2 == b1)
    comp <- function(x) chartr("ACGT", "TGCA", x)
    strand_m <- !case_distinct & !is_pal & !exact_m & !swap_m & ((comp(u1) == b1 & comp(u2) == b2) | (comp(u1) == b2 & comp(u2) == b1))
    mismatch_m <- !exact_m & !swap_m & !strand_m
    ambig_pal <- is_pal & !is.na(af[has_b]) & af[has_b] >= 0.42 & af[has_b] <= 0.58

    nt <- sum(has_b)
    cat(sprintf("[diagnostics] Allele match vs .bim (n=%d): exact=%.1f%%, swapped=%.1f%%, strand-flipped=%.1f%%, mismatch=%.1f%%, palindromic(A/T,C/G)=%.1f%%\n",
                nt, 100*sum(exact_m)/nt, 100*sum(swap_m)/nt, 100*sum(strand_m)/nt, 100*sum(mismatch_m)/nt, 100*sum(is_pal)/nt))
    harm_tbl <- data.frame(
      Category = c("Exact", "Swapped", "Strand-flipped", "Mismatch", "Palindromic"),
      Count = c(sum(exact_m), sum(swap_m), sum(strand_m), sum(mismatch_m), sum(is_pal)),
      Percent = c(100*sum(exact_m)/nt, 100*sum(swap_m)/nt, 100*sum(strand_m)/nt, 100*sum(mismatch_m)/nt, 100*sum(is_pal)/nt),
      stringsAsFactors = FALSE
    )
    write.table(harm_tbl, file = paste0(harm_prefix, ".harm_stats.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

    # Action 1: complement non-palindromic strand-flipped SNPs onto .bim strand (b and af stay for A1)
    if (any(strand_m)) {
      flip_pos <- which(has_b)[strand_m]
      a1[flip_pos] <- comp(toupper(a1[flip_pos]))
      a2[flip_pos] <- comp(toupper(a2[flip_pos]))
      cat(sprintf("[harmonize] Complemented %d non-palindromic strand-flipped SNP(s) to match .bim.\n", length(flip_pos)))
    }
    # Action 2: drop allele-mismatched SNPs and ambiguous palindromic SNPs (0.42 <= AF <= 0.58)
    if (any(mismatch_m)) {
      drop_harm[which(has_b)[mismatch_m]] <- TRUE
      cat(sprintf("[harmonize] Dropping %d allele-mismatched SNP(s) vs .bim.\n", sum(mismatch_m)), file = stderr())
    }
    if (any(ambig_pal)) {
      drop_harm[which(has_b)[ambig_pal]] <- TRUE
      cat(sprintf("[harmonize] Dropping %d ambiguous palindromic SNP(s) (A/T or C/G with 0.42 <= AF <= 0.58).\n", sum(ambig_pal)), file = stderr())
    }
  }
}

# Check AF correlation against reference panel if available (allele-matched, non-palindromic)
if (!is.null(freq_df)) {
  chk <- merge(data.frame(SNP = snp[!drop_harm], A1 = a1[!drop_harm], A2 = a2[!drop_harm], AF = af[!drop_harm], stringsAsFactors = FALSE), freq_df, by = "SNP")
  chk <- chk[!is.na(chk$AF) & !is.na(chk$REF_F), , drop = FALSE]
  is_pal_af <- (toupper(chk$A1) == "A" & toupper(chk$A2) == "T") | (toupper(chk$A1) == "T" & toupper(chk$A2) == "A") |
               (toupper(chk$A1) == "C" & toupper(chk$A2) == "G") | (toupper(chk$A1) == "G" & toupper(chk$A2) == "C")
  chk_np <- chk[!is_pal_af, , drop = FALSE]
  if (nrow(chk_np) >= 50L) {
    exp_af <- ifelse(chk_np$A1 == chk_np$REF_A, chk_np$REF_F, 1.0 - chk_np$REF_F)
    af_cor <- suppressWarnings(cor(chk_np$AF, exp_af))
    af_out <- data.frame(SNP = chk_np$SNP, Summary_AF = chk_np$AF, Ref_AF = exp_af, stringsAsFactors = FALSE)
    if (nrow(af_out) > 20000L) {
      set.seed(42)
      af_out <- af_out[sample(nrow(af_out), 20000L), , drop = FALSE]
    }
    write.table(af_out, file = paste0(harm_prefix, ".af_concordance.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    if (!is.na(af_cor)) {
      cat(sprintf("[diagnostics] Non-palindromic allele-matched AF correlation (n=%d): r = %.4f\n", nrow(chk_np), af_cor))
      if (af_cor < 0.90) {
        cat(sprintf("  WARNING: low AF correlation (r = %.4f < 0.90); check allele harmonisation or ancestry match.\n", af_cor), file = stderr())
      }
    }
  }
}

# Explicit deduplication policy: rank by highest N, then lowest SE
valid_pre <- !drop_harm & !is.na(snp) & nzchar(snp) &
  !is.na(a1) & nzchar(a1) & !is.na(a2) & nzchar(a2) & (a1 != a2) &
  !is.na(af) & is.finite(af) & af > 0 & af < 1 &
  !is.na(b) & is.finite(b) &
  !is.na(se) & is.finite(se) & se > 0 &
  !is.na(p) & is.finite(p) & p >= 0 & p <= 1 &
  !is.na(n) & is.finite(n) & n > 0 & n <= 1e8

if (sum(valid_pre) == 0L) stop(paste("No valid SNP summary rows extracted from", gwas_path))

cand_df <- data.frame(
  SNP = snp[valid_pre], A1 = a1[valid_pre], A2 = a2[valid_pre],
  af = af[valid_pre], b = b[valid_pre], se = se[valid_pre], p = p[valid_pre], n = n[valid_pre],
  stringsAsFactors = FALSE
)
if (anyDuplicated(cand_df$SNP) > 0L) {
  n_before_dedup <- nrow(cand_df)
  ord <- order(-cand_df$n, cand_df$se)
  cand_df <- cand_df[ord, , drop = FALSE]
  cand_df <- cand_df[!duplicated(cand_df[, c("SNP", "A1", "A2")]), , drop = FALSE]
  cand_df <- cand_df[!duplicated(cand_df$SNP), , drop = FALSE]
  cat(sprintf("Note: deduplicated %d duplicate/multiallelic row(s) keeping highest N, then lowest SE.\n",
              n_before_dedup - nrow(cand_df)), file = stderr())
}

out_df <- data.frame(
  SNP = cand_df$SNP,
  A1 = cand_df$A1,
  A2 = cand_df$A2,
  freq = sprintf("%.6f", cand_df$af),
  b = cand_df$b,
  se = cand_df$se,
  p = cand_df$p,
  N = as.integer(round(cand_df$n)),
  stringsAsFactors = FALSE
)
write.table(out_df, file = out_path, sep = " ", row.names = FALSE, col.names = TRUE, quote = FALSE)
RS
Rscript "$TMP_DIR/make_ma.R" "$GWAS_SUMMARY" "$FREQ_FILE" "$BIM_PATH" "$MA_FILE" "$MIN_INFO"

# --- Step 3: build shrunk LD matrix if neither --ldm nor --mldm provided ---
if [[ -z "$LDM" && -z "$MLDM" ]]; then
  echo "[2/3] Building shrunk LD matrix with GCTB..."
  LDM_PREFIX="${OUT}_ldm"
  "$GCTB" --bfile "$GENO" --make-shrunk-ldm --thread "$THREADS" --out "$LDM_PREFIX"
  LDM="${LDM_PREFIX}.ldm.shrunk"
fi

# --- Diagnostics: GWAS signal, lambda-GC, SNP overlap (before blaming SBayesR) ---
echo "[diagnostics] GWAS summary: $MA_FILE"
awk 'NR>1 && $6>0 {z=$5/$6; print z*z}' "$MA_FILE" | sort -g > "$TMP_DIR/chi2.txt"
N_MA=$(wc -l < "$TMP_DIR/chi2.txt")
if [[ "$N_MA" -gt 0 ]]; then
  MED_CHI2=$(awk -v n="$N_MA" 'NR==int((n+1)/2){print $1}' "$TMP_DIR/chi2.txt")
  LAMBDA=$(awk -v m="$MED_CHI2" 'BEGIN{printf "%.3f", m/0.4549364}')
  N_SIG=$(awk 'NR>1 && $7<1e-5{c++} END{print c+0}' "$MA_FILE")
  N_GWS=$(awk 'NR>1 && $7<5e-8{c++} END{print c+0}' "$MA_FILE")
  echo "  SNPs in summary: $N_MA | p<1e-5: $N_SIG | p<5e-8: $N_GWS | lambda-GC: $LAMBDA"
  if [[ "$N_SIG" -eq 0 ]]; then
    echo "  WARNING: no SNP with p<1e-5; SBayesR shrinking all effects to zero would be statistical, not technical." >&2
  fi
  awk -v l="$LAMBDA" 'BEGIN{if (l>1.10) print "  WARNING: lambda-GC > 1.10 suggests uncontrolled structure/relatedness." > "/dev/stderr"}'
fi
if [[ -f "${GENO}.bim" ]]; then
  awk 'NR>1{print $1}' "$MA_FILE" | sort -u > "$TMP_DIR/ma_snps.txt"
  awk '{print $2}' "${GENO}.bim" | sort -u > "$TMP_DIR/bim_snps.txt"
  N_OVERLAP=$(comm -12 "$TMP_DIR/ma_snps.txt" "$TMP_DIR/bim_snps.txt" | wc -l)
  N_BIM=$(wc -l < "$TMP_DIR/bim_snps.txt")
  echo "  SNP overlap summary vs genotypes/LD reference: $N_OVERLAP / $N_BIM bim SNPs"
  if [[ "$N_OVERLAP" -eq 0 ]]; then
    echo "ERROR: zero SNP overlap between GWAS summary and ${GENO}.bim (ID/allele mismatch)." >&2; exit 1
  fi
  awk -v o="$N_OVERLAP" -v n="$N_BIM" 'BEGIN{if (n>0 && o/n<0.90) printf "  WARNING: only %.1f%% of bim SNPs overlap the summary stats.\n", 100*o/n > "/dev/stderr"}'
fi

echo "[3/3] Fitting SBayesR model with GCTB..."
GCTB_LDM_ARGS=()
if [[ -n "$MLDM" ]]; then
  GCTB_LDM_ARGS=(--mldm "$MLDM")
else
  GCTB_LDM_ARGS=(--ldm "$LDM")
fi
"$GCTB" --sbayes R \
  "${GCTB_LDM_ARGS[@]}" \
  --gwas-summary "$MA_FILE" \
  --pi "$PI" \
  --gamma "$GAMMA" \
  --chain-length "$CHAIN" \
  --burn-in "$BURNIN" \
  --out-freq "$OUT_FREQ" \
  --thread "$THREADS" \
  --out "$OUT"

# --- Failure checks: an all-zero result must not pass silently ---
if [[ ! -s "${OUT}.snpRes" ]]; then
  echo "ERROR: SBayesR produced no ${OUT}.snpRes" >&2; exit 1
fi
read -r N_SNPRES N_NONZERO N_PIP05 <<<"$(awk '
  NR==1 { for (i=1;i<=NF;i++) { if ($i=="A1Effect") e=i; if ($i=="PIP") p=i } if (!e) e=8; if (!p) p=10; next }
  { n++; if ($e != 0) nz++; if ($p > 0.5) pip++ }
  END { printf "%d %d %d", n+0, nz+0, pip+0 }' "${OUT}.snpRes")"
echo "[diagnostics] SBayesR SNPs: $N_SNPRES | non-zero posterior effects: $N_NONZERO | PIP>0.5: $N_PIP05"
if [[ -f "${OUT}.log" ]]; then
  FLIPPED=$(grep -oiE '[0-9]+ SNPs? (were |was )?flipped|flipped[^0-9]*[0-9]+' "${OUT}.log" | grep -oE '[0-9]+' | head -n 1 || true)
  if [[ -n "${FLIPPED:-}" ]]; then
    echo "[diagnostics] Allele-flipped SNPs reported by GCTB: $FLIPPED"
    awk -v f="$FLIPPED" -v n="$N_SNPRES" 'BEGIN{if (n>0 && f/n>0.10) printf "  WARNING: %.1f%% of SNPs flipped; check allele harmonisation/frequencies.\n", 100*f/n > "/dev/stderr"}'
  fi
fi
if [[ "$N_NONZERO" -eq 0 ]]; then
  echo "ERROR: SBayesR shrank every SNP effect to zero. Check GWAS signal (p<1e-5 count above), lambda-GC, SNP/allele overlap, LD matrix, MCMC length (burn-in >=10000, chain >=20000 recommended) and variant density before trusting any PRS from this run." >&2
  if [[ "$ALLOW_ZERO_EFFECTS" != true ]]; then exit 1; fi
  echo "WARNING: continuing only because --allow-zero-effects was given (smoke test)." >&2
fi

echo ""
echo "============================================================="
echo "SBayesR complete. Posterior effects: ${OUT}.snpRes"
echo "============================================================="
