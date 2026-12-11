#!/usr/bin/env bash
# =============================================================================
# 07_prs_from_sbayesr.sh — Polygenic risk score calculation from SBayesR effects
#
# Uses PLINK --score with GCTB SBayesR posterior SNP effect estimates (.snpRes)
# to calculate individual-level polygenic risk scores. Optionally performs LD
# clumping with PLINK before scoring and evaluates PRS R^2 if --pheno is given.
#
# Usage:
#   bash scripts/07_prs_from_sbayesr.sh <prefix_qc> <sbayesr_prefix> \
#       [--out <prefix>] [--plink plink] [--pheno <file>] [--mpheno N] \
#       [--clump] [--clump-p1 1] [--clump-r2 0.1] [--clump-kb 250] \
#       [--threads N]
#
# Output: <out>.sscore (PLINK 2) or <out>.profile (PLINK 1.9)
# =============================================================================
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"

# --- defaults ---
GENO=""
SBAYESR=""
OUT=""
PLINK="plink"
PHENO=""
MPHENO=1
PHENO_NAME=""
COVAR=""
COVAR_NAMES=""
PREVALENCE="0.05"
CLUMP=false
CLUMP_P1=1
CLUMP_R2=0.1
CLUMP_KB=250
THREADS=1
REALIZED_H2=""
DISCOVERY_FAM=""

usage() {
  echo "Usage: $0 <prefix_qc> <sbayesr_prefix> [options]"
  echo ""
  echo "Required:"
  echo "  prefix_qc       PLINK binary file prefix (bed/bim/fam) for target samples"
  echo "  sbayesr_prefix  SBayesR output prefix (.snpRes file from 06_gcta_sbayesr.sh)"
  echo ""
  echo "Options:"
  echo "  --out PREFIX        Output prefix (default: sbayesr_prefix + _prs)"
  echo "  --plink PATH        Path to PLINK executable (default: plink, falls back to plink2)"
  echo "  --gcta PATH         Alias retained for compatibility (unused; PLINK --score runs PRS)"
  echo "  --pheno FILE        Optional phenotype file to compute PRS variance explained (R^2)"
  echo "  --pheno-name NAME   Phenotype column name (for multi-phenotype evaluation)"
  echo "  --mpheno N          Phenotype column index (1-based after FID IID, default: $MPHENO)"
  echo "  --covar FILE        Optional covariate file for incremental R^2 (Delta R^2)"
  echo "  --covar-name NAMES  Comma-separated covariate names to adjust for"
  echo "  --prevalence K      Population prevalence for binary liability R^2 (default: $PREVALENCE)"
  echo "  --realized-h2 F     Realized SNP h2 from simulation log; warns if PRS R^2 exceeds it + 0.05"
  echo "  --discovery-fam F   Discovery .fam file; fails if any FID/IID overlaps the target cohort"
  echo "  --clump             Perform LD clumping before scoring"
  echo "  --clump-p1 F        Clumping p-value threshold 1 (default: $CLUMP_P1)"
  echo "  --clump-r2 F        Clumping LD r^2 threshold (default: $CLUMP_R2)"
  echo "  --clump-kb F        Clumping window size in kb (default: $CLUMP_KB)"
  echo "  --threads N         Number of threads (default: $THREADS)"
  echo "  -h, --help          Show this help message"
  exit 0
}

# --- parse arguments ---
if [[ $# -lt 2 ]]; then usage; fi

GENO="$1"; shift
SBAYESR="$1"; shift

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out)         OUT="$2"; shift 2 ;;
    --gcta)        shift 2 ;;
    --plink)       PLINK="$2"; shift 2 ;;
    --pheno)       PHENO="$2"; shift 2 ;;
    --pheno-name)  PHENO_NAME="$2"; shift 2 ;;
    --mpheno)      MPHENO="$2"; shift 2 ;;
    --covar)       COVAR="$2"; shift 2 ;;
    --covar-name)  COVAR_NAMES="$2"; shift 2 ;;
    --prevalence)  PREVALENCE="$2"; shift 2 ;;
    --realized-h2) REALIZED_H2="$2"; shift 2 ;;
    --discovery-fam) DISCOVERY_FAM="$2"; shift 2 ;;
    --clump)       CLUMP=true; shift ;;
    --clump-p1)    CLUMP_P1="$2"; shift 2 ;;
    --clump-r2)    CLUMP_R2="$2"; shift 2 ;;
    --clump-kb)    CLUMP_KB="$2"; shift 2 ;;
    --threads)     THREADS="$2"; shift 2 ;;
    -h|--help)     usage ;;
    -*) echo "Unknown option: $1" >&2; usage ;;
    *)  echo "Unexpected argument: $1" >&2; usage ;;
  esac
done

# --- validate ---
if [[ ! -f "${GENO}.bed" ]]; then echo "Error: ${GENO}.bed not found." >&2; exit 1; fi
if [[ ! -f "${SBAYESR}.snpRes" ]]; then echo "Error: ${SBAYESR}.snpRes not found." >&2; exit 1; fi
if ! command -v "$PLINK" >/dev/null 2>&1; then
  if [[ "$PLINK" == "plink" ]] && command -v plink2 >/dev/null 2>&1; then
    PLINK="plink2"
  else
    echo "Error: PLINK '$PLINK' not found." >&2; exit 1
  fi
fi

IS_PLINK2=false
if "$PLINK" --version 2>/dev/null | grep -qi "PLINK v2"; then
  IS_PLINK2=true
fi

if [[ -z "$OUT" ]]; then OUT="${SBAYESR}_prs"; fi

# --- Discovery/target independence check (no shared FID/IID) ---
if [[ -n "$DISCOVERY_FAM" ]]; then
  if [[ ! -f "$DISCOVERY_FAM" ]]; then echo "Error: discovery .fam not found: $DISCOVERY_FAM" >&2; exit 1; fi
  if [[ ! -f "${GENO}.fam" ]]; then echo "Error: target .fam not found: ${GENO}.fam" >&2; exit 1; fi
  N_OVERLAP="$(awk 'NR==FNR {a[$1" "$2]=1; next} ($1" "$2) in a {c++} END {print c+0}' "$DISCOVERY_FAM" "${GENO}.fam")"
  echo "Discovery/target FID-IID overlap: $N_OVERLAP"
  if [[ "$N_OVERLAP" -gt 0 ]]; then
    echo "ERROR: target cohort shares $N_OVERLAP sample(s) with discovery; PRS evaluation would not be out-of-sample." >&2
    exit 1
  fi
fi

echo "============================================================="
echo "PRS from SBayesR effects"
echo "  Target genotypes: $GENO"
echo "  SBayesR effects:  $SBAYESR.snpRes"
echo "  Output:           $OUT"
echo "  PLINK:            $PLINK (PLINK2=$IS_PLINK2)"
echo "  PLINK version:    $("$PLINK" --version 2>/dev/null | head -n 1 || echo unknown)"
echo "  R version:        $(Rscript --version 2>&1 | head -n 1 || echo unknown)"
echo "  LD clumping:      $CLUMP"
if [[ "$CLUMP" == true ]]; then
  echo "  Clump p1: $CLUMP_P1  r2: $CLUMP_R2  kb: $CLUMP_KB"
fi
echo "============================================================="

# --- Optional: LD clumping prioritized by SBayesR PIP (1 - PIP pseudo-p) ---
CLUMPED_SNPLIST=""
if [[ "$CLUMP" == true ]]; then
  echo "[1/3] Preparing pseudo p-values (1 - PIP) from SBayesR output for clumping..."
  awk '
    NR == 1 {
      ni = 2; pi = (NF >= 10 ? 10 : NF)
      for (i = 1; i <= NF; i++) {
        if ($i == "Name") ni = i
        if ($i == "PIP")  pi = i
      }
      print "SNP\tP"
      next
    }
    NF >= 5 {
      pip = $pi + 0.0
      p = 1.0 - pip
      if (p < 1e-12) p = 1e-12
      if (p > 1.0) p = 1.0
      printf "%s\t%.6e\n", $ni, p
    }
  ' "$SBAYESR.snpRes" > "${OUT}.clump_in"

  echo "[2/3] LD clumping with PLINK (p1=$CLUMP_P1 r2=$CLUMP_R2 kb=$CLUMP_KB)..."
  "$PLINK" --bfile "$GENO" --clump "${OUT}.clump_in" \
    --clump-p1 "$CLUMP_P1" --clump-r2 "$CLUMP_R2" --clump-kb "$CLUMP_KB" \
    --threads "$THREADS" --out "${OUT}.clump"

  if [[ -f "${OUT}.clump.clumps" ]]; then
    awk 'NR>1 && NF>=3 {print $3}' "${OUT}.clump.clumps" > "${OUT}.clump.snplist"
    CLUMPED_SNPLIST="${OUT}.clump.snplist"
  elif [[ -f "${OUT}.clump.clumped" ]]; then
    awk 'NR>1 && NF>=3 {print $3}' "${OUT}.clump.clumped" > "${OUT}.clump.snplist"
    CLUMPED_SNPLIST="${OUT}.clump.snplist"
  fi
fi

# --- Score with PLINK --score (snpRes columns: 2=Name, 5=A1, 8=A1Effect) ---
echo "[3/3] Calculating PRS with PLINK --score..."
if [[ "$IS_PLINK2" == true ]]; then
  SCORE_ARGS=(--bfile "$GENO" --score "${SBAYESR}.snpRes" 2 5 8 header cols=+scoresums --threads "$THREADS" --out "$OUT")
  PRS_FILE="${OUT}.sscore"
else
  SCORE_ARGS=(--bfile "$GENO" --score "${SBAYESR}.snpRes" 2 5 8 header sum --threads "$THREADS" --out "$OUT")
  PRS_FILE="${OUT}.profile"
fi

if [[ -n "$CLUMPED_SNPLIST" && -s "$CLUMPED_SNPLIST" ]]; then
  SCORE_ARGS+=(--extract "$CLUMPED_SNPLIST")
fi

"$PLINK" "${SCORE_ARGS[@]}"

if [[ -n "$PHENO" && -f "$PHENO" && -f "$PRS_FILE" ]]; then
  TMP_EVAL="$(mktemp)"
  trap 'rm -f "$TMP_EVAL"' EXIT
  cat > "$TMP_EVAL" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
prs_path <- args[1]; pheno_path <- args[2]; mpheno <- as.integer(args[3])
pname <- args[4]; prev_k <- as.numeric(args[5])
realized_h2 <- suppressWarnings(as.numeric(args[6]))
covar_path <- if (length(args) >= 7L) args[7] else ""
covar_names_arg <- if (length(args) >= 8L) args[8] else ""

check_r2_vs_h2 <- function(r2, label) {
  if (length(realized_h2) == 1L && !is.na(realized_h2) && r2 > realized_h2 + 0.05) {
    cat(sprintf("  WARNING: %s R^2 = %.4f exceeds realized h2 = %.4f by more than 0.05; check for discovery/target leakage or relatedness.\n", label, r2, realized_h2), file = stderr())
  }
}

read_fid_iid_table <- function(path, skip_header = TRUE) {
  first <- strsplit(trimws(readLines(path, n = 1L, warn = FALSE)), "\\s+")[[1L]]
  n_col <- length(first)
  cc <- if (n_col >= 2L) c("character", "character", rep(NA_character_, n_col - 2L)) else "character"
  read.table(path, skip = if (skip_header) 1L else 0L, header = FALSE, comment.char = "",
             colClasses = cc, stringsAsFactors = FALSE, fill = TRUE)
}

hdr_prs <- strsplit(sub("^#+", "", trimws(readLines(prs_path, n = 1L, warn = FALSE))), "\\s+")[[1L]]
prs_df <- read_fid_iid_table(prs_path, skip_header = TRUE)
names(prs_df)[seq_along(hdr_prs)] <- hdr_prs
score_col <- intersect(c("SCORE1_SUM", "SCORESUM", "SCORE1_AVG", "SCORE"), names(prs_df))[1L]
if (is.na(score_col)) quit(status = 0L)
prs_df <- prs_df[, c("FID", "IID", score_col)]
names(prs_df)[3L] <- "PRS_SCORE"

ph_lines <- readLines(pheno_path, n = 2L, warn = FALSE)
ph_lines <- ph_lines[nzchar(trimws(ph_lines))]
if (length(ph_lines) == 0L) quit(status = 0L)

first <- strsplit(trimws(ph_lines[1L]), "\\s+")[[1L]]
has_hdr <- toupper(sub("^#+", "", first[1L])) == "FID"
col_idx <- 2L + mpheno
if (has_hdr) {
  if (nzchar(pname)) {
    pcols <- first[-c(1L, 2L)]
    m_idx <- match(pname, pcols)
    if (is.na(m_idx)) stop(sprintf("Phenotype '%s' not found in %s", pname, pheno_path))
    col_idx <- 2L + m_idx
  }
  ph_df <- read_fid_iid_table(pheno_path, skip_header = TRUE)
} else {
  ph_df <- read_fid_iid_table(pheno_path, skip_header = FALSE)
}

if (ncol(ph_df) < col_idx) quit(status = 0L)
ph_sub <- data.frame(
  FID = as.character(ph_df[[1L]]),
  IID = as.character(ph_df[[2L]]),
  Y = suppressWarnings(as.numeric(ph_df[[col_idx]])),
  stringsAsFactors = FALSE
)
ph_sub <- ph_sub[!is.na(ph_sub$Y) & ph_sub$Y != -9, , drop = FALSE]
merged <- merge(prs_df, ph_sub, by = c("FID", "IID"))
if (nrow(merged) >= 3L && sd(merged$PRS_SCORE) > 0 && sd(merged$Y) > 0) {
  uniq_y <- sort(unique(merged$Y))
  is_bin <- length(uniq_y) == 2L && (identical(uniq_y, c(0, 1)) || identical(uniq_y, c(1, 2)))
  if (is_bin) {
    y_bin <- if (identical(uniq_y, c(1, 2))) merged$Y - 1 else merged$Y
    r <- cor(merged$PRS_SCORE, y_bin)
    r2_obs <- r * r
    n1 <- sum(y_bin == 1)
    n0 <- sum(y_bin == 0)
    P <- n1 / (n1 + n0)
    # AUC via Mann-Whitney U statistic (do not flip <0.5; <0.5 flags inverse/flipped alleles)
    rk <- rank(merged$PRS_SCORE)
    auc <- (sum(rk[y_bin == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    if (auc < 0.5) {
      cat(sprintf("  WARNING: AUC = %.4f < 0.50; check for allele flip between discovery and target.\n", auc), file = stderr())
    }
    # Liability-scale R^2 (Lee et al., 2012)
    t_thr <- -qnorm(prev_k)
    z_h <- dnorm(t_thr)
    i1 <- z_h / prev_k
    theta <- i1 * (P - prev_k) / (1 - prev_k) * (i1 * (P - prev_k) / (1 - prev_k) - t_thr)
    cv <- (prev_k * (1 - prev_k) / (z_h * z_h)) * (prev_k * (1 - prev_k) / (P * (1 - P)))
    r2_liab <- r2_obs * cv / (1 + r2_obs * theta * cv)
    cat(sprintf("  PRS evaluation, marginal/unadjusted (n=%d, cases=%d, ctrls=%d, K=%.3f): AUC = %.4f, R^2_obs = %.4f, R^2_liab = %.4f\n",
                nrow(merged), n1, n0, prev_k, auc, r2_obs, r2_liab))
    # Calibration (logistic intercept & slope on standardized PRS), Brier score, and decile calibration plot
    prs_z <- as.numeric(scale(merged$PRS_SCORE))
    cal_fit <- suppressWarnings(glm(y_bin ~ prs_z, family = binomial()))
    cal_coef <- coef(cal_fit)
    p_hat <- as.numeric(fitted(cal_fit))
    brier <- mean((p_hat - y_bin)^2)
    citl <- mean(y_bin) - mean(p_hat)
    dec_or_str <- "NA"
    if (nrow(merged) >= 50L && length(unique(prs_z)) >= 10L) {
      q_breaks <- unique(quantile(prs_z, probs = seq(0, 1, by = 0.1), na.rm = TRUE))
      if (length(q_breaks) >= 11L) {
        dec <- cut(prs_z, breaks = q_breaks, include.lowest = TRUE, labels = FALSE)
        d1_case <- sum(y_bin[dec == 1L] == 1); d1_ctrl <- sum(y_bin[dec == 1L] == 0)
        d10_case <- sum(y_bin[dec == 10L] == 1); d10_ctrl <- sum(y_bin[dec == 10L] == 0)
        if (d1_case > 0 && d1_ctrl > 0 && d10_case > 0 && d10_ctrl > 0) {
          dec_or_str <- sprintf("%.2f", (d10_case / d10_ctrl) / (d1_case / d1_ctrl))
        }
        obs_d <- tapply(y_bin, dec, mean)
        pred_d <- tapply(p_hat, dec, mean)
        n_d <- tapply(y_bin, dec, length)
        se_d <- sqrt(pmax(obs_d * (1 - obs_d), 1e-6) / n_d)
        cal_pdf <- paste0(sub("\\.(sscore|profile)$", "", prs_path), "_calibration.pdf")
        pdf(cal_pdf, width = 6, height = 5)
        lim <- range(c(0, obs_d + 1.96 * se_d, pred_d), na.rm = TRUE)
        plot(pred_d, obs_d, xlim = lim, ylim = lim, pch = 19, col = "#1f77b4",
             xlab = "Predicted Risk (Decile Mean)", ylab = "Observed Case Proportion",
             main = "PRS Calibration by Risk Decile")
        arrows(pred_d, pmax(0, obs_d - 1.96 * se_d), pred_d, pmin(1, obs_d + 1.96 * se_d),
               length = 0.04, angle = 90, code = 3, col = "#1f77b4")
        abline(0, 1, lty = 2, col = "gray40")
        dev.off()
      }
    }
    cat(sprintf("  PRS calibration (standardized PRS): CITL = %.4f, intercept = %.4f, log-OR slope = %.4f, Brier = %.4f, top-vs-bottom decile OR = %s\n",
                citl, cal_coef[1L], cal_coef[2L], brier, dec_or_str))
    check_r2_vs_h2(r2_liab, "liability-scale marginal")
  } else {
    r <- cor(merged$PRS_SCORE, merged$Y)
    cat(sprintf("  PRS evaluation, marginal/unadjusted (n=%d): Pearson r = %.4f, R^2 = %.4f\n", nrow(merged), r, r * r))
    check_r2_vs_h2(r * r, "marginal")
  }

  # Optional covariate-adjusted incremental R^2 (Delta R^2 = R^2_full - R^2_null)
  if (nzchar(covar_path) && file.exists(covar_path)) {
    cov_first <- strsplit(trimws(readLines(covar_path, n = 1L, warn = FALSE)), "\\s+")[[1L]]
    cov_has_hdr <- toupper(sub("^#+", "", cov_first[1L])) == "FID"
    cov_df <- read_fid_iid_table(covar_path, skip_header = cov_has_hdr)
    if (cov_has_hdr && ncol(cov_df) >= length(cov_first)) {
      names(cov_df)[seq_along(cov_first)] <- cov_first
      names(cov_df)[1:2] <- c("FID", "IID")
    } else if (ncol(cov_df) >= 3L) {
      names(cov_df)[1:2] <- c("FID", "IID")
      names(cov_df)[3:ncol(cov_df)] <- paste0("C", seq_len(ncol(cov_df) - 2L))
    }
    cov_cols <- setdiff(names(cov_df), c("FID", "IID"))
    if (nzchar(covar_names_arg)) {
      want <- trimws(strsplit(covar_names_arg, ",")[[1L]])
      cov_cols <- intersect(want[nzchar(want)], cov_cols)
    }
    if (length(cov_cols) > 0L) {
      cov_sub <- cov_df[, c("FID", "IID", cov_cols), drop = FALSE]
      m_cov <- merge(merged, cov_sub, by = c("FID", "IID"))
      m_cov <- m_cov[complete.cases(m_cov), , drop = FALSE]
      if (nrow(m_cov) >= length(cov_cols) + 5L) {
        for (cc in cov_cols) {
          num_v <- suppressWarnings(as.numeric(m_cov[[cc]]))
          if (!any(is.na(num_v))) m_cov[[cc]] <- num_v else m_cov[[cc]] <- as.factor(m_cov[[cc]])
        }
        y_vec <- if (is_bin) { if (identical(sort(unique(m_cov$Y)), c(1, 2))) m_cov$Y - 1 else m_cov$Y } else m_cov$Y
        m_cov$.Y_EVAL <- y_vec
        f_null <- as.formula(paste(".Y_EVAL ~", paste(cov_cols, collapse = " + ")))
        f_full <- as.formula(paste(".Y_EVAL ~ PRS_SCORE +", paste(cov_cols, collapse = " + ")))
        if (is_bin) {
          fit0 <- glm(f_null, data = m_cov, family = binomial())
          fit1 <- glm(f_full, data = m_cov, family = binomial())
          # Nagelkerke-style / McFadden pseudo-R^2 or linear-scale residual R^2
          r2_null <- 1 - as.numeric(logLik(fit0)) / as.numeric(logLik(glm(.Y_EVAL ~ 1, data = m_cov, family = binomial())))
          r2_full <- 1 - as.numeric(logLik(fit1)) / as.numeric(logLik(glm(.Y_EVAL ~ 1, data = m_cov, family = binomial())))
          cat(sprintf("  PRS evaluation, covariate-adjusted (n=%d): McFadden R^2_null = %.4f, R^2_full = %.4f, Delta R^2 = %.4f\n",
                      nrow(m_cov), r2_null, r2_full, r2_full - r2_null))
        } else {
          r2_null <- summary(lm(f_null, data = m_cov))$r.squared
          r2_full <- summary(lm(f_full, data = m_cov))$r.squared
          cat(sprintf("  PRS evaluation, covariate-adjusted (n=%d): R^2_null = %.4f, R^2_full = %.4f, Delta R^2 = %.4f\n",
                      nrow(m_cov), r2_null, r2_full, r2_full - r2_null))
        }
      }
    }
  }
}
RS
  Rscript "$TMP_EVAL" "$PRS_FILE" "$PHENO" "$MPHENO" "$PHENO_NAME" "$PREVALENCE" "$REALIZED_H2" "$COVAR" "$COVAR_NAMES"
fi

echo ""
echo "============================================================="
echo "PRS complete: ${PRS_FILE}"
echo "============================================================="