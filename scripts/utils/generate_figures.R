#!/usr/bin/env Rscript
# =============================================================================
# generate_figures.R — Deterministic publication-grade figure suite (PDF + PNG)
#
# Generates stage-by-stage figures from pipeline outputs:
#   01_qc_diagnostics.{pdf,png}    Sample/SNP missingness, MAF, Het vs Call Rate
#   02_qc_attrition_pca.{pdf,png}  QC attrition waterfall & PCA (PC1 vs PC2)
#   03_gwas_manhattan_qq.{pdf,png} Manhattan plot (5e-8) & QQ plot (lambda-GC)
#   04_harmonization.{pdf,png}     AF concordance scatter & allele-match bars
#   05_prs_evaluation.{pdf,png}    ROC (with 95% CI), Calibration, Density, Decile OR
#   06_null_controls.{pdf,png}     200-permutation null AUC histogram
#   07_sbayesr_internals.{pdf,png} PIP distribution, per-chr variance, |beta| vs MAF
#   08_clinical_utility.{pdf,png}  Decision curve (net benefit), percentile OR, NRI/IDI
#   09_regional_loci.{pdf,png}     Regional association (TCF7L2/KCNQ1 or top 2 loci)
#   10_cross_ancestry.{pdf,png}    Ancestry-stratified AUC & calibration (if --ancestry-col)
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = "") {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[idx + 1L])
  default
}

prefix     <- get_arg("--prefix", "results/sim10k/sim10k")
qc_pfx     <- get_arg("--qc", paste0(prefix, "_qc"))
gwas_file  <- get_arg("--gwas", "")
grm_pfx    <- get_arg("--grm", paste0(prefix, "_grm"))
sb_pfx     <- get_arg("--sbayesr", paste0(prefix, "_sbayesr"))
prs_pfx    <- get_arg("--prs", paste0(prefix, "_prs"))
pheno_path <- get_arg("--pheno", "")
pheno_name <- get_arg("--pheno-name", "")
covar_path <- get_arg("--covar", "")
ancestry_col <- get_arg("--ancestry-col", "")
out_dir    <- get_arg("--out-dir", "docs/figures")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
set.seed(42)

# Okabe-Ito colorblind-safe palette
OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#D55E00"
OI_GREEN  <- "#009E73"
OI_PURPLE <- "#CC79A7"
OI_GOLD   <- "#E69F00"
OI_SKY    <- "#56B4E9"

save_both <- function(stem, width, height, fn) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  pdf(pdf_path, width = width, height = height)
  tryCatch(fn(), finally = dev.off())
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(png_path, width = width, height = height, units = "in", res = 300)
  } else {
    png(png_path, width = round(width * 300), height = round(height * 300), res = 300)
  }
  tryCatch(fn(), finally = dev.off())
  cat(sprintf("Wrote %s.{pdf,png}\n", file.path(out_dir, stem)))
}

read_hdr_tbl <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  h <- strsplit(sub("^#+", "", trimws(readLines(path, n = 1L, warn = FALSE))), "\\s+")[[1L]]
  df <- read.table(path, skip = 1L, header = FALSE, comment.char = "", stringsAsFactors = FALSE, fill = TRUE)
  if (ncol(df) >= length(h)) names(df)[seq_along(h)] <- h
  df
}

auc_ci_hm <- function(y, s) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  rk <- rank(s)
  auc <- (sum(rk[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  q1 <- auc / (2 - auc); q2 <- (2 * auc * auc) / (1 + auc)
  se <- sqrt((auc * (1 - auc) + (n1 - 1) * (q1 - auc^2) + (n0 - 1) * (q2 - auc^2)) / (n1 * n0))
  c(auc = auc, lo = max(0, auc - 1.96 * se), hi = min(1, auc + 1.96 * se))
}

# --- 1. QC Diagnostics ---
smiss <- read_hdr_tbl(if (file.exists(paste0(qc_pfx, ".smiss"))) paste0(qc_pfx, ".smiss") else paste0(qc_pfx, ".imiss"))
vmiss <- read_hdr_tbl(if (file.exists(paste0(qc_pfx, ".vmiss"))) paste0(qc_pfx, ".vmiss") else paste0(qc_pfx, ".lmiss"))
afreq <- read_hdr_tbl(if (file.exists(paste0(qc_pfx, ".afreq"))) paste0(qc_pfx, ".afreq") else paste0(qc_pfx, ".frq"))
het   <- read_hdr_tbl(paste0(qc_pfx, ".het"))

if (!is.null(smiss) || !is.null(vmiss) || !is.null(afreq) || !is.null(het)) {
  save_both("01_qc_diagnostics", 10, 8, function() {
    par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1.5), oma = c(0, 0, 2, 0))
    if (!is.null(smiss) && "F_MISS" %in% names(smiss)) {
      fm <- as.numeric(smiss$F_MISS)
      hist(fm, breaks = 30, col = OI_BLUE, border = "white",
           main = sprintf("Sample Missingness (n=%d)", length(fm)), xlab = "Missingness Rate (F_MISS)")
      abline(v = 0.02, col = OI_ORANGE, lty = 2, lwd = 2)
    } else plot.new()

    if (!is.null(vmiss) && "F_MISS" %in% names(vmiss)) {
      vm <- as.numeric(vmiss$F_MISS)
      hist(vm, breaks = 30, col = OI_GREEN, border = "white",
           main = sprintf("SNP Missingness (m=%d)", length(vm)), xlab = "Missingness Rate (F_MISS)")
      abline(v = 0.02, col = OI_ORANGE, lty = 2, lwd = 2)
    } else plot.new()

    if (!is.null(afreq)) {
      maf <- if ("MAF" %in% names(afreq)) as.numeric(afreq$MAF) else pmin(as.numeric(afreq$ALT_FREQS), 1 - as.numeric(afreq$ALT_FREQS))
      hist(maf, breaks = 30, col = OI_PURPLE, border = "white",
           main = "Minor Allele Frequency (Post-QC)", xlab = "MAF")
      abline(v = 0.01, col = OI_ORANGE, lty = 2, lwd = 2)
    } else plot.new()

    if (!is.null(het) && !is.null(smiss) && "F" %in% names(het)) {
      f_val <- as.numeric(het$F)
      call_rate <- 1 - as.numeric(smiss$F_MISS[seq_len(min(nrow(het), nrow(smiss)))])
      mu_f <- mean(f_val, na.rm = TRUE); sd_f <- sd(f_val, na.rm = TRUE)
      plot(call_rate, f_val[seq_along(call_rate)], pch = 16, cex = 0.55,
           col = adjustcolor(OI_BLUE, 0.55),
           main = "Heterozygosity vs Call Rate (±3 SD)", xlab = "Sample Call Rate", ylab = "Inbreeding Coefficient (F)")
      abline(h = c(mu_f - 3 * sd_f, mu_f + 3 * sd_f), col = OI_ORANGE, lty = 2, lwd = 1.5)
    } else plot.new()
    mtext("Genotype Quality Control Diagnostics", outer = TRUE, cex = 1.25, font = 2)
  })
} else {
  cat(sprintf("[skip] 01_qc_diagnostics: missing %s.{smiss,vmiss,afreq,het}\n", qc_pfx))
}

# --- 2. QC Attrition & PCA ---
attr_path <- paste0(qc_pfx, ".qc_attrition.txt")
evec_path <- paste0(grm_pfx, ".pca.eigenvec")
if (file.exists(attr_path) || file.exists(evec_path)) {
  save_both("02_qc_attrition_pca", 10, 4.8, function() {
    n_pan <- as.integer(file.exists(attr_path)) + as.integer(file.exists(evec_path))
    par(mfrow = c(1, n_pan), mar = c(5.5, 4.5, 3, 1.5))
    if (file.exists(attr_path)) {
      at <- read.table(attr_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      bp <- barplot(at$Variants / 1000, names.arg = at$Step, las = 2, cex.names = 0.72,
                    col = OI_BLUE, ylab = "Variants (thousands)", main = "QC Attrition (Variants & Samples)")
      text(bp, at$Variants / 1000, labels = paste0(at$Variants, "\n(n=", at$Samples, ")"), pos = 3, cex = 0.62, xpd = TRUE)
    }
    if (file.exists(evec_path)) {
      ev <- read.table(evec_path, header = FALSE, stringsAsFactors = FALSE)
      plot(ev[[3]], ev[[4]], pch = 16, cex = 0.65, col = adjustcolor(OI_GREEN, 0.65),
           xlab = "PC1", ylab = "PC2", main = sprintf("Population Structure (PCA, n=%d)", nrow(ev)))
    }
  })
} else {
  cat(sprintf("[skip] 02_qc_attrition_pca: missing %s and %s\n", attr_path, evec_path))
}

# --- 3. GWAS Manhattan & QQ ---
if (!nzchar(gwas_file)) {
  cand <- Sys.glob(c(paste0(prefix, "_gwas*.glm.linear"), paste0(prefix, "_gwas*.glm.logistic*"),
                     paste0(prefix, "_gwas.assoc.linear"), paste0(prefix, "_gwas.assoc.logistic")))
  if (length(cand) > 0L) gwas_file <- cand[1L]
}
gw <- read_hdr_tbl(gwas_file)
if (!is.null(gw) && "P" %in% names(gw)) {
  if ("TEST" %in% names(gw)) gw <- gw[gw$TEST == "ADD", , drop = FALSE]
  chr_col <- intersect(c("CHROM", "CHR"), names(gw))[1L]
  pos_col <- intersect(c("POS", "BP"), names(gw))[1L]
  p_vals <- suppressWarnings(as.numeric(gw$P))
  ok <- !is.na(p_vals) & p_vals > 0 & p_vals <= 1
  gw <- gw[ok, , drop = FALSE]; p_vals <- p_vals[ok]
  if (length(p_vals) >= 10L) {
    save_both("03_gwas_manhattan_qq", 11, 4.8, function() {
      par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5))
      if (!is.na(chr_col) && !is.na(pos_col)) {
        chrs <- suppressWarnings(as.integer(gw[[chr_col]]))
        pos  <- suppressWarnings(as.numeric(gw[[pos_col]]))
        ord <- order(chrs, pos)
        chrs <- chrs[ord]; pos <- pos[ord]; lp <- -log10(pmax(p_vals[ord], 1e-300))
        uchr <- unique(chrs[!is.na(chrs)])
        cum_pos <- numeric(length(chrs)); offset <- 0; ticks <- numeric(length(uchr))
        for (i in seq_along(uchr)) {
          idx <- which(chrs == uchr[i])
          cum_pos[idx] <- pos[idx] - min(pos[idx]) + offset
          ticks[i] <- mean(range(cum_pos[idx]))
          offset <- max(cum_pos[idx]) + 1e6
        }
        cols <- ifelse(chrs %% 2 == 0, OI_BLUE, OI_SKY)
        plot(cum_pos, lp, pch = 16, cex = 0.5, col = cols, xaxt = "n",
             xlab = "Chromosome", ylab = expression(-log[10](P)),
             main = sprintf("GWAS Manhattan (m=%d SNPs)", length(p_vals)))
        axis(1, at = ticks, labels = uchr, cex.axis = 0.8)
        abline(h = -log10(5e-8), col = OI_ORANGE, lty = 2, lwd = 1.5)
        abline(h = -log10(1e-5), col = "gray50", lty = 3)
      } else plot.new()

      chi2 <- qchisq(1 - p_vals, df = 1)
      lambda_gc <- median(chi2, na.rm = TRUE) / qchisq(0.5, df = 1)
      exp_lp <- -log10(ppoints(length(p_vals)))
      obs_lp <- sort(-log10(pmax(p_vals, 1e-300)), decreasing = TRUE)
      plot(exp_lp, obs_lp, pch = 16, cex = 0.55, col = OI_BLUE,
           xlab = expression(Expected ~ -log[10](P)), ylab = expression(Observed ~ -log[10](P)),
           main = sprintf("QQ Plot (lambda_GC = %.3f)", lambda_gc))
      abline(0, 1, col = OI_ORANGE, lty = 2, lwd = 1.5)
    })
  } else {
    cat("[skip] 03_gwas_manhattan_qq: fewer than 10 valid p-values\n")
  }
} else {
  cat(sprintf("[skip] 03_gwas_manhattan_qq: missing GWAS file '%s'\n", gwas_file))
}

# --- 4. Harmonization Figures ---
harm_tsv <- paste0(sb_pfx, ".harm_stats.tsv")
af_tsv   <- paste0(sb_pfx, ".af_concordance.tsv")
if (file.exists(harm_tsv) || file.exists(af_tsv)) {
  save_both("04_harmonization", 10, 4.8, function() {
    n_pan <- as.integer(file.exists(af_tsv)) + as.integer(file.exists(harm_tsv))
    par(mfrow = c(1, n_pan), mar = c(4.5, 4.5, 3, 1.5))
    if (file.exists(af_tsv)) {
      af_df <- read.table(af_tsv, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      r_af <- cor(af_df$Summary_AF, af_df$Ref_AF)
      plot(af_df$Ref_AF, af_df$Summary_AF, pch = 16, cex = 0.45, col = adjustcolor(OI_BLUE, 0.45),
           xlim = c(0, 1), ylim = c(0, 1), xlab = "Reference Allele Frequency", ylab = "Summary Stat Allele Frequency",
           main = sprintf("AF Concordance (r = %.4f, n = %d)", r_af, nrow(af_df)))
      abline(0, 1, col = OI_ORANGE, lty = 2, lwd = 1.5)
    }
    if (file.exists(harm_tsv)) {
      ht <- read.table(harm_tsv, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      bp <- barplot(ht$Percent, names.arg = ht$Category, col = c(OI_GREEN, OI_BLUE, OI_GOLD, OI_ORANGE, OI_PURPLE),
                    ylim = c(0, max(105, max(ht$Percent) * 1.15)), ylab = "SNPs (%)", main = "Allele & Strand Diagnostics")
      text(bp, ht$Percent, labels = sprintf("%.1f%%", ht$Percent), pos = 3, cex = 0.8)
    }
  })
} else {
  cat(sprintf("[skip] 04_harmonization: missing %s and %s\n", af_tsv, harm_tsv))
}

# --- 5. PRS Evaluation & 6. Null Controls ---
prs_file <- if (file.exists(paste0(prs_pfx, ".sscore"))) paste0(prs_pfx, ".sscore") else paste0(prs_pfx, ".profile")
if (file.exists(prs_file) && nzchar(pheno_path) && file.exists(pheno_path)) {
  prs_df <- read_hdr_tbl(prs_file)
  sc <- intersect(c("SCORE1_SUM", "SCORESUM", "SCORE1_AVG", "SCORE"), names(prs_df))[1L]
  ph_first <- strsplit(trimws(readLines(pheno_path, n = 1L)), "\\s+")[[1L]]
  has_hdr <- toupper(sub("^#+", "", ph_first[1L])) == "FID"
  ph_df <- read.table(pheno_path, skip = if (has_hdr) 1L else 0L, header = FALSE, stringsAsFactors = FALSE, fill = TRUE)
  col_idx <- 3L
  if (has_hdr && nzchar(pheno_name)) {
    m_idx <- match(pheno_name, ph_first[-c(1L, 2L)])
    if (!is.na(m_idx)) col_idx <- 2L + m_idx
  }
  prs_sub <- data.frame(FID = as.character(prs_df$FID), IID = as.character(prs_df$IID), PRS = as.numeric(prs_df[[sc]]), stringsAsFactors = FALSE)
  ph_sub  <- data.frame(FID = as.character(ph_df[[1L]]), IID = as.character(ph_df[[2L]]), Y = suppressWarnings(as.numeric(ph_df[[col_idx]])), stringsAsFactors = FALSE)
  ph_sub  <- ph_sub[!is.na(ph_sub$Y) & ph_sub$Y != -9, , drop = FALSE]
  m <- merge(prs_sub, ph_sub, by = c("FID", "IID"))
  uniq_y <- sort(unique(m$Y))
  is_bin <- length(uniq_y) == 2L && (identical(uniq_y, c(0, 1)) || identical(uniq_y, c(1, 2)))

  if (is_bin && nrow(m) >= 50L) {
    y <- if (identical(uniq_y, c(1, 2))) m$Y - 1 else m$Y
    prs_z <- as.numeric(scale(m$PRS))
    ord <- order(prs_z, decreasing = TRUE)
    y_ord <- y[ord]
    tpr <- c(0, cumsum(y_ord == 1) / sum(y == 1))
    fpr <- c(0, cumsum(y_ord == 0) / sum(y == 0))
    ci_m <- auc_ci_hm(y, prs_z)

    # Optional covariate-adjusted ROC
    ci_adj <- NULL; fpr_a <- NULL; tpr_a <- NULL
    if (nzchar(covar_path) && file.exists(covar_path)) {
      cf <- read_hdr_tbl(covar_path)
      if (!is.null(cf) && ncol(cf) >= 3L) {
        names(cf)[1:2] <- c("FID", "IID")
        mc <- merge(data.frame(FID = m$FID, IID = m$IID, y = y, prs_z = prs_z, stringsAsFactors = FALSE), cf, by = c("FID", "IID"))
        mc <- mc[complete.cases(mc), , drop = FALSE]
        ccols <- setdiff(names(cf), c("FID", "IID"))
        if (nrow(mc) >= 50L && length(ccols) > 0L) {
          fit_adj <- glm(as.formula(paste("y ~ prs_z +", paste(ccols, collapse = " + "))), data = mc, family = binomial())
          p_adj <- fitted(fit_adj)
          oa <- order(p_adj, decreasing = TRUE); ya <- mc$y[oa]
          tpr_a <- c(0, cumsum(ya == 1) / sum(mc$y == 1))
          fpr_a <- c(0, cumsum(ya == 0) / sum(mc$y == 0))
          ci_adj <- auc_ci_hm(mc$y, p_adj)
        }
      }
    }

    cal_fit <- glm(y ~ prs_z, family = binomial())
    p_hat <- fitted(cal_fit)
    dec <- cut(prs_z, breaks = unique(quantile(prs_z, probs = seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE)

    save_both("05_prs_evaluation", 10, 8, function() {
      par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1.5), oma = c(0, 0, 2, 0))
      plot(fpr, tpr, type = "l", lwd = 2, col = OI_BLUE, xlab = "False Positive Rate", ylab = "True Positive Rate",
           main = "ROC Curve")
      leg_txt <- sprintf("PRS-only: %.3f (%.3f-%.3f)", ci_m["auc"], ci_m["lo"], ci_m["hi"])
      leg_col <- OI_BLUE
      if (!is.null(ci_adj)) {
        lines(fpr_a, tpr_a, lwd = 2, col = OI_GREEN)
        leg_txt <- c(leg_txt, sprintf("PRS+Covar: %.3f (%.3f-%.3f)", ci_adj["auc"], ci_adj["lo"], ci_adj["hi"]))
        leg_col <- c(OI_BLUE, OI_GREEN)
      }
      abline(0, 1, lty = 2, col = "gray50")
      legend("bottomright", legend = leg_txt, col = leg_col, lwd = 2, bty = "n", cex = 0.82)

      obs_d <- tapply(y, dec, mean); pred_d <- tapply(p_hat, dec, mean); n_d <- tapply(y, dec, length)
      se_d <- sqrt(pmax(obs_d * (1 - obs_d), 1e-6) / n_d)
      lim <- range(c(0, obs_d + 1.96 * se_d, pred_d), na.rm = TRUE)
      plot(pred_d, obs_d, xlim = lim, ylim = lim, pch = 19, col = OI_BLUE,
           xlab = "Predicted Risk", ylab = "Observed Case Proportion",
           main = sprintf("Calibration by Decile (n=%d)", nrow(m)))
      arrows(pred_d, pmax(0, obs_d - 1.96 * se_d), pred_d, pmin(1, obs_d + 1.96 * se_d), length = 0.04, angle = 90, code = 3, col = OI_BLUE)
      text(pred_d, obs_d, labels = paste0("n=", n_d), pos = 4, cex = 0.6, col = "gray30")
      abline(0, 1, lty = 2, col = "gray50")

      d0 <- density(prs_z[y == 0]); d1 <- density(prs_z[y == 1])
      plot(d0, col = OI_BLUE, lwd = 2, ylim = c(0, max(d0$y, d1$y) * 1.1),
           xlab = "Standardized PRS", main = "PRS Distribution by Case/Control")
      lines(d1, col = OI_ORANGE, lwd = 2)
      legend("topright", legend = c("Controls", "Cases"), col = c(OI_BLUE, OI_ORANGE), lwd = 2, bty = "n")

      d1_c <- sum(y[dec == 1] == 1); d1_u <- sum(y[dec == 1] == 0)
      ors <- sapply(1:10, function(d) {
        dc <- sum(y[dec == d] == 1); du <- sum(y[dec == d] == 0)
        if (d1_c == 0 || d1_u == 0 || du == 0) return(NA_real_)
        (dc / du) / (d1_c / d1_u)
      })
      plot(1:10, ors, type = "b", pch = 19, col = OI_GREEN, lwd = 2,
           xlab = "PRS Decile", ylab = "Odds Ratio (vs Decile 1)", main = "Risk Stratification Across Deciles")
      abline(h = 1, lty = 2, col = "gray50")
      mtext("Polygenic Risk Score Evaluation", outer = TRUE, cex = 1.25, font = 2)
    })

    n1 <- sum(y == 1); n0 <- sum(y == 0); rk <- rank(prs_z)
    aucs_perm <- replicate(200L, {
      yp <- sample(y)
      (sum(rk[yp == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    })
    save_both("06_null_controls", 6.5, 4.8, function() {
      hist(aucs_perm, breaks = 20, col = OI_PURPLE, border = "white",
           xlim = range(c(aucs_perm, 0.5, ci_m["auc"])),
           xlab = "Permuted AUC (200 permutations)", main = "Phenotype Permutation Null Control")
      abline(v = 0.5, col = "gray30", lty = 2, lwd = 2)
      abline(v = ci_m["auc"], col = OI_ORANGE, lwd = 2)
      legend("topright", legend = c("Null (0.50)", sprintf("Observed (%.3f)", ci_m["auc"])),
             col = c("gray30", OI_ORANGE), lty = c(2, 1), lwd = 2, bty = "n")
    })

    # --- 8. Clinical Utility: Stratified, Paired OOF-CV DCA + Percentile Risk + Bootstrap NRI/IDI ---
    make_strat_folds <- function(y_vec, k = 5L) {
      folds <- integer(length(y_vec))
      for (cls in unique(y_vec)) {
        idx <- which(y_vec == cls)
        folds[idx] <- sample(rep(seq_len(k), length.out = length(idx)))
      }
      folds
    }

    oof_glm_preds <- function(df_in, fml, folds) {
      k <- max(folds)
      preds <- numeric(nrow(df_in))
      for (fi in seq_len(k)) {
        tr <- folds != fi; te <- folds == fi
        fit_f <- glm(fml, data = df_in[tr, , drop = FALSE], family = binomial())
        preds[te] <- predict(fit_f, newdata = df_in[te, , drop = FALSE], type = "response")
      }
      preds
    }

    save_both("08_clinical_utility", 11, 4.6, function() {
      n_p <- if (!is.null(ci_adj)) 3L else 2L
      par(mfrow = c(1, n_p), mar = c(4.5, 4.5, 3, 1.5))
      # Panel A: Decision Curve Analysis (outcome-stratified, paired 5-fold OOF-CV Net Benefit)
      folds_m <- make_strat_folds(y, 5L)
      p_prs_oof <- oof_glm_preds(data.frame(y = y, prs_z = prs_z), y ~ prs_z, folds_m)
      pts <- seq(0.02, 0.50, by = 0.01)
      prev_obs <- mean(y)
      nb_all <- prev_obs - (1 - prev_obs) * (pts / (1 - pts))
      nb_prs <- sapply(pts, function(pt) {
        pred <- p_prs_oof >= pt
        tp <- sum(pred & y == 1) / length(y); fp <- sum(pred & y == 0) / length(y)
        tp - fp * (pt / (1 - pt))
      })
      ylim_nb <- range(c(0, nb_all, nb_prs), na.rm = TRUE)
      ylim_nb[1] <- max(-0.05, ylim_nb[1])
      plot(pts, nb_all, type = "l", lty = 2, lwd = 1.8, col = "gray45", ylim = ylim_nb,
           xlab = "Threshold Probability", ylab = "Net Benefit (Stratified 5-fold OOF-CV)", main = "Decision Curve Analysis")
      abline(h = 0, lty = 3, col = "gray30")
      lines(pts, nb_prs, lwd = 2, col = OI_BLUE)
      leg_dca <- c("Treat None", "Treat All", "PRS-only")
      col_dca <- c("gray30", "gray45", OI_BLUE)
      lty_dca <- c(3, 2, 1)
      nb05 <- nb_prs[which.min(abs(pts - 0.05))]; nb10 <- nb_prs[which.min(abs(pts - 0.10))]
      folds_mc <- if (!is.null(ci_adj)) make_strat_folds(mc$y, 5L) else NULL
      p_cov_oof <- NULL; p_adj_oof <- NULL
      if (!is.null(ci_adj)) {
        p_cov_oof <- oof_glm_preds(mc, as.formula(paste("y ~", paste(ccols, collapse = " + "))), folds_mc)
        p_adj_oof <- oof_glm_preds(mc, as.formula(paste("y ~ prs_z +", paste(ccols, collapse = " + "))), folds_mc)
        nb_adj <- sapply(pts, function(pt) {
          pred <- p_adj_oof >= pt
          tp <- sum(pred & mc$y == 1) / length(mc$y); fp <- sum(pred & mc$y == 0) / length(mc$y)
          tp - fp * (pt / (1 - pt))
        })
        lines(pts, nb_adj, lwd = 2, col = OI_GREEN)
        leg_dca <- c(leg_dca, "PRS + Covar")
        col_dca <- c(col_dca, OI_GREEN)
        lty_dca <- c(lty_dca, 1)
        nb05 <- nb_adj[which.min(abs(pts - 0.05))]; nb10 <- nb_adj[which.min(abs(pts - 0.10))]
      }
      mtext(sprintf("NB@5%%=%.3f, NB@10%%=%.3f", nb05, nb10), side = 3, line = 0.2, cex = 0.72, col = "gray25")
      legend("topright", legend = leg_dca, col = col_dca, lty = lty_dca, lwd = 2, bty = "n", cex = 0.8)

      # Panel B: Percentile OR vs middle quintile (40-60%)
      q5 <- cut(prs_z, breaks = unique(quantile(prs_z, probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
      ref_c <- sum(y[q5 == 3] == 1); ref_u <- sum(y[q5 == 3] == 0)
      ors5 <- sapply(1:5, function(q) {
        qc <- sum(y[q5 == q] == 1); qu <- sum(y[q5 == q] == 0)
        if (ref_c == 0 || ref_u == 0 || qu == 0) return(NA_real_)
        (qc / qu) / (ref_c / ref_u)
      })
      plot(1:5, ors5, type = "b", pch = 19, col = OI_ORANGE, lwd = 2, xaxt = "n",
           xlab = "PRS Quintile", ylab = "Odds Ratio (vs Middle Quintile)", main = "Quintile Risk vs Middle (40-60%)")
      axis(1, at = 1:5, labels = c("Q1\n(0-20%)", "Q2\n(20-40%)", "Q3\n(Ref)", "Q4\n(60-80%)", "Q5\n(80-100%)"), cex.axis = 0.78)
      abline(h = 1, lty = 2, col = "gray50")

      # Panel C: Paired OOF-CV Reclassification (IDI & continuous NRI with 100-individual-bootstrap 95% CI)
      if (!is.null(ci_adj)) {
        calc_reclass <- function(yy, pc, pa) {
          idi_v <- (mean(pa[yy == 1]) - mean(pc[yy == 1])) - (mean(pa[yy == 0]) - mean(pc[yy == 0]))
          nri_v <- (mean(pa[yy == 1] > pc[yy == 1]) - mean(pa[yy == 1] < pc[yy == 1])) +
                   (mean(pa[yy == 0] < pc[yy == 0]) - mean(pa[yy == 0] > pc[yy == 0]))
          c(nri = nri_v, idi = idi_v)
        }
        est <- calc_reclass(mc$y, p_cov_oof, p_adj_oof)
        boot_mat <- replicate(100L, {
          bi <- sample(length(mc$y), replace = TRUE)
          calc_reclass(mc$y[bi], p_cov_oof[bi], p_adj_oof[bi])
        })
        nri_ci <- quantile(boot_mat["nri", ], c(0.025, 0.975), na.rm = TRUE)
        idi_ci <- quantile(boot_mat["idi", ], c(0.025, 0.975), na.rm = TRUE)
        plot(p_cov_oof, p_adj_oof, pch = 16, cex = 0.5,
             col = ifelse(mc$y == 1, adjustcolor(OI_ORANGE, 0.55), adjustcolor(OI_BLUE, 0.45)),
             xlim = c(0, 1), ylim = c(0, 1), xlab = "OOF Risk (Covariates Only)", ylab = "OOF Risk (PRS + Covariates)",
             main = sprintf("NRI=%.2f (%.2f,%.2f) | IDI=%.3f (%.3f,%.3f)",
                            est["nri"], nri_ci[1], nri_ci[2], est["idi"], idi_ci[1], idi_ci[2]), cex.main = 0.92)
        abline(0, 1, lty = 2, col = "gray40")
        legend("topleft", legend = c("Cases", "Controls"), col = c(OI_ORANGE, OI_BLUE), pch = 16, bty = "n", cex = 0.8)
      }
    })

    # --- 10. Cross-Ancestry AUC & Calibration (when --ancestry-col present) ---
    if (nzchar(ancestry_col) && nzchar(covar_path) && file.exists(covar_path)) {
      cf <- read_hdr_tbl(covar_path)
      if (!is.null(cf) && ancestry_col %in% names(cf)) {
        names(cf)[1:2] <- c("FID", "IID")
        ma <- merge(data.frame(FID = m$FID, IID = m$IID, y = y, prs_z = prs_z, stringsAsFactors = FALSE),
                    cf[, c("FID", "IID", ancestry_col)], by = c("FID", "IID"))
        tbl_a <- table(ma[[ancestry_col]], ma$y)
        grps <- rownames(tbl_a)[rowSums(tbl_a) >= 20L & tbl_a[, "1"] >= 10L & tbl_a[, "0"] >= 10L]
        if (length(grps) >= 2L) {
          save_both("10_cross_ancestry", 10, 4.6, function() {
            par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5))
            cis <- sapply(grps, function(g) { sub <- ma[ma[[ancestry_col]] == g, ]; auc_ci_hm(sub$y, sub$prs_z) })
            bp <- barplot(cis["auc", ], names.arg = grps, ylim = c(0, 1), col = OI_BLUE,
                          ylab = "AUC (95% CI)", main = "Cross-Ancestry Discrimination")
            arrows(bp, cis["lo", ], bp, cis["hi", ], length = 0.05, angle = 90, code = 3)
            abline(h = 0.5, lty = 2, col = "gray50")
            plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1), xlab = "Predicted Risk", ylab = "Observed Risk",
                 main = "Cross-Ancestry Calibration")
            abline(0, 1, lty = 2, col = "gray50")
            gcols <- c(OI_BLUE, OI_ORANGE, OI_GREEN, OI_PURPLE, OI_GOLD)
            for (gi in seq_along(grps)) {
              sub <- ma[ma[[ancestry_col]] == grps[gi], ]
              ph_g <- fitted(glm(y ~ prs_z, data = sub, family = binomial()))
              qg <- cut(sub$prs_z, breaks = unique(quantile(sub$prs_z, probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
              lines(tapply(ph_g, qg, mean), tapply(sub$y, qg, mean), type = "b", pch = 19, col = gcols[(gi - 1L) %% length(gcols) + 1L], lwd = 2)
            }
            legend("topleft", legend = grps, col = gcols[seq_along(grps)], lwd = 2, bty = "n", cex = 0.8)
          })
        } else {
          cat("[skip] 10_cross_ancestry: fewer than 2 ancestry groups with n >= 20\n")
        }
      } else {
        cat(sprintf("[skip] 10_cross_ancestry: column '%s' not found in %s\n", ancestry_col, covar_path))
      }
    } else {
      cat("[skip] 10_cross_ancestry: no --ancestry-col provided\n")
    }
  } else {
    cat(sprintf("[skip] 05_prs_evaluation, 06_null_controls & 08_clinical_utility: phenotype '%s' is not binary or n < 50\n", pheno_name))
  }
} else {
  cat(sprintf("[skip] 05_prs_evaluation, 06_null_controls & 08_clinical_utility: missing PRS '%s' or pheno '%s'\n", prs_file, pheno_path))
}

# --- 7. SBayesR Model Internals ---
snpres_path <- paste0(sb_pfx, ".snpRes")
if (file.exists(snpres_path)) {
  sr <- read_hdr_tbl(snpres_path)
  if (!is.null(sr) && all(c("Chrom", "A1Frq", "A1Effect", "PIP") %in% names(sr))) {
    sr$Chrom <- suppressWarnings(as.integer(sr$Chrom))
    sr$A1Frq <- suppressWarnings(as.numeric(sr$A1Frq))
    sr$A1Effect <- suppressWarnings(as.numeric(sr$A1Effect))
    sr$PIP <- suppressWarnings(as.numeric(sr$PIP))
    save_both("07_sbayesr_internals", 11, 4.4, function() {
      par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1.2))
      hist(sr$PIP, breaks = 25, col = OI_PURPLE, border = "white",
           xlab = "Posterior Inclusion Probability (PIP)", main = sprintf("PIP Distribution (PIP>0.5: %d)", sum(sr$PIP > 0.5, na.rm = TRUE)))
      vg <- 2 * sr$A1Frq * (1 - sr$A1Frq) * (sr$A1Effect^2)
      h2_tot <- sum(vg, na.rm = TRUE)
      chr_vg <- tapply(vg, sr$Chrom, sum, na.rm = TRUE)
      chr_pct <- 100 * chr_vg / max(1e-12, h2_tot)
      barplot(chr_pct, names.arg = names(chr_vg), col = OI_GREEN, las = 2,
              xlab = "Chromosome", ylab = "% of Genetic Variance", main = sprintf("Per-Chr Share (sum Vg = %.3f)", h2_tot))
      maf_sr <- pmin(sr$A1Frq, 1 - sr$A1Frq)
      plot(maf_sr, abs(sr$A1Effect), pch = 16, cex = 0.45, col = adjustcolor(OI_BLUE, 0.45),
           xlab = "Minor Allele Frequency", ylab = "|Posterior Effect|", main = "Effect Size vs MAF")
    })
  } else {
    cat(sprintf("[skip] 07_sbayesr_internals: required columns missing in %s\n", snpres_path))
  }
} else {
  cat(sprintf("[skip] 07_sbayesr_internals: missing %s\n", snpres_path))
}

# --- 9. Regional Association Plots (TCF7L2 / KCNQ1 or top 2 lead loci) ---
if (!is.null(gw) && "P" %in% names(gw)) {
  chr_col <- intersect(c("CHROM", "CHR"), names(gw))[1L]
  pos_col <- intersect(c("POS", "BP"), names(gw))[1L]
  snp_col <- intersect(c("ID", "SNP", "rsid"), names(gw))[1L]
  if (!is.na(chr_col) && !is.na(pos_col)) {
    chrs <- suppressWarnings(as.integer(gw[[chr_col]]))
    pos  <- suppressWarnings(as.numeric(gw[[pos_col]]))
    pv   <- suppressWarnings(as.numeric(gw$P))
    sids <- if (!is.na(snp_col)) as.character(gw[[snp_col]]) else paste0("chr", chrs, ":", pos)
    ok <- !is.na(chrs) & !is.na(pos) & !is.na(pv) & pv > 0 & pv <= 1
    chrs <- chrs[ok]; pos <- pos[ok]; pv <- pv[ok]; sids <- sids[ok]
    tcf_idx <- which(chrs == 10L & pos >= 112400000 & pos <= 115400000)
    kcn_idx <- which(chrs == 11L & pos >= 2000000 & pos <= 3600000)
    loci <- list()
    if (length(tcf_idx) >= 5L && length(kcn_idx) >= 5L) {
      loci <- list(list(name = "TCF7L2 (chr10)", idx = tcf_idx), list(name = "KCNQ1 (chr11)", idx = kcn_idx))
    } else if (length(pv) >= 20L) {
      ord_p <- order(pv)
      lead1 <- ord_p[1L]; w1 <- which(chrs == chrs[lead1] & abs(pos - pos[lead1]) <= 500000)
      rem <- setdiff(ord_p, w1)
      loci[[1L]] <- list(name = sprintf("Lead Locus 1 (chr%d)", chrs[lead1]), idx = w1)
      if (length(rem) > 0L) {
        lead2 <- rem[1L]; w2 <- which(chrs == chrs[lead2] & abs(pos - pos[lead2]) <= 500000)
        loci[[2L]] <- list(name = sprintf("Lead Locus 2 (chr%d)", chrs[lead2]), idx = w2)
      }
    }
    if (length(loci) > 0L) {
      save_both("09_regional_loci", 10, 4.6, function() {
        par(mfrow = c(1, length(loci)), mar = c(4.5, 4.5, 3, 1.5))
        for (loc in loci) {
          ii <- loc$idx
          lp <- -log10(pmax(pv[ii], 1e-300))
          best <- ii[which.max(lp)]
          plot(pos[ii] / 1e6, lp, pch = 16, cex = 0.7, col = OI_BLUE,
               ylim = c(0, max(lp) * 1.15),
               xlab = "Position (Mb)", ylab = expression(-log[10](P)), main = loc$name)
          points(pos[best] / 1e6, max(lp), pch = 18, cex = 1.3, col = OI_ORANGE)
          text(pos[best] / 1e6, max(lp), labels = sprintf("%s\n(P=%.2e)", sids[best], pv[best]),
               pos = 3, cex = 0.72, col = OI_ORANGE)
          abline(h = -log10(5e-8), col = OI_ORANGE, lty = 2, lwd = 1.5)
        }
      })
    } else {
      cat("[skip] 09_regional_loci: insufficient variants in target windows\n")
    }
  }
} else {
  cat("[skip] 09_regional_loci: no GWAS summary available\n")
}
