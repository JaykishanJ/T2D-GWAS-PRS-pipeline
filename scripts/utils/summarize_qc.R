#!/usr/bin/env Rscript
# =============================================================================
# summarize_qc.R — Summarize PLINK QC metrics and produce diagnostic plots
#
# Reads PLINK 1.9 (.imiss, .lmiss, .frq, .het) or PLINK 2.0
# (.smiss, .vmiss, .afreq, .het) output files and produces:
#   * Text summary of sample/SNP call rates, MAF distribution, heterozygosity
#   * 2x2 diagnostic PDF plot
#
# Usage:
#   Rscript scripts/utils/summarize_qc.R <prefix> [--out results/qc_summary.pdf]
# =============================================================================

usage <- function() {
  cat(
    "Usage: Rscript scripts/utils/summarize_qc.R <prefix> [--out <pdf_path>]\n",
    sep = ""
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || any(args %in% c("-h", "--help"))) {
  usage()
  quit(status = 0L)
}

prefix <- NULL
out_pdf <- NULL
i <- 1L
while (i <= length(args)) {
  if (args[i] == "--out") {
    if (i == length(args)) stop("Missing value for --out")
    out_pdf <- args[i + 1L]
    i <- i + 2L
  } else if (startsWith(args[i], "-")) {
    stop(paste("Unknown option:", args[i]))
  } else {
    prefix <- args[i]
    i <- i + 1L
  }
}

if (is.null(prefix) || !nzchar(prefix)) {
  usage()
  quit(status = 1L)
}
if (is.null(out_pdf) || !nzchar(out_pdf)) {
  out_pdf <- paste0(prefix, "_qc_summary.pdf")
}

read_plink_table <- function(path) {
  if (!file.exists(path)) return(NULL)
  hdr_line <- readLines(path, n = 1L, warn = FALSE)
  if (length(hdr_line) == 0L) return(NULL)
  cols <- strsplit(sub("^#+", "", trimws(hdr_line)), "\\s+")[[1L]]
  df <- read.table(path, header = FALSE, skip = 1L, comment.char = "",
                   stringsAsFactors = FALSE, fill = TRUE)
  if (ncol(df) >= length(cols)) {
    names(df)[seq_along(cols)] <- cols
  }
  df
}

read_first_existing <- function(paths) {
  for (p in paths) {
    if (file.exists(p)) return(read_plink_table(p))
  }
  NULL
}

imiss <- read_first_existing(c(paste0(prefix, ".imiss"), paste0(prefix, ".smiss")))
lmiss <- read_first_existing(c(paste0(prefix, ".lmiss"), paste0(prefix, ".vmiss")))
frq   <- read_first_existing(c(paste0(prefix, ".frq"),   paste0(prefix, ".afreq")))
het   <- read_plink_table(paste0(prefix, ".het"))

results <- list()

if (!is.null(imiss) && "F_MISS" %in% names(imiss)) {
  f_miss <- as.numeric(imiss$F_MISS)
  results$n_samples <- nrow(imiss)
  results$sample_missingness_mean <- mean(f_miss, na.rm = TRUE)
  results$sample_missingness_median <- median(f_miss, na.rm = TRUE)
  results$n_samples_high_missing <- sum(f_miss > 0.02, na.rm = TRUE)
} else {
  results$n_samples <- "None"
}

if (!is.null(lmiss) && "F_MISS" %in% names(lmiss)) {
  v_miss <- as.numeric(lmiss$F_MISS)
  results$n_snps <- nrow(lmiss)
  results$snp_missingness_mean <- mean(v_miss, na.rm = TRUE)
  results$snp_missingness_median <- median(v_miss, na.rm = TRUE)
  results$n_snps_high_missing <- sum(v_miss > 0.02, na.rm = TRUE)
} else {
  results$n_snps <- "None"
}

if (!is.null(frq)) {
  if (!"MAF" %in% names(frq) && "ALT_FREQS" %in% names(frq)) {
    af <- suppressWarnings(as.numeric(frq$ALT_FREQS))
    frq$MAF <- pmin(af, 1.0 - af)
  }
  if ("MAF" %in% names(frq)) {
    maf_vals <- as.numeric(frq$MAF)
    results$maf_mean <- mean(maf_vals, na.rm = TRUE)
    results$maf_median <- median(maf_vals, na.rm = TRUE)
    results$n_rare_snps <- sum(maf_vals < 0.01, na.rm = TRUE)
  } else {
    results$maf_mean <- "None"
  }
} else {
  results$maf_mean <- "None"
}

if (!is.null(het)) {
  if (!"HET" %in% names(het) && "O(HOM)" %in% names(het)) {
    obs_col <- if ("OBS_CT" %in% names(het)) "OBS_CT" else if ("N(NM)" %in% names(het)) "N(NM)" else NULL
    if (!is.null(obs_col)) {
      obs <- as.numeric(het[[obs_col]])
      ohom <- as.numeric(het[["O(HOM)"]])
      obs[obs == 0] <- NA_real_
      het$HET <- (obs - ohom) / obs
    }
  }
  if ("HET" %in% names(het)) {
    het_vals <- as.numeric(het$HET)
    results$het_mean <- mean(het_vals, na.rm = TRUE)
    results$het_std <- sd(het_vals, na.rm = TRUE)
  } else {
    results$het_mean <- "None"
  }
} else {
  results$het_mean <- "None"
}

cat("=======================================================\n")
cat("PLINK QC Summary\n")
cat("=======================================================\n")
for (k in names(results)) {
  cat(sprintf("  %s: %s\n", k, as.character(results[[k]])))
}
cat("=======================================================\n")

out_dir <- dirname(out_pdf)
if (nzchar(out_dir) && !dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

pdf(out_pdf, width = 10, height = 8)
par(mfrow = c(2, 2), oma = c(0, 0, 2, 0))

if (!is.null(imiss) && "F_MISS" %in% names(imiss)) {
  hist(as.numeric(imiss$F_MISS), breaks = 30, col = "steelblue", border = "black",
       xlab = "Sample missingness (F_MISS)", ylab = "Count", main = "Sample Missingness")
} else {
  plot.new()
}

if (!is.null(lmiss) && "F_MISS" %in% names(lmiss)) {
  hist(as.numeric(lmiss$F_MISS), breaks = 30, col = "indianred", border = "black",
       xlab = "SNP missingness (F_MISS)", ylab = "Count", main = "SNP Missingness")
} else {
  plot.new()
}

if (!is.null(frq) && "MAF" %in% names(frq)) {
  hist(as.numeric(frq$MAF), breaks = 30, col = "seagreen", border = "black",
       xlab = "Minor allele frequency (MAF)", ylab = "Count", main = "MAF Distribution")
} else {
  plot.new()
}

if (!is.null(het) && "HET" %in% names(het) && !is.null(imiss) && "F_MISS" %in% names(imiss)) {
  if (all(c("FID", "IID") %in% names(het)) && all(c("FID", "IID") %in% names(imiss))) {
    m <- merge(het[, c("FID", "IID", "HET")], imiss[, c("FID", "IID", "F_MISS")], by = c("FID", "IID"))
    x <- as.numeric(m$HET)
    y <- as.numeric(m$F_MISS)
  } else {
    x <- as.numeric(het$HET)
    y <- as.numeric(imiss$F_MISS)
  }
  plot(x, y, pch = 19, cex = 0.6, col = rgb(1, 0.55, 0, 0.5),
       xlab = "Heterozygosity (HET)", ylab = "Sample missingness (F_MISS)",
       main = "Het vs Missingness")
} else {
  plot.new()
}

mtext(paste("QC Summary:", basename(prefix)), outer = TRUE, cex = 1.2, font = 2)
dev.off()
cat(sprintf("Saved QC plots to: %s\n", out_pdf))
