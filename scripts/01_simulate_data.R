#!/usr/bin/env Rscript
# =============================================================================
# 01_simulate_data.R — Realistic genotype + phenotype simulator for pipeline testing
#
# Generates:
#   * PLINK binary genotype files (bed/bim/fam) across multiple chromosomes
#     with block-like LD, population structure, missingness, relatedness, sex
#   * Quantitative phenotype (default) OR binary case/control (--binary)
#     via a liability-threshold model
#   * Optional independent target cohort (--target) for out-of-sample PRS eval
#   * 21-phenotype T2D/biochemistry panel (--biochem)
#   * Covariate file (.covar) and ground-truth causal SNP list (.causal)
#
# This is for TESTING only — do not use on real data.
#
# Usage (fast smoke test):
#   Rscript scripts/01_simulate_data.R --out data/example/example \
#     --n-ind 500 --n-snp 5000 --n-chr 1 --n-causal 50 --h2 0.3 \
#     --missingness 0.02 --relatedness 0.05 --pop-structure --sex-error 0.01
#
# Usage (realistic-scale run):
#   Rscript scripts/01_simulate_data.R --out data/simulated_10k/sim10k \
#     --n-ind 10000 --n-snp 100000 --n-chr 22 --n-causal 2000 --h2 0.3 \
#     --missingness 0.02 --relatedness 0.05 --pop-structure --binary \
#     --prevalence 0.10 --target --target-ind 5000 --sex-error 0.01
# =============================================================================

usage <- function() {
  cat(
    "Usage: Rscript scripts/01_simulate_data.R --out <prefix> [options]\n\n",
    "Required:\n",
    "  --out PREFIX       Output file prefix (no extension)\n\n",
    "Options:\n",
    "  --n-ind N          Number of individuals (default: 1000)\n",
    "  --n-snp N          Total number of SNPs (default: 100000)\n",
    "  --n-chr N          Number of chromosomes (default: 22; use 1 for fast tests)\n",
    "  --n-blocks-chr N   LD blocks per chromosome (default: 20)\n",
    "  --n-causal N       Number of causal SNPs (default: 1000)\n",
    "  --h2 F             Target SNP heritability (default: 0.3)\n",
    "  --maf-min F        Minimum MAF (default: 0.01)\n",
    "  --maf-max F        Maximum MAF (default: 0.5)\n",
    "  --missingness F    Overall genotype missingness rate (default: 0.02)\n",
    "  --missingness-sample F  Per-sample missingness rate (default: 0.02)\n",
    "  --relatedness F    Fraction of samples involved in related pairs (default: 0.05)\n",
    "  --pop-structure    Simulate 2 ancestry subpopulations (default: off)\n",
    "  --binary           Binary case/control trait via liability threshold\n",
    "  --prevalence F     Disease prevalence for binary trait (default: 0.10)\n",
    "  --target           Simulate an independent target cohort\n",
    "  --target-ind N     Target cohort size (default: same as --n-ind)\n",
    "  --sex-error F      Sex misclassification / missing rate (default: 0.01)\n",
    "  --seed N           Random seed (default: 42)\n",
    "  --biochem          Simulate 21-phenotype T2D/biochemistry panel\n",
    "  -h, --help         Show this help message\n",
    sep = ""
  )
}

parse_args <- function(args) {
  opts <- list(
    n_ind = 1000L,
    n_snp = 100000L,
    n_chr = 22L,
    n_blocks_chr = 20L,
    n_causal = 1000L,
    h2 = 0.3,
    maf_min = 0.01,
    maf_max = 0.5,
    missingness = 0.02,
    missingness_sample = 0.02,
    relatedness = 0.05,
    pop_structure = FALSE,
    binary = FALSE,
    prevalence = 0.10,
    target = FALSE,
    target_ind = NULL,
    sex_error = 0.01,
    seed = 42L,
    biochem = FALSE,
    out = NULL
  )
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) {
      usage()
      quit(status = 0L)
    } else if (a %in% c("--biochem", "--pop-structure", "--binary", "--target")) {
      key <- gsub("-", "_", sub("^--", "", a))
      opts[[key]] <- TRUE
      i <- i + 1L
    } else if (a %in% c("--n-ind", "--n-snp", "--n-chr", "--n-blocks-chr", "--n-causal",
                        "--h2", "--maf-min", "--maf-max", "--missingness",
                        "--missingness-sample", "--relatedness", "--prevalence",
                        "--target-ind", "--sex-error", "--seed", "--out")) {
      if (i == length(args)) stop(paste("Missing value for", a))
      val <- args[i + 1L]
      key <- gsub("-", "_", sub("^--", "", a))
      if (a == "--out") {
        opts[[key]] <- val
      } else if (a %in% c("--n-ind", "--n-snp", "--n-chr", "--n-blocks-chr", "--n-causal",
                          "--target-ind", "--seed")) {
        opts[[key]] <- as.integer(val)
      } else {
        opts[[key]] <- as.numeric(val)
      }
      i <- i + 2L
    } else {
      stop(paste("Unknown option:", a))
    }
  }
  if (is.null(opts$out) || !nzchar(opts$out)) {
    usage()
    stop("--out is required.")
  }
  if (is.null(opts$target_ind)) opts$target_ind <- opts$n_ind
  opts
}

# ---- PLINK bed/bim/fam writers ----

write_fast_table <- function(df, path, col_names = TRUE, sep = "\t") {
  if (requireNamespace("data.table", quietly = TRUE)) {
    data.table::fwrite(df, file = path, sep = sep, col.names = col_names, quote = FALSE, na = "NA")
  } else {
    write.table(df, file = path, sep = sep, col.names = col_names, row.names = FALSE, quote = FALSE, na = "NA")
  }
}

# Write PLINK bed with support for missing genotypes (NA -> 01 code)
write_plink <- function(prefix, G, chrom, pos, n_ind, n_snp, sex, pheno, id_prefix = "") {
  bim <- data.frame(
    chr = chrom,
    snp_id = paste0("chr", chrom, "_snp_", seq_len(n_snp)),
    cm = rep(0, n_snp),
    pos = pos,
    a1 = rep("A", n_snp),
    a2 = rep("a", n_snp),
    stringsAsFactors = FALSE
  )
  write_fast_table(bim, paste0(prefix, ".bim"), col_names = FALSE)

  ids <- seq(0L, n_ind - 1L)
  fam <- data.frame(
    fid = paste0("fam_", id_prefix, ids),
    iid = paste0("ind_", id_prefix, ids),
    pat = rep(0L, n_ind),
    mat = rep(0L, n_ind),
    sex = sex,
    pheno = pheno,
    stringsAsFactors = FALSE
  )
  write_fast_table(fam, paste0(prefix, ".fam"), col_names = FALSE)

  # PLINK 2-bit: 0=00 (hom ref), 1=01 (missing), 2=10 (het), 3=11 (hom alt)
  bed_map <- c(0L, 2L, 3L)
  n_bytes <- (n_ind + 3L) %/% 4L
  pad <- n_bytes * 4L - n_ind

  con <- file(paste0(prefix, ".bed"), "wb")
  on.exit(close(con), add = TRUE)
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)

  for (j in seq_len(n_snp)) {
    geno <- G[, j]
    enc <- ifelse(is.na(geno), 1L, bed_map[geno + 1L])
    if (pad > 0L) enc <- c(enc, rep(0L, pad))
    m <- matrix(enc, nrow = 4L, ncol = n_bytes)
    bytes <- m[1L, ] + bitwShiftL(m[2L, ], 2L) + bitwShiftL(m[3L, ], 4L) + bitwShiftL(m[4L, ], 6L)
    writeBin(as.raw(bytes), con)
  }
}

# ---- Genotype simulation with LD, population structure, missingness, relatedness ----

# Threshold correlated normal haplotypes to genotypes using population-specific MAFs
threshold_haplotypes <- function(Z, snp_maf, n_hap) {
  n_s <- ncol(Z)
  H <- matrix(0L, nrow = n_hap, ncol = n_s)
  for (j in seq_len(n_s)) {
    k <- max(1L, min(n_hap - 1L, floor(snp_maf[j] * n_hap)))
    thr <- sort(Z[, j], partial = k)[k]
    H[, j] <- as.integer(Z[, j] < thr)
  }
  H
}

simulate_chromosome <- function(n_ind, n_snp, n_blocks, maf_min, maf_max,
                                 pop_structure, seed) {
  set.seed(seed)
  n_hap <- 2L * n_ind
  rho <- 0.7
  innov_sd <- sqrt(1.0 - rho * rho)

  snps_per_block <- ceiling(n_snp / n_blocks)
  G <- matrix(0L, nrow = n_ind, ncol = n_snp)
  maf <- numeric(n_snp)
  pos <- integer(n_snp)

  snp_idx <- 1L
  for (b in seq_len(n_blocks)) {
    start <- snp_idx
    end <- min(start + snps_per_block - 1L, n_snp)
    if (start > n_snp) break
    n_s <- end - start + 1L

    # Population-specific MAFs
    block_maf1 <- runif(1, maf_min, maf_max)
    if (pop_structure) {
      block_maf2 <- pmin(pmax(block_maf1 + rnorm(1, 0, 0.10), maf_min), maf_max)
    } else {
      block_maf2 <- block_maf1
    }
    snp_maf1 <- pmin(pmax(block_maf1 + rnorm(n_s, 0, 0.05), maf_min), maf_max)
    snp_maf2 <- pmin(pmax(block_maf2 + rnorm(n_s, 0, 0.05), maf_min), maf_max)

    # Shared correlated normal haplotypes (same LD structure for both pops)
    n_hap_needed <- 2L * max(n_ind, n_ind)
    Z <- matrix(0, nrow = n_hap_needed, ncol = n_s)
    Z[, 1L] <- rnorm(n_hap_needed)
    if (n_s > 1L) {
      for (j in 2:n_s) {
        Z[, j] <- rho * Z[, j - 1L] + innov_sd * rnorm(n_hap_needed)
      }
    }

    # Split individuals between pop 1 and pop 2
    n_ind1 <- ceiling(n_ind / 2)
    n_ind2 <- n_ind - n_ind1

    # Pop 1 haplotypes
    H1 <- threshold_haplotypes(Z[seq_len(2L * n_ind1), , drop = FALSE], snp_maf1, 2L * n_ind1)
    # Pop 2 haplotypes
    H2 <- threshold_haplotypes(Z[(2L * n_ind1 + 1L):(2L * n_ind1 + 2L * n_ind2), , drop = FALSE],
                               snp_maf2, 2L * n_ind2)

    # Combine: each individual gets 2 haplotypes from their own population
    G_block <- matrix(0L, nrow = n_ind, ncol = n_s)
    G_block[seq_len(n_ind1), ] <- H1[seq_len(n_ind1), , drop = FALSE] +
                                  H1[(n_ind1 + 1L):(2L * n_ind1), , drop = FALSE]
    G_block[(n_ind1 + 1L):n_ind, ] <- H2[seq_len(n_ind2), , drop = FALSE] +
                                      H2[(n_ind2 + 1L):(2L * n_ind2), , drop = FALSE]

    G[, start:end] <- G_block
    maf[start:end] <- colMeans(G_block, na.rm = TRUE) / 2.0
    block_width <- max(n_s * 1000L, floor(50000000L / n_blocks))
    pos[start:end] <- (b - 1L) * block_width + sort(sample.int(block_width, n_s, replace = FALSE))

    snp_idx <- end + 1L
  }

  list(G = G, maf = maf, pos = pos)
}

add_missingness <- function(G, maf, missingness_rate, missingness_sample_rate, seed) {
  if (missingness_rate <= 0 && missingness_sample_rate <= 0) return(G)
  set.seed(seed)
  n_ind <- nrow(G)
  n_snp <- ncol(G)

  # Per-sample missingness rate: most samples low, a small "poor quality" tail.
  # Drawn from a truncated normal centred on missingness_rate and capped so that
  # --mind 0.02 removes only the genuinely poor samples, not half the cohort.
  sample_cap <- 0.02          # cap for normal-quality samples
  poor_cap <- 0.03            # cap for poor-quality samples
  poor_frac <- 0.03           # fraction of samples that are poor quality

  sample_miss_rate <- rnorm(n_ind, mean = missingness_rate, sd = missingness_rate * 0.5)
  sample_miss_rate <- pmax(sample_miss_rate, 0.0005)
  sample_miss_rate <- pmin(sample_miss_rate, sample_cap)

  # Poor-quality tail: 1-5% of samples with deliberately higher missingness
  n_poor <- max(1L, round(n_ind * poor_frac))
  poor_idx <- sample(seq_len(n_ind), size = n_poor, replace = FALSE)
  sample_miss_rate[poor_idx] <- runif(n_poor, min = sample_cap, max = poor_cap)

  # SNP-level factor: rare variants missing more often
  snp_miss_factor <- pmax(0.01, 1.0 + (0.05 - pmin(maf, 0.05)) * 10)

  miss_prob <- matrix(sample_miss_rate * snp_miss_factor,
                      nrow = n_ind, ncol = n_snp, byrow = TRUE)
  miss_prob <- pmin(miss_prob, 0.9)

  miss <- matrix(runif(n_ind * n_snp) < miss_prob, nrow = n_ind, ncol = n_snp)
  G[miss] <- NA

  # Report per-sample missingness quantiles before QC
  samp_miss <- rowMeans(is.na(G))
  cat(sprintf("  Per-sample missingness: mean=%.4f  median=%.4f  p90=%.4f  p99=%.4f  max=%.4f\n",
              mean(samp_miss), median(samp_miss),
              quantile(samp_miss, 0.90), quantile(samp_miss, 0.99), max(samp_miss)))
  cat(sprintf("  Samples with missingness > %.2f%%: %d / %d (%.1f%%)\n",
              sample_cap * 100, sum(samp_miss > sample_cap), n_ind,
              100 * mean(samp_miss > sample_cap)))

  G
}

add_relatedness <- function(G, relatedness_rate, seed) {
  if (relatedness_rate <= 0 || nrow(G) < 10) return(G)
  set.seed(seed)
  n_ind <- nrow(G)
  n_pairs <- max(1L, floor(n_ind * relatedness_rate / 2))

  # Duplicate pairs: identical genotypes (KING PI_HAT ~ 1)
  dup_idx <- sample(seq_len(n_ind), size = 2 * n_pairs, replace = FALSE)
  for (k in seq_len(n_pairs)) {
    src <- dup_idx[2 * k - 1L]
    dst <- dup_idx[2 * k]
    G[dst, ] <- G[src, ]
  }
  G
}

make_sex <- function(n_ind, sex_error, seed) {
  set.seed(seed)
  sex <- sample(c(1L, 2L), n_ind, replace = TRUE)  # 1 = male, 2 = female
  # Missing sex
  miss_sex <- runif(n_ind) < sex_error * 0.5
  sex[miss_sex] <- 0L
  # Misclassified sex
  mis_sex <- runif(n_ind) < sex_error * 0.5
  sex[mis_sex] <- ifelse(sex[mis_sex] == 1L, 2L, 1L)
  sex[mis_sex & miss_sex] <- 0L
  sex
}

# ---- Phenotype simulation ----

simulate_phenotype <- function(G, maf, n_ind, n_causal, h2, binary, prevalence,
                                sex, age, pop_structure, seed, covariates = NULL) {
  set.seed(seed)

  # Select causal SNPs from common variants
  common <- which(maf >= 0.05 & !is.na(maf))
  if (length(common) < n_causal) common <- seq_len(ncol(G))
  causal_idx <- sample(common, size = min(n_causal, length(common)), replace = FALSE)

  # Mixture effect sizes (SBayesR-like): mostly small, some medium, few large
  n_c <- length(causal_idx)
  comp <- sample(c(1L, 2L, 3L), n_c, replace = TRUE,
                 prob = c(0.60, 0.30, 0.10))
  sigma_vec <- c(0, 0.01, 0.1, 1.0)
  effects <- numeric(n_c)
  for (cidx in seq_len(n_c)) {
    if (comp[cidx] > 0L) {
      effects[cidx] <- rnorm(1, 0, sigma_vec[comp[cidx] + 1L])
    }
  }

  # Standardize genotypes (mean impute missing)
  G_sub <- matrix(as.numeric(G[, causal_idx, drop = FALSE]), nrow = n_ind, ncol = n_c)
  for (j in seq_len(n_c)) {
    col <- G_sub[, j]
    m <- mean(col, na.rm = TRUE)
    col[is.na(col)] <- m
    s <- sd(col)
    if (is.na(s) || s == 0) s <- 1
    G_sub[, j] <- (col - m) / s
  }

  # Genetic value
  g <- as.numeric(G_sub %*% effects)
  g_var <- var(g)

  # Environmental variance to achieve target h2
  e_var <- g_var * (1.0 - h2) / h2
  e <- rnorm(n_ind, 0, sqrt(max(e_var, 1e-8)))

  # Covariate effects
  cov_effect <- rep(0, n_ind)
  if (!is.null(covariates)) {
    for (cn in colnames(covariates)) {
      if (cn %in% c("sex", "age")) next
      b <- rnorm(1, 0, 0.1)
      cov_effect <- cov_effect + b * scale(covariates[[cn]])[, 1]
    }
  }
  # Sex effect
  if (!is.null(covariates) && "sex" %in% colnames(covariates)) {
    cov_effect <- cov_effect + 0.2 * as.numeric(covariates$sex == 2L)
  }
  # Age effect
  if (!is.null(covariates) && "age" %in% colnames(covariates)) {
    cov_effect <- cov_effect + 0.02 * scale(covariates$age)[, 1]
  }

  liability <- g + e + cov_effect

  # Realized SNP heritability (Var(G) / Var(liability)) — may differ from target h2
  # because covariates add variance on top of g + e.
  realized_h2 <- var(g) / max(var(liability), 1e-12)

  if (binary) {
    thr <- qnorm(1 - prevalence)
    y_bin <- as.integer(liability > thr)
    pheno <- data.frame(pheno = y_bin, stringsAsFactors = FALSE)
  } else {
    y <- liability
    pheno <- data.frame(pheno = round(y, 6), stringsAsFactors = FALSE)
  }

  causal_df <- data.frame(
    snp_id = paste0("snp_", causal_idx),
    chr = rep(1L, n_c),  # placeholder; updated by caller if multi-chr
    effect = round(effects, 6),
    stringsAsFactors = FALSE
  )

  list(pheno = pheno, causal = causal_df, g = g, liability = liability,
       causal_idx = causal_idx, realized_h2 = realized_h2)
}

# ---- Biochemical panel (existing, updated for new G format) ----

simulate_biochem_panel <- function(G, maf, n_ind, n_snp, n_causal, h2, sex, age, seed) {
  set.seed(seed + 10L)
  common <- which(maf >= 0.05 & !is.na(maf))
  if (length(common) < n_causal) common <- seq_len(n_snp)

  sex_c <- sex - mean(sex)
  age_c <- scale(age)[, 1]
  causal_list <- list()

  z_genetic <- function(name, shared_idx = NULL) {
    if (!is.null(shared_idx) && length(shared_idx) < n_causal) {
      pool <- setdiff(common, shared_idx)
      extra <- sample(pool, size = n_causal - length(shared_idx), replace = FALSE)
      idx <- c(shared_idx, extra)
    } else {
      idx <- sample(common, size = min(n_causal, length(common)), replace = FALSE)
    }
    eff <- rnorm(length(idx), 0, 0.2)
    G_sub <- matrix(as.numeric(G[, idx, drop = FALSE]), nrow = n_ind, ncol = length(idx))
    for (j in seq_len(ncol(G_sub))) {
      col <- G_sub[, j]
      m <- mean(col, na.rm = TRUE)
      col[is.na(col)] <- m
      s <- sd(col)
      if (is.na(s) || s == 0) s <- 1
      G_sub[, j] <- (col - m) / s
    }
    g <- as.numeric(G_sub %*% eff)
    causal_list[[length(causal_list) + 1L]] <<- data.frame(
      trait = name,
      snp_id = paste0("snp_", idx),
      effect = round(eff, 6),
      stringsAsFactors = FALSE
    )
    (g - mean(g)) / sd(g)
  }

  make_trait <- function(g_z, mean_val, sd_val, env_z = NULL, min_val = NULL) {
    e <- if (is.null(env_z)) rnorm(n_ind) else env_z
    e <- (e - mean(e)) / sd(e)
    z <- sqrt(h2) * g_z + sqrt(max(1e-6, 1.0 - h2)) * e
    vals <- mean_val + sd_val * z
    if (!is.null(min_val)) vals <- pmax(vals, min_val)
    vals
  }

  n_shared <- max(5L, n_causal %/% 3L)
  gly_shared <- sample(common, size = min(n_shared, length(common)), replace = FALSE)
  lip_shared <- sample(common, size = min(n_shared, length(common)), replace = FALSE)
  bp_shared <- sample(common, size = min(n_shared, length(common)), replace = FALSE)

  bmi <- make_trait(z_genetic("BMI"), 26.0, 4.3, rnorm(n_ind) + 0.15 * age_c, min_val = 15.0)
  bmi_z <- scale(bmi)[, 1]

  fpg <- make_trait(z_genetic("FPG", gly_shared), 101.0, 22.0, rnorm(n_ind) + 0.25 * bmi_z + 0.20 * age_c, min_val = 60.0)
  fpg_z <- scale(fpg)[, 1]

  hba1c <- make_trait(z_genetic("HbA1c", gly_shared), 5.75, 0.95, 0.65 * fpg_z + 0.60 * rnorm(n_ind) + 0.12 * age_c, min_val = 3.8)
  ogtt <- make_trait(z_genetic("OGTT_2hr", gly_shared), 134.0, 44.0, 0.60 * fpg_z + 0.65 * rnorm(n_ind) + 0.15 * age_c, min_val = 65.0)
  insulin <- make_trait(z_genetic("Fasting_Insulin", gly_shared), 11.5, 5.5, 0.45 * bmi_z + 0.35 * fpg_z + 0.65 * rnorm(n_ind), min_val = 2.0)

  is_t2d <- (fpg >= 126.0) | (ogtt >= 200.0) | (hba1c >= 6.5)
  is_igt <- (!is_t2d) & (ogtt >= 140.0) & (ogtt < 200.0)
  is_ifg <- (!is_t2d) & (!is_igt) & (fpg >= 110.0) & (fpg < 126.0)
  who_class <- rep(1L, n_ind)
  who_class[is_ifg] <- 2L
  who_class[is_igt] <- 3L
  who_class[is_t2d] <- 4L

  who_bin <- rep("NA", n_ind)
  who_bin[who_class == 1L] <- "1"
  who_bin[who_class == 4L] <- "2"

  tg <- make_trait(z_genetic("Triglycerides", lip_shared), 145.0, 58.0, 0.30 * bmi_z + 0.25 * fpg_z + rnorm(n_ind, 0, 0.85), min_val = 40.0)
  hdl <- make_trait(z_genetic("HDL", lip_shared), 48.0, 11.5, -0.30 * bmi_z - 0.35 * sex_c + rnorm(n_ind, 0, 0.85), min_val = 20.0)
  ldl <- make_trait(z_genetic("LDL", lip_shared), 116.0, 32.0, 0.18 * age_c + 0.15 * bmi_z + rnorm(n_ind, 0, 0.90), min_val = 35.0)
  tc <- ldl + hdl + tg / 5.0 + make_trait(z_genetic("Total_Cholesterol", lip_shared), 0.0, 6.0)

  sbp <- make_trait(z_genetic("SBP", bp_shared), 124.0, 16.0, 0.32 * age_c + 0.25 * bmi_z + rnorm(n_ind, 0, 0.85), min_val = 85.0)
  sbp_z <- scale(sbp)[, 1]
  dbp <- make_trait(z_genetic("DBP", bp_shared), 78.0, 10.0, 0.65 * sbp_z + 0.20 * bmi_z + rnorm(n_ind, 0, 0.65), min_val = 50.0)

  uric <- make_trait(z_genetic("Uric_Acid"), 5.4, 1.3, 0.45 * sex_c + 0.25 * bmi_z + rnorm(n_ind, 0, 0.80), min_val = 2.0)
  creat <- make_trait(z_genetic("Creatinine"), 0.92, 0.20, 0.45 * sex_c + 0.20 * age_c + rnorm(n_ind, 0, 0.80), min_val = 0.4)

  sgpt <- make_trait(z_genetic("SGPT_ALT"), 28.0, 12.0, 0.25 * bmi_z + 0.20 * sex_c + rnorm(n_ind, 0, 0.85), min_val = 7.0)
  sgpt_z <- scale(sgpt)[, 1]
  sgot <- make_trait(z_genetic("SGOT_AST"), 26.0, 9.5, 0.65 * sgpt_z + rnorm(n_ind, 0, 0.70), min_val = 8.0)
  alp <- make_trait(z_genetic("ALP"), 78.0, 21.0, 0.15 * age_c + rnorm(n_ind, 0, 0.90), min_val = 25.0)

  hb <- make_trait(z_genetic("Hemoglobin"), 13.8, 1.4, 0.65 * sex_c + rnorm(n_ind, 0, 0.75), min_val = 8.0)
  hb_z <- scale(hb)[, 1]
  hct <- make_trait(z_genetic("Hematocrit"), 41.4, 4.1, 0.90 * hb_z + rnorm(n_ind, 0, 0.35), min_val = 24.0)
  plt_ct <- make_trait(z_genetic("Platelets"), 255.0, 58.0, -0.15 * sex_c + rnorm(n_ind, 0, 0.95), min_val = 80.0)

  pheno_df <- data.frame(
    T2D_WHO_BIN = who_bin,
    T2D_WHO_CLASS = who_class,
    FPG = round(fpg, 4),
    HbA1c = round(hba1c, 4),
    Triglycerides = round(tg, 4),
    HDL = round(hdl, 4),
    SBP = round(sbp, 4),
    DBP = round(dbp, 4),
    Fasting_Insulin = round(insulin, 4),
    LDL = round(ldl, 4),
    Total_Cholesterol = round(tc, 4),
    OGTT_2hr = round(ogtt, 4),
    Uric_Acid = round(uric, 4),
    Creatinine = round(creat, 4),
    SGPT_ALT = round(sgpt, 4),
    SGOT_AST = round(sgot, 4),
    ALP = round(alp, 4),
    Hemoglobin = round(hb, 4),
    Hematocrit = round(hct, 4),
    Platelets = round(plt_ct, 4),
    BMI = round(bmi, 4),
    stringsAsFactors = FALSE
  )
  causal_df <- do.call(rbind, causal_list)
  list(pheno = pheno_df, causal = causal_df)
}

# ---- Main ----

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  out <- opts$out
  out_dir <- dirname(out)
  if (nzchar(out_dir) && !dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  cat(sprintf("Simulating %d individuals x %d SNPs across %d chromosome(s) (seed=%d)...\n",
              opts$n_ind, opts$n_snp, opts$n_chr, opts$seed))

  n_per_chr <- ceiling(opts$n_snp / opts$n_chr)

  # ---- Simulate discovery genotypes ----
  G_list <- vector("list", opts$n_chr)
  bim_list <- vector("list", opts$n_chr)
  chrom_vec <- integer(opts$n_snp)
  pos_vec <- integer(opts$n_snp)

  snp_offset <- 1L
  for (chr in seq_len(opts$n_chr)) {
    n_s <- if (chr < opts$n_chr) n_per_chr else (opts$n_snp - snp_offset + 1L)
    if (n_s <= 0) next
    result <- simulate_chromosome(
      n_ind = opts$n_ind,
      n_snp = n_s,
      n_blocks = opts$n_blocks_chr,
      maf_min = opts$maf_min,
      maf_max = opts$maf_max,
      pop_structure = opts$pop_structure,
      seed = opts$seed + chr * 1000
    )
    G_list[[chr]] <- result$G
    bim_list[[chr]] <- data.frame(
      chr = chr,
      snp_id = paste0("chr", chr, "_snp_", seq_len(n_s)),
      cm = 0,
      pos = result$pos,
      a1 = "A",
      a2 = "a",
      stringsAsFactors = FALSE
    )
    chrom_vec[snp_offset:(snp_offset + n_s - 1L)] <- chr
    pos_vec[snp_offset:(snp_offset + n_s - 1L)] <- result$pos
    snp_offset <- snp_offset + n_s
  }

  G <- do.call(cbind, G_list)
  bim <- do.call(rbind, bim_list)
  bim$maf <- colMeans(G, na.rm = TRUE) / 2.0

  # Add missingness
  cat("Adding genotype missingness...\n")
  G <- add_missingness(G, bim$maf, opts$missingness, opts$missingness_sample, opts$seed + 99999)

  # Add relatedness
  if (opts$relatedness > 0) {
    cat("Adding relatedness...\n")
    G <- add_relatedness(G, opts$relatedness, opts$seed + 88888)
  }

  # Sex
  sex <- make_sex(opts$n_ind, opts$sex_error, opts$seed + 77777)
  age <- round(rnorm(opts$n_ind, 50, 10), 2)

  # ---- Simulate phenotypes ----
  if (opts$biochem) {
    cat(sprintf("Simulating 21-phenotype biochemistry panel (h2=%.2f, %d causal SNPs/trait)...\n",
                opts$h2, opts$n_causal))
    panel <- simulate_biochem_panel(G, bim$maf, opts$n_ind, opts$n_snp, opts$n_causal,
                                    opts$h2, sex, age, opts$seed)
    pheno_out <- cbind(
      data.frame(FID = paste0("fam_", seq(0L, opts$n_ind - 1L)),
                 IID = paste0("ind_", seq(0L, opts$n_ind - 1L))),
      panel$pheno
    )
    write_fast_table(pheno_out, paste0(out, ".pheno"), col_names = TRUE)

    covar_out <- cbind(
      data.frame(FID = paste0("fam_", seq(0L, opts$n_ind - 1L)),
                 IID = paste0("ind_", seq(0L, opts$n_ind - 1L))),
      data.frame(sex = sex, age = age)
    )
    write_fast_table(covar_out, paste0(out, ".covar"), col_names = TRUE)
    write_fast_table(panel$causal, paste0(out, ".causal"), col_names = TRUE)

    # Write genotypes with missing phenotype placeholder
    write_plink(out, G, bim$chr, bim$pos, opts$n_ind, opts$n_snp, sex, rep(-9L, opts$n_ind))

    cat(sprintf("\nDone. Files written with prefix '%s':\n", out))
    cat(sprintf("  %s.bed / .bim / .fam   (PLINK genotypes)\n", out))
    cat(sprintf("  %s.pheno               (21 phenotypes)\n", out))
    cat(sprintf("  %s.covar               (covariates: sex, age)\n", out))
    cat(sprintf("  %s.causal              (causal SNP effects per trait)\n", out))
  } else {
    if (opts$binary) {
      cat(sprintf("Simulating binary trait (liability threshold, prevalence=%.2f, h2=%.2f, %d causal SNPs)...\n",
                  opts$prevalence, opts$h2, opts$n_causal))
    } else {
      cat(sprintf("Simulating quantitative phenotype (h2=%.2f, %d causal SNPs)...\n",
                  opts$h2, opts$n_causal))
    }

    covariates <- data.frame(sex = sex, age = age)
    result <- simulate_phenotype(G, bim$maf, opts$n_ind, opts$n_causal, opts$h2,
                                 opts$binary, opts$prevalence, sex, age,
                                 opts$pop_structure, opts$seed + 1L, covariates)

    pheno_out <- cbind(
      data.frame(FID = paste0("fam_", seq(0L, opts$n_ind - 1L)),
                 IID = paste0("ind_", seq(0L, opts$n_ind - 1L))),
      result$pheno
    )
    write_fast_table(pheno_out, paste0(out, ".pheno"), col_names = TRUE)

    covar_out <- cbind(
      data.frame(FID = paste0("fam_", seq(0L, opts$n_ind - 1L)),
                 IID = paste0("ind_", seq(0L, opts$n_ind - 1L))),
      covariates
    )
    write_fast_table(covar_out, paste0(out, ".covar"), col_names = TRUE)

    causal_df <- result$causal
    causal_df$chr <- bim$chr[as.integer(sub("snp_", "", causal_df$snp_id))]
    write_fast_table(causal_df, paste0(out, ".causal"), col_names = TRUE)

    write_plink(out, G, bim$chr, bim$pos, opts$n_ind, opts$n_snp, sex, result$pheno$pheno)

    cat(sprintf("\nDone. Files written with prefix '%s':\n", out))
    cat(sprintf("  %s.bed / .bim / .fam   (PLINK genotypes)\n", out))
    cat(sprintf("  %s.pheno               (phenotype)\n", out))
    cat(sprintf("  %s.covar               (covariates: sex, age)\n", out))
    cat(sprintf("  %s.causal              (causal SNP effects)\n", out))
    if (opts$binary) {
      n_cases <- sum(result$pheno$pheno == 1)
      n_ctrls <- sum(result$pheno$pheno == 0)
      cat(sprintf("  Cases: %d, Controls: %d (prevalence=%.2f)\n", n_cases, n_ctrls, opts$prevalence))
    }
    if (!is.null(result$realized_h2)) {
      cat(sprintf("  Realized SNP h2 = %.4f  (target h2 = %.2f)\n",
                  result$realized_h2, opts$h2))
    }
    sim_log <- paste0(out, ".sim.log")
    sim_log_df <- data.frame(
      seed = opts$seed,
      n_ind = opts$n_ind,
      n_snp = opts$n_snp,
      n_chr = opts$n_chr,
      n_blocks_chr = opts$n_blocks_chr,
      n_causal = opts$n_causal,
      h2_target = opts$h2,
      h2_realized = if (!is.null(result$realized_h2)) result$realized_h2 else NA_real_,
      binary = opts$binary,
      prevalence = opts$prevalence,
      missingness = opts$missingness,
      missingness_sample = opts$missingness_sample,
      relatedness = opts$relatedness,
      pop_structure = opts$pop_structure,
      sex_error = opts$sex_error,
      target = opts$target,
      target_ind = opts$target_ind,
      stringsAsFactors = FALSE
    )
    write_fast_table(sim_log_df, sim_log, col_names = TRUE)
    cat(sprintf("  %s.sim.log             (simulation parameters + realized h2)\n", sim_log))
    cat("\nExample usage:\n")
    cat(sprintf("  bash scripts/02_plink_qc.sh %s.bed\n", out))
    cat(sprintf("  bash scripts/03_plink_gwas.sh %s_qc --pheno %s.pheno --covar %s.covar --covar-name sex,age\n", out, out, out))
  }

  # ---- Independent target cohort ----
  if (opts$target) {
    cat(sprintf("\nSimulating independent target cohort (%d individuals)...\n", opts$target_ind))
    target_prefix <- paste0(out, "_target")

    # Simulate target genotypes with same parameters, different seed
    G_list_t <- vector("list", opts$n_chr)
    bim_list_t <- vector("list", opts$n_chr)
    snp_offset <- 1L
    for (chr in seq_len(opts$n_chr)) {
      n_s <- if (chr < opts$n_chr) n_per_chr else (opts$n_snp - snp_offset + 1L)
      if (n_s <= 0) next
      result_t <- simulate_chromosome(
        n_ind = opts$target_ind,
        n_snp = n_s,
        n_blocks = opts$n_blocks_chr,
        maf_min = opts$maf_min,
        maf_max = opts$maf_max,
        pop_structure = opts$pop_structure,
        seed = opts$seed + 50000 + chr * 1000
      )
      G_list_t[[chr]] <- result_t$G
      bim_list_t[[chr]] <- data.frame(
        chr = chr,
        snp_id = paste0("chr", chr, "_snp_", seq_len(n_s)),
        cm = 0,
        pos = result_t$pos,
        a1 = "A",
        a2 = "a",
        stringsAsFactors = FALSE
      )
      snp_offset <- snp_offset + n_s
    }
    G_t <- do.call(cbind, G_list_t)
    bim_t <- do.call(rbind, bim_list_t)
    bim_t$maf <- colMeans(G_t, na.rm = TRUE) / 2.0

    G_t <- add_missingness(G_t, bim_t$maf, opts$missingness, opts$missingness_sample, opts$seed + 99998)
    if (opts$relatedness > 0) {
      G_t <- add_relatedness(G_t, opts$relatedness, opts$seed + 88887)
    }
    sex_t <- make_sex(opts$target_ind, opts$sex_error, opts$seed + 77776)
    age_t <- round(rnorm(opts$target_ind, 50, 10), 2)

    # Target phenotype: reuse the discovery causal SNPs/effects (same trait
    # architecture, independent genotypes and noise) so out-of-sample PRS
    # evaluation is meaningful. Biochem mode has no single trait, so it
    # falls back to a freshly drawn architecture.
    set.seed(opts$seed + 2L)
    if (!opts$biochem && exists("result", inherits = FALSE) &&
        !is.null(result$causal_idx) && !is.null(result$causal$effect)) {
      causal_idx <- result$causal_idx
      effects <- result$causal$effect
      n_c <- length(causal_idx)
    } else {
      common <- which(bim_t$maf >= 0.05 & !is.na(bim_t$maf))
      if (length(common) < opts$n_causal) common <- seq_len(ncol(G_t))
      causal_idx <- sample(common, size = min(opts$n_causal, length(common)), replace = FALSE)
      n_c <- length(causal_idx)
      comp <- sample(c(1L, 2L, 3L), n_c, replace = TRUE,
                     prob = c(0.60, 0.30, 0.10))
      sigma_vec <- c(0, 0.01, 0.1, 1.0)
      effects <- numeric(n_c)
      for (cidx in seq_len(n_c)) {
        if (comp[cidx] > 0L) effects[cidx] <- rnorm(1, 0, sigma_vec[comp[cidx] + 1L])
      }
    }

    G_sub <- matrix(as.numeric(G_t[, causal_idx, drop = FALSE]), nrow = opts$target_ind, ncol = n_c)
    for (j in seq_len(n_c)) {
      col <- G_sub[, j]
      m <- mean(col, na.rm = TRUE)
      col[is.na(col)] <- m
      s <- sd(col)
      if (is.na(s) || s == 0) s <- 1
      G_sub[, j] <- (col - m) / s
    }
    g_t <- as.numeric(G_sub %*% effects)
    e_var_t <- var(g_t) * (1.0 - opts$h2) / opts$h2
    e_t <- rnorm(opts$target_ind, 0, sqrt(max(e_var_t, 1e-8)))
    cov_effect_t <- 0.2 * as.numeric(sex_t == 2L) + 0.02 * scale(age_t)[, 1]
    liability_t <- g_t + e_t + cov_effect_t

    if (opts$binary) {
      thr <- qnorm(1 - opts$prevalence)
      y_t <- as.integer(liability_t > thr)
    } else {
      y_t <- liability_t
    }

    pheno_t <- cbind(
      data.frame(FID = paste0("fam_t_", seq(0L, opts$target_ind - 1L)),
                 IID = paste0("ind_t_", seq(0L, opts$target_ind - 1L))),
      data.frame(pheno = y_t)
    )
    write_fast_table(pheno_t, paste0(target_prefix, ".pheno"), col_names = TRUE)

    covar_t <- cbind(
      data.frame(FID = paste0("fam_t_", seq(0L, opts$target_ind - 1L)),
                 IID = paste0("ind_t_", seq(0L, opts$target_ind - 1L))),
      data.frame(sex = sex_t, age = age_t)
    )
    write_fast_table(covar_t, paste0(target_prefix, ".covar"), col_names = TRUE)

    write_plink(target_prefix, G_t, bim_t$chr, bim_t$pos, opts$target_ind, opts$n_snp, sex_t, rep(-9L, opts$target_ind), id_prefix = "t_")

    cat(sprintf("  Target files written with prefix '%s':\n", target_prefix))
    cat(sprintf("    %s.bed / .bim / .fam\n", target_prefix))
    cat(sprintf("    %s.pheno\n", target_prefix))
    cat(sprintf("    %s.covar\n", target_prefix))
  }

  cat("\nSimulation complete.\n")
}

main()