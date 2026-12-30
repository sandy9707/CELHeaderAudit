#!/usr/bin/env Rscript
# run_doppelgangr_benchmark.R — Expression-Only Head-to-Head Benchmark
# Compares Bioconductor doppelgangR (ComBat + atanh skew-t outlierFinder) and
# within-cohort gene-wise z-scoring across pairwise GEO expression matrices.
#
# Usage:
#   Rscript run_doppelgangr_benchmark.R <geo_expr_Noncorrected.tsv> <geo_clin_Noncorrected.tsv> <out_dir> [workers]
#
# Note: Sets OPENBLAS_NUM_THREADS=1 / OMP_NUM_THREADS=1 to prevent nested BLAS contention
# during parallel skew-t MLE fits (`sn::st.mle`).
#
# License: MIT

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(Biobase)
  library(BiocParallel)
  library(doppelgangR)
  library(sva)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript run_doppelgangr_benchmark.R <geo_expr_Noncorrected.tsv> <geo_clin_Noncorrected.tsv> <out_dir> [workers]")
}

expr_path <- args[1]
clin_path <- args[2]
out_dir   <- args[3]
n_workers <- if (length(args) >= 4) as.integer(args[4]) else 4L
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clin <- read.delim(clin_path, stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = "")
clin$series_base <- sub("_.*$", "", as.character(clin$Series_matrix_accession))
rownames(clin) <- clin$Sample_geo_accession

expr_df <- read.delim(expr_path, stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = "")
gsm_cols <- grep("^GSM", colnames(expr_df), value = TRUE)
expr_mat <- as.matrix(expr_df[, gsm_cols, drop = FALSE])
storage.mode(expr_mat) <- "double"
rownames(expr_mat) <- make.unique(as.character(expr_df[[1]]))
expr_mat <- expr_mat[rowSums(!is.finite(expr_mat)) == 0, , drop = FALSE]

series_list <- sort(unique(clin[colnames(expr_mat), "series_base"]))
esets_all <- lapply(series_list, function(s) {
  gsms <- colnames(expr_mat)[clin[colnames(expr_mat), "series_base"] == s]
  ExpressionSet(assayData = expr_mat[, gsms, drop = FALSE])
})
names(esets_all) <- series_list

zscale_mat <- function(M) {
  mu <- rowMeans(M)
  sd_v <- apply(M, 1, sd)
  kp <- is.finite(sd_v) & (sd_v > 1e-12)
  (M[kp, , drop = FALSE] - mu[kp]) / sd_v[kp]
}
z_all <- lapply(esets_all, function(e) zscale_mat(exprs(e)))

canon_key <- function(a, b) ifelse(a < b, paste0(a, "|", b), paste0(b, "|", a))

run_outlier_finder <- function(cmat, s1, s2, bonf_probs = c(0.5, 0.05)) {
  rownames(cmat) <- paste0(s1, ":", rownames(cmat))
  colnames(cmat) <- paste0(s2, ":", colnames(cmat))
  cmat_safe <- pmax(pmin(cmat, 1 - 1e-12), -1 + 1e-12)
  of05 <- outlierFinder(cmat_safe, bonf.prob = 0.5, transFun = atanh, tail = "upper")
  stfit <- of05$stfit
  trans_mat <- atanh(cmat_safe)
  znum <- na.omit(as.numeric(trans_mat))
  res <- list()
  for (bp in bonf_probs) {
    raw_prob <- bp / length(znum)
    z_cut <- doppelgangR:::qst(
      p = 1 - raw_prob,
      location = stfit$dp["location"], scale = stfit$dp["scale"],
      shape = stfit$dp["shape"], df = stfit$dp["df"]
    )
    idx <- which(trans_mat > z_cut, arr.ind = TRUE)
    if (nrow(idx) > 0) {
      g1 <- sub("^[^:]+:", "", rownames(cmat)[idx[, 1]])
      g2 <- sub("^[^:]+:", "", colnames(cmat)[idx[, 2]])
      df <- data.frame(
        series1 = rep(s1, nrow(idx)), gsm1 = g1,
        series2 = rep(s2, nrow(idx)), gsm2 = g2,
        similarity = as.numeric(cmat[idx]),
        pair_key = canon_key(g1, g2),
        r_cut = rep(as.numeric(tanh(z_cut)), nrow(idx)),
        stringsAsFactors = FALSE
      )
      df <- df[!duplicated(df$pair_key), , drop = FALSE]
    } else {
      df <- data.frame(
        series1 = character(), gsm1 = character(), series2 = character(), gsm2 = character(),
        similarity = numeric(), pair_key = character(), r_cut = numeric(), stringsAsFactors = FALSE
      )
    }
    res[[as.character(bp)]] <- list(df = df, r_cut = as.numeric(tanh(z_cut)))
  }
  res
}

pairs_idx <- combn(seq_along(series_list), 2, simplify = FALSE)
cat(sprintf("Benchmarking %d cross-cohort pairs across %d cohorts...\n", length(pairs_idx), length(series_list)))

eval_pair <- function(k) {
  ij <- pairs_idx[[k]]
  s1 <- series_list[ij[1]]; s2 <- series_list[ij[2]]
  e1 <- esets_all[[s1]]; e2 <- esets_all[[s2]]
  v1 <- apply(exprs(e1), 1, var); v2 <- apply(exprs(e2), 1, var)
  kp <- is.finite(v1) & is.finite(v2) & v1 > 1e-12 & v2 > 1e-12
  e1c <- e1[kp, ]; e2c <- e2[kp, ]

  cm_cb <- suppressMessages(corFinder(list(A = e1c, B = e2c), use.ComBat = TRUE, method = "pearson"))
  rownames(cm_cb) <- colnames(e1c); colnames(cm_cb) <- colnames(e2c)

  z1 <- z_all[[s1]]; z2 <- z_all[[s2]]
  cc <- intersect(rownames(z1), rownames(z2))
  cm_gz <- cor(z1[cc, , drop = FALSE], z2[cc, , drop = FALSE], method = "pearson")

  cb_res <- tryCatch(run_outlier_finder(cm_cb, s1, s2), error = function(e) NULL)
  gz_res <- tryCatch(run_outlier_finder(cm_gz, s1, s2), error = function(e) NULL)
  saveRDS(list(s1 = s1, s2 = s2, cb = cb_res, gz = gz_res),
          file.path(out_dir, sprintf("pair_%03d_%s__%s.rds", k, s1, s2)), compress = FALSE)
  c(k = k, cb_ok = !is.null(cb_res), gz_ok = !is.null(gz_res))
}

out_stat <- bplapply(seq_along(pairs_idx), eval_pair, BPPARAM = MulticoreParam(workers = n_workers))
cat("Completed pairwise benchmark. Results written to:", out_dir, "\n")
