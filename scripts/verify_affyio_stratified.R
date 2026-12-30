#!/usr/bin/env Rscript
# verify_affyio_stratified.R — Full-Chip Affymetrix CEL Probe Verification (Bioconductor affyio)
#
# Usage:
#   Rscript verify_affyio_stratified.R <manifest.tsv> <cel_dir> <out_results.tsv>
#
# Input manifest.tsv columns: array_cluster_id, accession, gsm
# Verdicts:
#   1. BIT_IDENTICAL_CEL                       (decompressed SHA-256 identical)
#   2. PROBE_EXACT_IDENTICAL_DIFF_HEADER_OR_FMT (max_abs_mean_diff == 0, identical NPIXELS/MASKS/OUTLIERS)
#   3. PROBE_FLOAT32_ROUNDING_IDENTICAL_v3_v4  (max_abs_mean_diff < 0.01, identical NPIXELS/MASKS/OUTLIERS)
#   4. DIVERGENT                               (all other pairs)
#
# License: MIT

suppressPackageStartupMessages(library(affyio))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript verify_affyio_stratified.R <manifest.tsv> <cel_dir> <out_results.tsv>")
}

manifest_path <- args[1]
cel_dir       <- args[2]
out_path      <- args[3]

man <- read.delim(manifest_path, stringsAsFactors = FALSE)

get_decomp_sha <- function(gz_path) {
  cmd <- sprintf("gzip -dc %s | shasum -a 256 | awk '{print $1}'", shQuote(gz_path))
  trimws(system(cmd, intern = TRUE)[1])
}

mat_sig <- function(m) {
  if (is.null(m) || length(m) == 0) return("EMPTY")
  paste(as.integer(m), collapse = ",")
}

gsms <- unique(man$gsm)
cache <- list()
cat(sprintf("Loading %d full .CEL.gz files with affyio %s...\n", length(gsms), as.character(packageVersion("affyio"))))

for (g in gsms) {
  fp <- file.path(cel_dir, paste0(g, ".CEL.gz"))
  if (!file.exists(fp)) {
    warning("Missing CEL file: ", fp)
    next
  }
  cel <- read.celfile(fp)
  cache[[g]] <- list(
    n_probes  = length(cel$INTENSITY$MEAN),
    mean      = as.numeric(cel$INTENSITY$MEAN),
    stdvs     = as.numeric(cel$INTENSITY$STDEV),
    npix      = as.integer(cel$INTENSITY$NPIXELS),
    masks_sig = mat_sig(cel$MASKS),
    out_sig   = mat_sig(cel$OUTLIERS),
    cdf       = as.character(cel$HEADER$cdfName)[1],
    sha256    = get_decomp_sha(fp)
  )
}

cids <- unique(man$array_cluster_id)
res_rows <- list()
k <- 0

for (cid in cids) {
  sub <- man[man$array_cluster_id == cid, ]
  if (nrow(sub) < 2) next
  for (i in 1:(nrow(sub) - 1)) {
    for (j in (i + 1):nrow(sub)) {
      g1 <- sub$gsm[i]; g2 <- sub$gsm[j]
      a1 <- sub$accession[i]; a2 <- sub$accession[j]
      if (is.null(cache[[g1]]) || is.null(cache[[g2]])) next
      c1 <- cache[[g1]]; c2 <- cache[[g2]]
      same_len <- (c1$n_probes == c2$n_probes)
      if (same_len) {
        diff_m <- abs(c1$mean - c2$mean)
        max_mean_diff <- max(diff_m)
        pearson_r <- cor(c1$mean, c2$mean)
        npix_eq <- all(c1$npix == c2$npix)
      } else {
        max_mean_diff <- NA; pearson_r <- NA; npix_eq <- FALSE
      }
      mask_eq <- (c1$masks_sig == c2$masks_sig)
      out_eq  <- (c1$out_sig == c2$out_sig)
      sha_eq  <- (c1$sha256 == c2$sha256)
      verdict <- if (sha_eq) {
        "BIT_IDENTICAL_CEL"
      } else if (same_len && max_mean_diff == 0 && npix_eq && mask_eq && out_eq) {
        "PROBE_EXACT_IDENTICAL_DIFF_HEADER_OR_FMT"
      } else if (same_len && max_mean_diff < 0.01 && npix_eq && mask_eq && out_eq) {
        "PROBE_FLOAT32_ROUNDING_IDENTICAL_v3_v4"
      } else {
        "DIVERGENT"
      }
      k <- k + 1
      res_rows[[k]] <- data.frame(
        array_cluster_id = cid,
        series_1 = a1, gsm_1 = g1,
        series_2 = a2, gsm_2 = g2,
        cdf_1 = c1$cdf, cdf_2 = c2$cdf,
        n_probes = c1$n_probes,
        max_abs_mean_diff = signif(max_mean_diff, 6),
        probe_pearson_r = formatC(pearson_r, digits = 10, format = "f"),
        npixels_identical = as.integer(npix_eq),
        masks_identical = as.integer(mask_eq),
        outliers_identical = as.integer(out_eq),
        decompressed_sha256_equal = as.integer(sha_eq),
        verdict = verdict,
        stringsAsFactors = FALSE
      )
    }
  }
}

df_out <- do.call(rbind, res_rows)
write.table(df_out, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("Verified %d pairs across %d clusters.\n", nrow(df_out), length(unique(df_out$array_cluster_id))))
print(table(df_out$verdict))
