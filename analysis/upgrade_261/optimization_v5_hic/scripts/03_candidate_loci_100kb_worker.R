# 03_candidate_loci_100kb_worker.R
# Worker for one chromosome; called in parallel for chr2, chr7, chr10.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 03_candidate_loci_100kb_worker.R <chrom>")
ch <- args[1]

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
data.table::setDTthreads(2L)
dir.create("03_candidate_loci/tmp", showWarnings = FALSE)

ref <- load_refgene()
genes <- gene_table(ref)
cand <- genes[symbol %in% c("ITGB1", "ARPC1B", "ACTR2")]
cand_ch <- cand[chrom == ch]

expected_curve <- function(mat, bin_size) {
  n <- nrow(mat)
  valid <- which(rowSums(mat, na.rm = TRUE) > 0)
  if (length(valid) < 20) return(NULL)
  mv <- mat[valid, valid, drop = FALSE]
  pos <- (valid - 1) * bin_size + bin_size / 2
  d <- abs(outer(pos, pos, "-"))
  maxd <- max(d, na.rm = TRUE)
  br <- unique(round(c(0, bin_size / 2,
                       exp(seq(log(bin_size), log(maxd + 1), length.out = 90)))))
  br <- sort(unique(br[br <= maxd + 1]))
  if (length(br) < 5) br <- seq(0, maxd + 1, length.out = 10)
  bin_id <- cut(as.vector(d), breaks = br, include.lowest = TRUE, labels = FALSE)
  obs <- as.vector(mv)
  ok <- is.finite(bin_id) & is.finite(obs)
  mu <- tapply(obs[ok], bin_id[ok], mean, na.rm = TRUE)
  list(breaks = br, mean = mu, valid = valid, pos = pos)
}

oe_window <- function(mat, center_bin, half = 20L, bin_size = 100000L) {
  n <- nrow(mat)
  idx <- max(1L, center_bin - half):min(n, center_bin + half)
  sub <- mat[idx, idx, drop = FALSE]
  m <- nrow(sub)
  # local observed/expected: mean contact along each diagonal within the window
  mu <- vapply(0:(m - 1), function(k) {
    vals <- sub[cbind(1:(m - k), (1 + k):m)]
    mean(vals, na.rm = TRUE)
  }, numeric(1))
  exp_mat <- matrix(mu[abs(row(sub) - col(sub)) + 1L], nrow = m)
  exp_mat[!is.finite(exp_mat) | exp_mat <= 0] <- NA_real_
  oe <- sub / exp_mat
  oe[!is.finite(oe)] <- NA_real_
  bad <- rowSums(sub, na.rm = TRUE) <= 0
  oe[bad, ] <- NA_real_; oe[, bad] <- NA_real_
  diag(oe) <- NA_real_
  list(oe = oe, idx = idx, center_bin = center_bin)
}

cat("Worker", ch, "loading matrices...\n")
mr <- lapply(runs, function(r) read_100kb(r, ch))
names(mr) <- runs
stopifnot(all(vapply(mr, function(m) all(dim(m) == dim(mr[[1]])), logical(1))))
ml <- list(
  Ncepi = mr[["CRR045292"]],
  Carcinoma_1 = mr[["CRR045288"]],
  Carcinoma_2 = mr[["CRR045289"]] + mr[["CRR045290"]] + mr[["CRR045291"]]
)

comp_list <- list(); cand_comp_list <- list(); heat_list <- list()
for (lb in names(ml)) {
  cat("Worker", ch, lb, "compartment...\n")
  m <- ml[[lb]]
  res <- compute_compartment(m, ch, 100000L, genes)
  dt <- copy(res$bins)[, library := lb]
  comp_list[[paste(lb, ch, sep = "_")]] <- dt
  for (i in seq_len(nrow(cand_ch))) {
    g <- cand_ch[i]
    center_bin <- as.integer(floor((g$tss - 1) / 100000L)) + 1L
    ow <- oe_window(m, center_bin, half = 20L, bin_size = 100000L)
    cb <- dt[bin == center_bin]
    cand_comp_list[[paste(lb, g$symbol, sep = "_")]] <- data.table(
      library = lb, gene = g$symbol, chrom = ch, tss = g$tss,
      center_bin = center_bin,
      bin_start = (center_bin - 1L) * 100000L + 1L,
      bin_end = center_bin * 100000L,
      pc1_100kb = if (nrow(cb) == 1) cb$pc1 else NA_real_,
      compartment_100kb = if (nrow(cb) == 1) cb$compartment else NA_character_,
      var_explained = res$var_explained,
      orient_cor = res$orient_cor
    )
    nr <- nrow(ow$oe)
    pos_rel <- ((ow$idx - center_bin) * 100000L) / 1e6
    grid <- as.data.table(expand.grid(i = seq_len(nr), j = seq_len(nr)))
    grid[, `:=`(
      library = lb, gene = g$symbol, chrom = ch,
      x_bin = ow$idx[i], y_bin = ow$idx[j],
      x_rel_Mb = pos_rel[i], y_rel_Mb = pos_rel[j],
      oe = as.vector(ow$oe[cbind(i, j)])
    )]
    heat_list[[paste(lb, g$symbol, sep = "_")]] <- grid
  }
  rm(m)
  gc()
}
saveRDS(rbindlist(comp_list), file.path("03_candidate_loci/tmp", paste0(ch, "_comp.rds")))
saveRDS(rbindlist(cand_comp_list), file.path("03_candidate_loci/tmp", paste0(ch, "_cand_comp.rds")))
saveRDS(rbindlist(heat_list), file.path("03_candidate_loci/tmp", paste0(ch, "_heat.rds")))
cat("Worker", ch, "done.\n")