# 03_candidate_loci_100kb.R
# 100 kb compartment and local observed/expected contact maps around
# ITGB1 (chr10), ARPC1B (chr7), ACTR2 (chr2). hg19/GRCh37 coordinates.

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
dir.create("03_candidate_loci", showWarnings = FALSE)

ref <- load_refgene()
genes <- gene_table(ref)
cand <- genes[symbol %in% c("ITGB1", "ARPC1B", "ACTR2")]
cand <- cand[order(match(symbol, c("ACTR2", "ARPC1B", "ITGB1")))]
print(cand[, .(symbol, chrom, strand, txStart, txEnd, tss, gene_mid)])

# Expected contact curve from valid bins of a full chromosome matrix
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

oe_window <- function(mat, center_bin, half = 20L, bin_size = 100000L, curve) {
  n <- nrow(mat)
  idx <- max(1L, center_bin - half):min(n, center_bin + half)
  sub <- mat[idx, idx, drop = FALSE]
  pos <- (idx - 1) * bin_size + bin_size / 2
  d <- abs(outer(pos, pos, "-"))
  bin_id <- cut(as.vector(d), breaks = curve$breaks, include.lowest = TRUE, labels = FALSE)
  exp_mat <- matrix(curve$mean[bin_id], nrow = length(idx))
  exp_mat[!is.finite(exp_mat) | exp_mat <= 0] <- NA_real_
  oe <- sub / exp_mat
  oe[!is.finite(oe)] <- NA_real_
  bad <- !(idx %in% curve$valid)
  oe[bad, ] <- NA_real_; oe[, bad] <- NA_real_
  diag(oe) <- NA_real_
  list(oe = oe, idx = idx, center_bin = center_bin)
}

heat_list <- list()
comp_list <- list()
cand_comp_list <- list()

for (ch in unique(cand$chrom)) {
  cat("Processing", ch, "...\n")
  # load 5 runs and build 3 libraries
  mr <- lapply(runs, function(r) read_100kb(r, ch))
  names(mr) <- runs
  stopifnot(all(vapply(mr, function(m) all(dim(m) == dim(mr[[1]])), logical(1))))
  ml <- list(
    Ncepi = mr[["CRR045292"]],
    Carcinoma_1 = mr[["CRR045288"]],
    Carcinoma_2 = mr[["CRR045289"]] + mr[["CRR045290"]] + mr[["CRR045291"]]
  )
  cand_ch <- cand[chrom == ch]
  for (lb in names(ml)) {
    m <- ml[[lb]]
    # 100 kb compartment along the whole chromosome
    res <- compute_compartment(m, ch, 100000L, genes)
    dt <- copy(res$bins)[, library := lb]
    comp_list[[paste(lb, ch, sep = "_")]] <- dt
    # local heatmap windows around each candidate on this chromosome
    curve <- expected_curve(m, 100000L)
    for (i in seq_len(nrow(cand_ch))) {
      g <- cand_ch[i]
      center_bin <- as.integer(floor((g$tss - 1) / 100000L)) + 1L
      ow <- oe_window(m, center_bin, half = 20L, bin_size = 100000L, curve = curve)
      # gene-level 100kb bin PC1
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
      # long table for heatmap
      nr <- nrow(ow$oe)
      pos_rel <- ((ow$idx - center_bin) * 100000L) / 1e6
      grid <- as.data.table(expand.grid(i = seq_len(nr), j = seq_len(nr)))
      grid[, `:=`(
        library = lb,
        gene = g$symbol,
        chrom = ch,
        x_bin = ow$idx[i],
        y_bin = ow$idx[j],
        x_rel_Mb = pos_rel[i],
        y_rel_Mb = pos_rel[j],
        oe = as.vector(ow$oe[cbind(i, j)]),
        pc1_x = dt$pc1[match(ow$idx[i], dt$bin)],
        pc1_y = dt$pc1[match(ow$idx[j], dt$bin)]
      )]
      heat_list[[paste(lb, g$symbol, sep = "_")]] <- grid
    }
  }
  rm(mr, ml); gc()
}

comp100 <- rbindlist(comp_list)
cand_comp <- rbindlist(cand_comp_list)
heat <- rbindlist(heat_list)
heat[, log2oe := ifelse(is.finite(oe) & oe > 0, log2(oe), NA_real_)]
heat[, log2oe_capped := pmax(pmin(log2oe, 1.5), -1.5)]

fwrite(comp100, "03_candidate_loci/candidate_chroms_compartment_100kb.csv")
fwrite(cand_comp, "03_candidate_loci/candidate_genes_compartment_100kb.csv")
fwrite(heat, "03_candidate_loci/candidate_loci_heatmap_100kb_long.csv")

# Candidate gene 100 kb compartment wide table
cand_wide <- dcast(cand_comp, gene + chrom + tss + bin_start + bin_end ~ library,
                   value.var = c("pc1_100kb", "compartment_100kb"))
print(cand_wide)
cat("100 kb candidate analysis complete.\n")