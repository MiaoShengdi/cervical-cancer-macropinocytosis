# 01_hic_common.R
# Shared paths, readers and compartment functions for DLO Hi-C analysis (hg19/GRCh37).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

proj_root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
hic_dir   <- file.path(proj_root, "dlo-hic")
v5_dir    <- file.path(proj_root, "upgrade_261/optimization_v5_hic")
inputs_dir <- file.path(v5_dir, "inputs")

runs <- c("CRR045288", "CRR045289", "CRR045290", "CRR045291", "CRR045292")
run_prefix <- c(
  CRR045288 = "20250813085251",
  CRR045289 = "20250814111253",
  CRR045290 = "20250814111253",
  CRR045291 = "20250814111253",
  CRR045292 = "20250812175406"
)
# Published library mapping deduced from Supplementary Table S11 (raw read totals)
lib_map <- data.table(
  run = runs,
  library = c("Carcinoma_1", "Carcinoma_2_run1", "Carcinoma_2_run2",
              "Carcinoma_2_run3", "Ncepi"),
  library_short = c("Carcinoma*-1", "Carcinoma*-2 r1", "Carcinoma*-2 r2",
                    "Carcinoma*-2 r3", "Ncepi")
)
# Three analysis libraries; Carcinoma_2 = sum of three sequencing runs
libs <- c("Ncepi", "Carcinoma_1", "Carcinoma_2")
lib_runs <- list(
  Ncepi = "CRR045292",
  Carcinoma_1 = "CRR045288",
  Carcinoma_2 = c("CRR045289", "CRR045290", "CRR045291")
)

read_dense <- function(path) {
  x <- data.table::fread(path, header = FALSE, data.table = FALSE,
                         showProgress = FALSE)
  # DLO-Hi-C dense matrices have a trailing tab -> an all-NA last column
  if (ncol(x) > 1 && all(is.na(x[[ncol(x)]]))) {
    x <- x[, -ncol(x), drop = FALSE]
  }
  as.matrix(x)
}

matrix_file <- function(run, resolution = c("1Mb", "100kb"), chrom = NULL) {
  resolution <- match.arg(resolution)
  p <- run_prefix[[run]]
  d <- file.path(hic_dir, "matrices", run)
  if (resolution == "1Mb") {
    f <- file.path(d, paste0(p, "_1.0M.dense.matrix"))
  } else {
    if (is.null(chrom)) stop("chrom is required for 100kb matrices")
    f <- file.path(d, paste0(p, ".", chrom, "_0.1M.dense.matrix"))
  }
  if (!file.exists(f)) stop("Matrix not found: ", f)
  f
}

read_1mb <- function(run) read_dense(matrix_file(run, "1Mb"))

read_100kb <- function(run, chrom) read_dense(matrix_file(run, "100kb", chrom))

# Parse the single-line 1 Mb BinSize file (records are concatenated without newlines)
parse_1mb_binsize <- function(run = "CRR045288") {
  p <- run_prefix[[run]]
  f <- file.path(hic_dir, "matrices", run, paste0(p, "_1.0M.matrix.BinSize"))
  txt <- paste(readLines(f, warn = FALSE), collapse = "")
  m <- gregexpr("chr(?:[0-9]+|X|Y|MT|HPV)\\s+[0-9]+\\s+[0-9]+", txt, perl = TRUE)
  rec <- regmatches(txt, m)[[1]]
  sp <- strsplit(trimws(rec), "\\s+")
  data.table(
    chrom = vapply(sp, `[`, character(1), 1),
    bin_start = as.integer(vapply(sp, `[`, character(1), 2)),
    bin_end = as.integer(vapply(sp, `[`, character(1), 3))
  )
}

# 100 kb BinSize for one chromosome: chr 1 N (start bin index, number of bins)
parse_100kb_binsize <- function(run, chrom) {
  p <- run_prefix[[run]]
  f <- file.path(hic_dir, "matrices", run,
                 paste0(p, ".", chrom, "_0.1M.matrix.BinSize"))
  z <- data.table::fread(f, header = FALSE, data.table = FALSE)
  z <- as.character(unlist(z))
  z <- z[nzchar(z)]
  # expected: chrom, start_bin, n_bins
  if (length(z) < 3) stop("Unexpected 100kb BinSize: ", f)
  list(chrom = z[1], start_bin = as.integer(z[2]), n_bins = as.integer(z[3]))
}

load_refgene <- function() {
  f <- file.path(inputs_dir, "hg19_refGene.txt.gz")
  ref <- data.table::fread(f, header = FALSE, data.table = FALSE)
  setnames(ref, c("bin", "name", "chrom", "strand", "txStart", "txEnd",
                  "cdsStart", "cdsEnd", "exonCount", "exonStarts", "exonEnds",
                  "score", "symbol", "cdsStartStat", "cdsEndStat", "exonFrames"))
  ref <- as.data.table(ref)
  ref[, `:=`(txStart = as.integer(txStart), txEnd = as.integer(txEnd),
             width = as.integer(txEnd) - as.integer(txStart) + 1L)]
  ref
}

# Gene table: one canonical (longest) transcript per symbol; TSS is strand-aware.
gene_table <- function(ref) {
  r <- ref[!is.na(symbol) & nzchar(symbol) & width > 0]
  data.table::setorder(r, symbol, -width, txStart)
  r <- r[!duplicated(symbol)]
  r[, tss := ifelse(strand == "+", txStart, txEnd)]
  r[, gene_mid := as.integer((txStart + txEnd) / 2)]
  r[, `:=`(chrom = as.character(chrom), symbol = as.character(symbol))]
  r
}

# Gene density per bin (unique gene midpoints) for PC1 orientation
gene_density_bins <- function(genes, chrom, bin_size = 100000L) {
  g <- genes[genes$chrom == chrom]
  if (nrow(g) == 0) return(data.table(bin = integer(), n_gene = integer()))
  g[, bin := as.integer(floor(gene_mid / bin_size)) + 1L]
  g[, .(n_gene = uniqueN(symbol)), by = bin][order(bin)]
}

# Observed/expected compartment score for one chromosome matrix (raw counts).
# Returns per-bin table with PC1 (positive = A, oriented to gene density),
# variance explained, and orientation correlation.
compute_compartment <- function(mat, chrom, bin_size,
                                genes = NULL, exclude_diag = TRUE) {
  stopifnot(nrow(mat) == ncol(mat))
  n <- nrow(mat)
  starts <- (seq_len(n) - 1L) * bin_size + 1L
  valid <- which(rowSums(mat, na.rm = TRUE) > 0 & is.finite(rowSums(mat, na.rm = TRUE)))
  out <- data.table(bin = seq_len(n),
                    chrom = chrom,
                    start = starts,
                    end = starts + bin_size - 1L,
                    pc1 = NA_real_, compartment = NA_character_)
  if (length(valid) < 20) {
    return(list(bins = out, var_explained = NA_real_, orient_cor = NA_real_))
  }
  mv <- mat[valid, valid, drop = FALSE]
  pos <- starts[valid] + bin_size / 2
  d <- abs(outer(pos, pos, "-"))
  # log-spaced distance bins for the expected contact curve
  maxd <- max(d, na.rm = TRUE)
  br <- unique(round(c(0, bin_size / 2,
                       exp(seq(log(bin_size), log(maxd + 1), length.out = 90)))))
  br <- sort(unique(br[br <= maxd + 1]))
  if (length(br) < 5) br <- seq(0, maxd + 1, length.out = 10)
  bin_id <- cut(as.vector(d), breaks = br, include.lowest = TRUE, labels = FALSE)
  obs_vec <- as.vector(mv)
  ok <- is.finite(bin_id) & is.finite(obs_vec)
  mu <- tapply(obs_vec[ok], bin_id[ok], mean, na.rm = TRUE)
  exp_mat <- matrix(mu[bin_id], nrow = length(valid))
  exp_mat[!is.finite(exp_mat) | exp_mat <= 0] <- NA_real_
  oe <- mv / exp_mat
  oe[!is.finite(oe)] <- 0
  if (exclude_diag) diag(oe) <- 0
  # cap extreme values at 99.5th percentile to limit outlier leverage
  q <- quantile(oe[oe > 0], 0.995, na.rm = TRUE)
  if (is.finite(q) && q > 0) oe[oe > q] <- q
  keep <- apply(oe, 1, sd, na.rm = TRUE) > 0 & rowSums(oe) > 0
  if (sum(keep) < 20) {
    return(list(bins = out, var_explained = NA_real_, orient_cor = NA_real_))
  }
  pca <- prcomp(t(oe[keep, keep, drop = FALSE]), center = TRUE, scale. = TRUE)
  pc <- pca$rotation[, 1]
  # orient by gene density
  orient_cor <- NA_real_
  if (!is.null(genes)) {
    gd <- gene_density_bins(genes, chrom, bin_size)
    dens <- rep(0, n)
    if (nrow(gd) > 0) {
      idx <- gd$bin[gd$bin <= n]
      dens[idx] <- gd$n_gene[gd$bin <= n]
    }
    dens_keep <- dens[valid][keep]
    if (sd(dens_keep) > 0) {
      orient_cor <- suppressWarnings(cor(pc, log1p(dens_keep), method = "spearman"))
      if (is.finite(orient_cor) && orient_cor < 0) {
        pc <- -pc
        orient_cor <- -orient_cor
      }
    }
  }
  out[valid[keep], pc1 := pc]
  out[!is.na(pc1), compartment := ifelse(pc1 >= 0, "A", "B")]
  list(bins = out,
       var_explained = summary(pca)$importance[2, 1],
       orient_cor = orient_cor)
}

save_plot_bundle <- function(plot, base, width, height, dpi = 300) {
  ggsave(paste0(base, ".pdf"), plot, width = width, height = height,
         device = cairo_pdf, bg = "white")
  ggsave(paste0(base, ".png"), plot, width = width, height = height,
         dpi = dpi, bg = "white")
  ggsave(paste0(base, ".tif"), plot, width = width, height = height,
         dpi = dpi, device = "tiff", compression = "lzw", bg = "white")
}