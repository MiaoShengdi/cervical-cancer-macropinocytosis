# 02_qc_and_compartment.R
# QC of the five DLO Hi-C runs, reconstruction of Carcinoma*-2 (sum of 3 runs),
# and 1 Mb A/B compartment calling for Ncepi, Carcinoma*-1 and Carcinoma*-2.

setwd("E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v5_hic")
source("scripts/01_hic_common.R")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
dir.create("01_qc", showWarnings = FALSE)
dir.create("02_compartment", showWarnings = FALSE)

bs <- parse_1mb_binsize("CRR045288")
chroms_autosome <- paste0("chr", 1:22)
chroms_comp <- c(chroms_autosome, "chrX")

# ---------- 1. Read 1 Mb matrices for the 5 runs ----------
mats_run <- lapply(runs, read_1mb)
names(mats_run) <- runs
stopifnot(all(vapply(mats_run, function(m) all(dim(m) == c(3115L, 3115L)), logical(1))))

# Merge Carcinoma*-2 = sum of CRR045289 + CRR045290 + CRR045291
mat_carc2 <- mats_run[["CRR045289"]] + mats_run[["CRR045290"]] + mats_run[["CRR045291"]]
mats_lib <- list(
  Ncepi = mats_run[["CRR045292"]],
  Carcinoma_1 = mats_run[["CRR045288"]],
  Carcinoma_2 = mat_carc2
)

# ---------- 2. QC summary: matrix contacts, cis/trans, correlation ----------
qc <- rbindlist(lapply(runs, function(r) {
  m <- mats_run[[r]]
  total <- sum(m) / 2  # symmetric matrix: count upper triangle once
  cis <- 0
  for (ch in unique(bs$chrom)) {
    idx <- bs[chrom == ch]
    b <- idx$bin_start:idx$bin_end
    cis <- cis + sum(m[b, b]) / 2
  }
  data.table(
    run = r,
    library = lib_map[run == r, library],
    matrix_total_upper = total,
    matrix_cis_upper = cis,
    matrix_trans_upper = total - cis,
    cis_fraction = cis / total
  )
}))
qc[, `:=`(
  raw_reads_report = c(162349076, 146281566, 142301628, 155849997, 284534257)[match(run, runs)],
  linker_valid_pair_report = c(122071778, 100866263, 98017036, 107839225, 148732363)[match(run, runs)],
  linker_valid_pair_pct = c(75.19, 68.95, 68.88, 69.19, 52.27)[match(run, runs)],
  report_prefix = run_prefix[run]
)]
# pooled library QC
qc_lib <- rbindlist(lapply(names(mats_lib), function(lb) {
  m <- mats_lib[[lb]]
  total <- sum(m) / 2
  cis <- 0
  for (ch in unique(bs$chrom)) {
    idx <- bs[chrom == ch]
    b <- idx$bin_start:idx$bin_end
    cis <- cis + sum(m[b, b]) / 2
  }
  data.table(library = lb, matrix_total_upper = total,
             matrix_cis_upper = cis, matrix_trans_upper = total - cis,
             cis_fraction = cis / total)
}))
fwrite(qc, "01_qc/run_qc_summary.csv")
fwrite(qc_lib, "01_qc/library_qc_summary.csv")

# Pairwise correlation on library-size-normalised log1p contact values (1 Mb)
norm_vec <- function(m) {
  v <- m / sum(m) * 1e6
  log1p(v[upper.tri(v)])
}
vecs <- lapply(mats_run, norm_vec)
cor_mat <- matrix(NA_real_, length(runs), length(runs), dimnames = list(runs, runs))
for (i in seq_along(runs)) for (j in seq_along(runs)) {
  cor_mat[i, j] <- cor(vecs[[i]], vecs[[j]], method = "pearson")
}
cor_dt <- as.data.table(as.table(cor_mat))
setnames(cor_dt, c("run1", "run2", "pearson_r"))
fwrite(cor_dt, "01_qc/pairwise_run_correlation_1Mb.csv")
fwrite(data.table(run = rownames(cor_mat), as.data.table(cor_mat)),
       "01_qc/pairwise_run_correlation_1Mb_wide.csv")

# Also correlation among the three analysis libraries
vecs_lib <- lapply(mats_lib, norm_vec)
cor_lib <- matrix(NA_real_, length(libs), length(libs), dimnames = list(libs, libs))
for (i in seq_along(libs)) for (j in seq_along(libs)) {
  cor_lib[i, j] <- cor(vecs_lib[[i]], vecs_lib[[j]], method = "pearson")
}
fwrite(data.table(library = rownames(cor_lib), as.data.table(cor_lib)),
       "01_qc/pairwise_library_correlation_1Mb_wide.csv")

# Distance-decay curve (1 Mb, autosomes): mean contact vs distance (normalised by library total)
decay <- rbindlist(lapply(names(mats_lib), function(lb) {
  m <- mats_lib[[lb]]
  tot <- sum(m) / 2
  out <- vector("list", length(chroms_autosome))
  for (k in seq_along(chroms_autosome)) {
    ch <- chroms_autosome[k]
    idx <- bs[chrom == ch]
    b <- idx$bin_start:idx$bin_end
    mm <- m[b, b, drop = FALSE]
    n <- nrow(mm)
    # sum along each diagonal, normalised by number of pairs and library total
    vals <- vapply(0:(n - 1), function(d) {
      s <- sum(mm[cbind(1:(n - d), (1 + d):n)]) / (n - d) / tot * 1e6
      s
    }, numeric(1))
    out[[k]] <- data.table(library = lb, chrom = ch, distance_bins = 0:(n - 1),
                           distance_Mb = (0:(n - 1)), mean_contact_norm = vals)
  }
  rbindlist(out)
}))
decay_summary <- decay[, .(mean_contact_norm = mean(mean_contact_norm)), by = .(library, distance_Mb)]
fwrite(decay_summary, "01_qc/distance_decay_1Mb_summary.csv")

# ---------- 3. 1 Mb A/B compartment calling ----------
ref <- load_refgene()
genes <- gene_table(ref)

comp_list <- list()
chrom_summary <- list()
for (lb in names(mats_lib)) {
  m <- mats_lib[[lb]]
  for (ch in chroms_comp) {
    idx <- bs[chrom == ch]
    b <- idx$bin_start:idx$bin_end
    mm <- m[b, b, drop = FALSE]
    res <- compute_compartment(mm, ch, 1000000L, genes)
    dt <- copy(res$bins)
    dt[, library := lb]
    comp_list[[paste(lb, ch, sep = "_")]] <- dt
    chrom_summary[[paste(lb, ch, sep = "_")]] <- data.table(
      library = lb, chrom = ch, n_bins = nrow(dt),
      n_valid = sum(!is.na(dt$pc1)),
      var_explained = res$var_explained,
      orient_cor = res$orient_cor,
      n_A = sum(dt$compartment == "A", na.rm = TRUE),
      n_B = sum(dt$compartment == "B", na.rm = TRUE)
    )
  }
}
comp_bins <- rbindlist(comp_list)
chrom_sum <- rbindlist(chrom_summary)
fwrite(comp_bins, "02_compartment/compartment_bins_1Mb.csv")
fwrite(chrom_sum, "02_compartment/compartment_chrom_summary_1Mb.csv")

# ---------- 4. Compartment concordance and switching ----------
# Wide table: one row per chrom/bin, PC1 per library
comp_wide <- dcast(comp_bins, chrom + bin + start + end ~ library, value.var = "pc1")
for (lb in names(mats_lib)) {
  comp_wide[, paste0("comp_", lb) := ifelse(is.na(get(lb)), NA_character_,
                                            ifelse(get(lb) >= 0, "A", "B"))]
}
# only bins valid in all three libraries
common <- comp_wide[!is.na(Ncepi) & !is.na(Carcinoma_1) & !is.na(Carcinoma_2)]
common[, `:=`(
  delta_Carc1_vs_Ncepi = Carcinoma_1 - Ncepi,
  delta_Carc2_vs_Ncepi = Carcinoma_2 - Ncepi,
  mean_carcinoma = (Carcinoma_1 + Carcinoma_2) / 2
)]
common[, mean_delta_vs_Ncepi := mean_carcinoma - Ncepi]
common[, switch_Carc1_vs_Ncepi := comp_Carcinoma_1 != comp_Ncepi]
common[, switch_Carc2_vs_Ncepi := comp_Carcinoma_2 != comp_Ncepi]
common[, switch_both_carcinoma := switch_Carc1_vs_Ncepi & switch_Carc2_vs_Ncepi &
         sign(delta_Carc1_vs_Ncepi) == sign(delta_Carc2_vs_Ncepi)]
common[, switch_concordant := (delta_Carc1_vs_Ncepi > 0 & delta_Carc2_vs_Ncepi > 0) |
         (delta_Carc1_vs_Ncepi < 0 & delta_Carc2_vs_Ncepi < 0)]
fwrite(common, "02_compartment/compartment_bins_1Mb_wide_common.csv")

concord <- rbindlist(lapply(c("Carcinoma_1", "Carcinoma_2"), function(lb) {
  x <- common[[lb]]; y <- common[["Ncepi"]]
  out <- data.table(comparison = paste0(lb, "_vs_Ncepi"),
             n_bins = nrow(common),
             pearson_r = cor(x, y, method = "pearson"),
             spearman_rho = cor(x, y, method = "spearman"),
             n_switch = sum((x >= 0) != (y >= 0)),
             switch_pct = 100 * mean((x >= 0) != (y >= 0)))
  out
}))
concord <- rbind(concord, data.table(
  comparison = "Carcinoma_2_vs_Carcinoma_1",
  n_bins = nrow(common),
  pearson_r = cor(common$Carcinoma_1, common$Carcinoma_2, method = "pearson"),
  spearman_rho = cor(common$Carcinoma_1, common$Carcinoma_2, method = "spearman"),
  n_switch = sum((common$Carcinoma_1 >= 0) != (common$Carcinoma_2 >= 0)),
  switch_pct = 100 * mean((common$Carcinoma_1 >= 0) != (common$Carcinoma_2 >= 0))
))
fwrite(concord, "02_compartment/compartment_concordance_1Mb.csv")
# replicate-run PC1 is not computed separately; run-level matrix correlation serves as replication QC.

# Per-chromosome PC1 correlation between libraries
pc_cor_chr <- rbindlist(lapply(chroms_comp, function(ch) {
  d <- common[chrom == ch]
  if (nrow(d) < 5) return(NULL)
  data.table(chrom = ch, n_bins = nrow(d),
             r_Ncepi_Carc1 = cor(d$Ncepi, d$Carcinoma_1),
             r_Ncepi_Carc2 = cor(d$Ncepi, d$Carcinoma_2),
             r_Carc1_Carc2 = cor(d$Carcinoma_1, d$Carcinoma_2),
             switches_Carc1 = sum(d$switch_Carc1_vs_Ncepi),
             switches_Carc2 = sum(d$switch_Carc2_vs_Ncepi),
             switches_both = sum(d$switch_both_carcinoma))
}))
fwrite(pc_cor_chr, "02_compartment/compartment_pc1_correlation_by_chrom.csv")

# ---------- 5. Map 110 macropinocytosis genes to 1 Mb PC1 ----------
mp <- fread(file.path(inputs_dir, "MP110_genes.txt"), header = FALSE)$V1
mp <- unique(as.character(mp))
gene_mp <- genes[symbol %in% mp]
# TSS bin for each library
gene_bins <- rbindlist(lapply(libs, function(lb) {
  d <- comp_bins[library == lb, .(chrom, bin, pc1, compartment)]
  g <- copy(gene_mp)
  g[, bin := as.integer(floor(tss / 1000000)) + 1L]
  g <- merge(g[, .(gene = symbol, chrom, tss, txStart, txEnd, strand, bin)],
             d, by = c("chrom", "bin"), all.x = TRUE, sort = FALSE)
  g[, library := lb]
  g
}))
gene_wide <- dcast(gene_bins, gene + chrom + tss + txStart + txEnd + strand + bin ~ library,
                   value.var = c("pc1", "compartment"))
# dcast with value.var vector produces pc1_Ncepi, compartment_Ncepi etc
setnames(gene_wide,
         c("pc1_Ncepi", "pc1_Carcinoma_1", "pc1_Carcinoma_2",
           "compartment_Ncepi", "compartment_Carcinoma_1", "compartment_Carcinoma_2"),
         c("pc1_Ncepi", "pc1_Carcinoma_1", "pc1_Carcinoma_2",
           "comp_Ncepi", "comp_Carcinoma_1", "comp_Carcinoma_2"), skip_absent = TRUE)
gene_wide[, `:=`(
  delta_Carc1_vs_Ncepi = pc1_Carcinoma_1 - pc1_Ncepi,
  delta_Carc2_vs_Ncepi = pc1_Carcinoma_2 - pc1_Ncepi,
  mean_carcinoma_pc1 = (pc1_Carcinoma_1 + pc1_Carcinoma_2) / 2
)]
gene_wide[, mean_delta_vs_Ncepi := mean_carcinoma_pc1 - pc1_Ncepi]
gene_wide[, switch_Carc1 := comp_Carcinoma_1 != comp_Ncepi]
gene_wide[, switch_Carc2 := comp_Carcinoma_2 != comp_Ncepi]
gene_wide[, switch_both := switch_Carc1 & switch_Carc2 &
            sign(delta_Carc1_vs_Ncepi) == sign(delta_Carc2_vs_Ncepi)]
gene_wide[, is_candidate := gene %in% c("ITGB1", "ARPC1B", "ACTR2")]
fwrite(gene_wide, "02_compartment/MP110_compartment_1Mb.csv")

# Which genes are in concordantly switched 1 Mb bins?
# map any gene TSS in a switched bin
switch_bins <- common[switch_both_carcinoma == TRUE]
if (nrow(switch_bins) > 0) {
  switch_bins[, bin := bin]
  all_genes <- copy(genes)
  all_genes[, bin := as.integer(floor(tss / 1000000)) + 1L]
  sw_genes <- merge(switch_bins[, .(chrom, bin, start, end,
                                    delta_Carc1_vs_Ncepi, delta_Carc2_vs_Ncepi,
                                    mean_delta_vs_Ncepi, comp_Ncepi,
                                    comp_Carcinoma_1, comp_Carcinoma_2)],
                    all_genes[, .(gene = symbol, chrom, bin, tss, strand, txStart, txEnd)],
                    by = c("chrom", "bin"), allow.cartesian = TRUE)
  fwrite(sw_genes, "02_compartment/genes_in_concordant_switch_bins_1Mb.csv")
} else {
  fwrite(data.table(), "02_compartment/genes_in_concordant_switch_bins_1Mb.csv")
}

cat("QC and 1 Mb compartment analysis complete.\n")
cat("Runs QC:\n"); print(qc)
cat("Library QC:\n"); print(qc_lib)
cat("Pairwise run correlation:\n"); print(round(cor_mat, 3))
cat("Compartment concordance:\n"); print(concord)
cat("Chromosome summary head:\n"); print(head(chrom_sum))
cat("MP genes mapped:", nrow(gene_wide), "candidate genes:\n")
print(gene_wide[is_candidate == TRUE])