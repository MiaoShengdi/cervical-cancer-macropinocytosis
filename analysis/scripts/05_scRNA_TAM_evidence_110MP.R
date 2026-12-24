# -*- coding: utf-8 -*-
suppressPackageStartupMessages({library(Seurat); library(data.table)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
scdir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results"
resdir <- file.path(root, "results"); dir.create(resdir, showWarnings = FALSE, recursive = TRUE)
genes <- toupper(trimws(readLines(file.path(root, "..", "巨胞饮相关基因列表.txt"), warn = FALSE)))
genes <- unique(genes[genes != ""])

run_sc <- function(dataset, rds_file, marker_file) {
  x <- readRDS(file.path(scdir, rds_file))
  meta <- x@meta.data
  grp_col <- if ("Type" %in% colnames(meta)) "Type" else "group"
  meta$grp <- as.character(meta[[grp_col]])
  meta$Sample <- as.character(meta$orig.ident)
  cat("\n", dataset, "cells:", nrow(meta), "groups:", paste(names(table(meta$grp)), table(meta$grp), collapse = "; "), "\n")
  data <- LayerData(x, assay = "RNA", layer = "data")
  counts <- LayerData(x, assay = "RNA", layer = "counts")
  g <- intersect(genes, rownames(data))
  data <- data[g, , drop = FALSE]; counts <- counts[g, , drop = FALSE]
  # sample-level cell numbers; keep samples with >= 20 macrophages
  smp_n <- table(meta$Sample)
  keep_smp <- names(smp_n)[smp_n >= 20]
  cat("samples kept:", paste(keep_smp, collapse = ", "), "\n")
  # pseudobulk counts -> log2 CPM
  pb <- sapply(keep_smp, function(s) rowSums(counts[, meta$Sample == s, drop = FALSE]))
  libsize <- colSums(pb)
  logcpm <- log2(t(t(pb) / libsize) * 1e6 + 1)
  smp_meta <- unique(meta[, c("Sample", "grp")]); smp_meta <- smp_meta[smp_meta$Sample %in% keep_smp, ]
  smp_meta <- smp_meta[match(keep_smp, smp_meta$Sample), ]
  marker <- fread(marker_file, data.table = FALSE)
  marker <- marker[!duplicated(marker$gene), ]
  idx_t <- meta$grp == "Treat"; idx_c <- meta$grp == "Control"
  out <- list()
  for (gene in g) {
    d <- data[gene, ]
    pct_t <- mean(d[idx_t] > 0) * 100; pct_c <- mean(d[idx_c] > 0) * 100
    mean_t <- mean(d[idx_t]); mean_c <- mean(d[idx_c])
    # pseudobulk tumor vs control
    vals_t <- logcpm[gene, smp_meta$grp == "Treat"]; vals_c <- logcpm[gene, smp_meta$grp == "Control"]
    if (length(vals_t) >= 2 && length(vals_c) >= 2) {
      wt <- suppressWarnings(wilcox.test(vals_t, vals_c, exact = FALSE))
      pb_diff <- mean(vals_t) - mean(vals_c); pb_p <- wt$p.value
    } else { pb_diff <- NA; pb_p <- NA }
    # Spearman correlation with MP_Score in tumor macrophages
    rho <- suppressWarnings(cor(d[idx_t], meta$MP_Score[idx_t], method = "spearman"))
    rho_p <- suppressWarnings(cor.test(d[idx_t], meta$MP_Score[idx_t], method = "spearman")$p.value)
    mk <- marker[marker$gene == gene, ]
    out[[gene]] <- data.frame(dataset = dataset, gene = gene,
      n_tumor_cells = sum(idx_t), n_control_cells = sum(idx_c),
      pct_expr_tumor = pct_t, pct_expr_control = pct_c,
      mean_expr_tumor = mean_t, mean_expr_control = mean_c,
      MPscore_rho_tumor = as.numeric(rho), MPscore_P_tumor = as.numeric(rho_p),
      pseudobulk_log2FC_tumor_vs_control = pb_diff, pseudobulk_wilcox_P = pb_p,
      MP_high_marker_logFC = ifelse(nrow(mk) == 1, mk$avg_log2FC, NA),
      MP_high_marker_padj = ifelse(nrow(mk) == 1, mk$p_val_adj, NA),
      MP_high_marker_pct_high = ifelse(nrow(mk) == 1, mk$pct.1, NA),
      MP_high_marker_pct_low = ifelse(nrow(mk) == 1, mk$pct.2, NA))
  }
  rbindlist(out)
}
scc <- run_sc("CSCC", "macrophages_SCC.rds", file.path(scdir, "MP_high_vs_low_TAM_markers_SCC.csv"))
adc <- run_sc("ADC", "macrophages_ADC.rds", file.path(scdir, "MP_high_vs_low_TAM_markers_ADC.csv"))
fwrite(scc, file.path(resdir, "scRNA_TAM_110MP_evidence_CSCC.csv"))
fwrite(adc, file.path(resdir, "scRNA_TAM_110MP_evidence_ADC.csv"))
cat("\nCSCC top by MPscore rho:\n"); print(head(scc[order(-MPscore_rho_tumor), .(gene, pct_expr_tumor, pct_expr_control, pseudobulk_log2FC_tumor_vs_control, MPscore_rho_tumor, MP_high_marker_logFC, MP_high_marker_padj)], 15))
cat("\nADC top by MPscore rho:\n"); print(head(adc[order(-MPscore_rho_tumor), .(gene, pct_expr_tumor, pct_expr_control, pseudobulk_log2FC_tumor_vs_control, MPscore_rho_tumor, MP_high_marker_logFC, MP_high_marker_padj)], 15))