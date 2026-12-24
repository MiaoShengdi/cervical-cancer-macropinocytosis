# -*- coding: utf-8 -*-
suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(metafor)
  library(ggplot2)
  library(ggrepel)
})

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
proc <- file.path(root, "data", "processed")
resdir <- file.path(root, "results"); dir.create(resdir, showWarnings = FALSE, recursive = TRUE)
figdir <- file.path(root, "figures"); dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

genes <- toupper(trimws(readLines(file.path(root, "..", "巨胞饮相关基因列表.txt"), warn = FALSE)))
genes <- unique(genes[genes != ""])

run_limma <- function(gse, group_case, group_ctrl, comparison, extra_filter = NULL) {
  gfile <- ifelse(gse == "GSE39001", "GSE39001_GPL201", gse)
  expr <- fread(file.path(proc, paste0(gfile, "_symbol_expr.csv")), data.table = FALSE)
  rownames(expr) <- expr[[1]]; expr <- expr[, -1, drop = FALSE]
  meta <- fread(file.path(proc, paste0(gfile, "_metadata.csv")), data.table = FALSE)
  if (!is.null(extra_filter)) meta <- meta[extra_filter(meta), , drop = FALSE]
  idx_case <- meta$GSM[meta$group == group_case]
  idx_ctrl <- meta$GSM[meta$group == group_ctrl]
  idx <- c(idx_case, idx_ctrl)
  idx <- idx[idx %in% colnames(expr)]
  if (length(idx_case) < 3 || length(idx_ctrl) < 3) stop(comparison, " group too small")
  mat <- as.matrix(expr[, idx, drop = FALSE]); storage.mode(mat) <- "numeric"
  grp <- factor(c(rep(group_case, length(idx_case)), rep(group_ctrl, length(idx_ctrl))), levels = c(group_ctrl, group_case))
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(mat, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  tt$comparison <- comparison; tt$gse <- gse; tt$n_case <- length(idx_case); tt$n_ctrl <- length(idx_ctrl)
  tt <- tt[tt$gene %in% genes, ]
  tt$SE <- tt$logFC / tt$t
  tt$FDR_110 <- p.adjust(tt$P.Value, method = "BH")
  tt$dataset <- gse
  tt
}

comp_specs <- list(
  list("GSE39001", "CSCC", "Normal", "GSE39001_CSCC", NULL),
  list("GSE39001", "ADC", "Normal", "GSE39001_ADC", NULL),
  list("GSE39001", "CSCC", "Normal", "GSE39001_CSCC_exo_sens", function(m) m$site != "endocervix"),
  list("GSE39001", "ADC", "Normal", "GSE39001_ADC_endo_sens", function(m) m$site != "exocervix"),
  list("GSE9750", "CSCC", "Normal", "GSE9750_CSCC", NULL),
  list("GSE7803", "CSCC", "Normal", "GSE7803_CSCC", NULL),
  list("GSE6473", "CSCC", "Normal", "GSE6473_CSCC", NULL),
  list("GSE6473", "ADC", "Normal", "GSE6473_ADC", NULL)
)
all_res <- rbindlist(lapply(comp_specs, function(x) run_limma(x[[1]], x[[2]], x[[3]], x[[4]], x[[5]])))

# GSE145372: independent ADC vs normal RNA-seq cohort (4 ADC vs 4 normal, limma-voom)
# Produced by 02b_GSE145372_ADC_limma.R; added so ADC meta has at least one ITGB1-evaluable cohort.
gse145_path <- file.path(resdir, "GSE145372_ADC_limma_voom.csv")
if (!file.exists(gse145_path)) stop("Missing ", gse145_path, "; run scripts/02b_GSE145372_ADC_limma.R first")
gse145 <- fread(gse145_path)
all_res <- rbindlist(list(all_res, gse145), fill = TRUE)
fwrite(all_res, file.path(resdir, "GEO_bulk_limma_110MP_all.csv"))

# Meta-analysis helper (fixed-effect inverse variance)
meta_one <- function(d) {
  d <- d[is.finite(logFC) & is.finite(SE) & SE > 0, ]
  if (nrow(d) == 0) return(NULL)
  if (nrow(d) == 1) {
    return(data.frame(gene = d$gene[1], k = 1, meta_logFC = d$logFC[1], meta_SE = d$SE[1], meta_P = d$P.Value[1],
                      I2 = NA_real_, direction_consistent = NA, datasets = d$dataset[1]))
  }
  m <- tryCatch(rma(yi = logFC, sei = SE, data = d, method = "FE"), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  data.frame(gene = d$gene[1], k = nrow(d), meta_logFC = as.numeric(m$beta), meta_SE = m$se,
             meta_P = m$pval, I2 = m$I2, direction_consistent = length(unique(sign(d$logFC))) == 1,
             datasets = paste(d$dataset, collapse = ";"))
}

run_meta <- function(comp_names) {
  d <- all_res[comparison %in% comp_names]
  sp <- split(d, d$gene)
  out <- rbindlist(lapply(sp, meta_one))
  out$FDR_meta <- p.adjust(out$meta_P, method = "BH")
  out[order(out$meta_P), ]
}
cscc_meta <- run_meta(c("GSE39001_CSCC", "GSE9750_CSCC", "GSE7803_CSCC", "GSE6473_CSCC"))
adc_meta <- run_meta(c("GSE39001_ADC", "GSE6473_ADC", "GSE145372_ADC"))
fwrite(cscc_meta, file.path(resdir, "GEO_CSCC_meta_110MP.csv"))
fwrite(adc_meta, file.path(resdir, "GEO_ADC_meta_110MP.csv"))

# Long table of per-dataset logFC and FDR for 110 genes
wide_lfc <- dcast(all_res[!grepl("_sens$", comparison)], gene ~ comparison, value.var = "logFC")
wide_fdr <- dcast(all_res[!grepl("_sens$", comparison)], gene ~ comparison, value.var = "FDR_110")
fwrite(wide_lfc, file.path(resdir, "GEO_110MP_logFC_wide.csv"))
fwrite(wide_fdr, file.path(resdir, "GEO_110MP_FDR_wide.csv"))

# MP score per sample (mean z-score across available 110 genes)
score_list <- list()
score_tests <- list()
datasets <- list(GSE39001 = c("CSCC", "ADC", "Normal"), GSE9750 = c("CSCC", "Normal"),
                 GSE7803 = c("CSCC", "Normal"), GSE6473 = c("CSCC", "ADC", "Normal"),
                 GSE145372 = c("ADC", "Normal"))
for (gse in names(datasets)) {
  gfile <- ifelse(gse %in% c("GSE39001", "GSE145372"), ifelse(gse == "GSE39001", "GSE39001_GPL201", gse), gse)
  expr <- fread(file.path(proc, paste0(gfile, "_symbol_expr.csv")), data.table = FALSE)
  rownames(expr) <- expr[[1]]; expr <- expr[, -1, drop = FALSE]
  meta <- fread(file.path(proc, paste0(gfile, "_metadata.csv")), data.table = FALSE)
  g <- intersect(genes, rownames(expr))
  meta <- meta[meta$GSM %in% colnames(expr), , drop = FALSE]
  mat <- as.matrix(expr[g, meta$GSM, drop = FALSE]); storage.mode(mat) <- "numeric"
  z <- t(scale(t(mat)))
  score <- colMeans(z, na.rm = TRUE)
  d <- data.frame(GSM = names(score), score = as.numeric(score), group = meta$group[match(names(score), meta$GSM)],
                  dataset = gse, n_genes = length(g))
  score_list[[gse]] <- d
  for (cg in setdiff(datasets[[gse]], "Normal")) {
    x <- d$score[d$group == cg]; y <- d$score[d$group == "Normal"]
    if (length(x) >= 3 && length(y) >= 3) {
      wt <- wilcox.test(x, y, exact = FALSE)
      tt <- t.test(x, y)
      score_tests[[paste(gse, cg)]] <- data.frame(dataset = gse, comparison = cg, n_case = length(x), n_ctrl = length(y),
        mean_case = mean(x), mean_ctrl = mean(y), diff = mean(x) - mean(y),
        wilcox_P = wt$p.value, t_P = tt$p.value, n_genes = length(g))
    }
  }
}
score_all <- rbindlist(score_list); fwrite(score_all, file.path(resdir, "GEO_MPscore_by_sample.csv"))
score_test <- rbindlist(score_tests); fwrite(score_test, file.path(resdir, "GEO_MPscore_group_tests.csv"))

# Volcano plots for meta CSCC and ADC
plot_volcano <- function(d, title, outprefix) {
  d$neglogP <- -log10(pmax(d$meta_P, 1e-300))
  d$sig <- ifelse(d$FDR_meta < 0.1 & abs(d$meta_logFC) > 0.25, "FDR<0.1", ifelse(d$meta_P < 0.05, "P<0.05", "NS"))
  p <- ggplot(d, aes(meta_logFC, neglogP)) +
    geom_point(aes(color = sig), size = 2.2, alpha = 0.85) +
    scale_color_manual(values = c("FDR<0.1" = "#B2182B", "P<0.05" = "#EF8A62", "NS" = "#9E9E9E")) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = 2, color = "grey55", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey55", linewidth = 0.4) +
    geom_text_repel(data = d[d$FDR_meta < 0.1 | d$meta_P < 0.01, ], aes(label = gene), size = 3, max.overlaps = 30) +
    labs(title = title, x = "Meta log2 fold change (tumor vs normal)", y = "-log10(meta P)") +
    theme_bw(base_size = 11) + theme(panel.grid = element_blank(), legend.position = "bottom", legend.title = element_blank())
  ggsave(file.path(figdir, paste0(outprefix, ".pdf")), p, width = 6.2, height = 4.6)
  ggsave(file.path(figdir, paste0(outprefix, ".png")), p, width = 6.2, height = 4.6, dpi = 300)
}
plot_volcano(cscc_meta, "GEO meta-analysis: CSCC vs normal (110 macropinocytosis genes)", "Fig01_volcano_GEO_CSCC_meta")
plot_volcano(adc_meta, "GEO meta-analysis: ADC vs normal (110 macropinocytosis genes)", "Fig02_volcano_GEO_ADC_meta")

cat("CSCC meta top genes:\n"); print(head(cscc_meta[, c("gene","k","meta_logFC","meta_P","FDR_meta","I2")], 15))
cat("\nADC meta top genes:\n"); print(head(adc_meta[, c("gene","k","meta_logFC","meta_P","FDR_meta","I2")], 15))
cat("\nMP score tests:\n"); print(score_test)