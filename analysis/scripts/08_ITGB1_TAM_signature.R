# 08_ITGB1_TAM_signature_fast.R
# ITGB1-high vs ITGB1-low tumor macrophage program (fast limma on log-normalized scRNA)
# and genome-wide co-expression correlation with ITGB1.
# Note: cell-level p-values are descriptive (single cells are not independent);
# the signature is used only for ranking/enrichment, not as a case-control test.

project_dir <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(limma)
})
out_dir <- file.path(project_dir, "results", "ITGB1_TAM_signature")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- list(
  CSCC = "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results/macrophages_SCC.rds",
  ADC  = "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results/macrophages_ADC.rds"
)

for (ds in names(datasets)) {
  cat("\n====", ds, "====\n")
  obj <- readRDS(datasets[[ds]])
  obj <- subset(obj, subset = Type == "Treat")
  obj <- NormalizeData(obj, verbose = FALSE)
  cnt <- GetAssayData(obj, layer = "counts")
  dat <- GetAssayData(obj, layer = "data")
  keep <- rowSums(cnt > 0) >= ceiling(0.05 * ncol(obj))
  keep["ITGB1"] <- TRUE
  cat("Genes kept (expressed in >=5% tumor macrophages):", sum(keep), "\n")

  x <- dat[keep, , drop = FALSE]
  itgb1 <- as.numeric(x["ITGB1", ])
  grp <- ifelse(itgb1 > median(itgb1), "high", "low")
  cat("ITGB1-positive fraction:", round(mean(itgb1 > 0), 4),
      "; median:", round(median(itgb1), 4), "; high/low n:", paste(table(grp), collapse = "/"), "\n")

  # Pearson correlation with ITGB1 (log-normalized)
  xd <- as.matrix(t(x))
  itgb1_c <- itgb1 - mean(itgb1)
  cors <- as.numeric(crossprod(xd, itgb1_c)) /
    (sqrt(colSums(xd^2) - colSums(xd)^2 / nrow(xd)) * sqrt(sum(itgb1_c^2)))
  names(cors) <- rownames(x)
  cor_df <- data.frame(gene = names(cors), cor_ITGB1 = cors)
  write.csv(cor_df, file.path(out_dir, paste0("ITGB1_TAM_correlation_", ds, ".csv")), row.names = FALSE)

  # group mean logFC + average expression
  m_high <- colMeans(xd[grp == "high", , drop = FALSE])
  m_low  <- colMeans(xd[grp == "low",  , drop = FALSE])
  avg_log2FC <- (m_high - m_low) / log(2)
  pct_high <- colMeans(xd[grp == "high", , drop = FALSE] > 0)
  pct_low  <- colMeans(xd[grp == "low",  , drop = FALSE] > 0)

  # fast limma on log-normalized values (descriptive ranking)
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(t(xd), design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
  res <- data.frame(
    gene = rownames(tt),
    avg_log2FC = tt$logFC,
    avg_expr = colMeans(xd),
    pct_high = pct_high[rownames(tt)],
    pct_low = pct_low[rownames(tt)],
    p_val = tt$P.Value,
    p_val_adj = tt$adj.P.Val,
    cor_ITGB1 = cors[rownames(tt)]
  )
  res <- res[order(res$avg_log2FC, decreasing = TRUE), ]
  write.csv(res, file.path(out_dir, paste0("ITGB1_high_vs_low_TAM_", ds, "_limma.csv")), row.names = FALSE)
  sig <- res[res$p_val_adj < 0.05 & abs(res$avg_log2FC) > 0.25, ]
  cat("Significant (padj<0.05, |log2FC|>0.25):", nrow(sig),
      " up:", sum(sig$avg_log2FC > 0), " down:", sum(sig$avg_log2FC < 0), "\n")
  write.csv(sig, file.path(out_dir, paste0("ITGB1_high_vs_low_TAM_", ds, "_sig.csv")), row.names = FALSE)
  cat("Top up:", paste(head(sig$gene[sig$avg_log2FC > 0], 15), collapse = ", "), "\n")
  cat("Top down:", paste(head(sig$gene[sig$avg_log2FC < 0], 15), collapse = ", "), "\n")

  rm(obj, cnt, dat, x, xd, fit, tt, res, sig); gc()
}
cat("DONE\n")