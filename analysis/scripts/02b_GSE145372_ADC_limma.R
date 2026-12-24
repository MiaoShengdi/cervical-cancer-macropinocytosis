# -*- coding: utf-8 -*-
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(data.table)
})

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
proc <- file.path(root, "data", "processed")
resdir <- file.path(root, "results")

genes <- toupper(trimws(readLines(file.path(root, "..", "巨胞饮相关基因列表.txt"), warn = FALSE)))
genes <- unique(genes[genes != ""])

counts <- fread(file.path(proc, "GSE145372_symbol_counts.csv"), data.table = FALSE)
rownames(counts) <- counts[[1]]; counts <- as.matrix(counts[, -1, drop = FALSE]); storage.mode(counts) <- "numeric"
meta <- fread(file.path(proc, "GSE145372_metadata.csv"), data.table = FALSE)
idx_case <- meta$GSM[meta$group == "ADC"]
idx_ctrl <- meta$GSM[meta$group == "Normal"]
idx <- c(idx_case, idx_ctrl)
counts <- counts[, idx, drop = FALSE]
grp <- factor(c(rep("ADC", length(idx_case)), rep("Normal", length(idx_ctrl))), levels = c("Normal", "ADC"))

y <- DGEList(counts = counts, group = grp)
keep <- filterByExpr(y, group = grp)
cat("Genes retained after filterByExpr:", sum(keep), "of", nrow(y), "\n")
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
design <- model.matrix(~ grp)
v <- voom(y, design)
fit <- eBayes(lmFit(v, design))
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
tt$gene <- rownames(tt)
tt$comparison <- "GSE145372_ADC"; tt$gse <- "GSE145372"; tt$n_case <- length(idx_case); tt$n_ctrl <- length(idx_ctrl)
tt$SE <- tt$logFC / tt$t
tt$FDR_110 <- p.adjust(tt$P.Value, method = "BH")
tt$dataset <- "GSE145372"
tt <- tt[tt$gene %in% genes, ]
tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "comparison", "gse", "n_case", "n_ctrl", "SE", "FDR_110", "dataset")]
fwrite(tt, file.path(resdir, "GSE145372_ADC_limma_voom.csv"))
cat("110 genes tested:", nrow(tt), "\n")
print(tt[tt$gene == "ITGB1", ])