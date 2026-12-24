# -*- coding: utf-8 -*-
suppressPackageStartupMessages({library(limma); library(data.table); library(metafor)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
sens <- file.path(root, "sensitivity_bulk")
resdir <- file.path(root, "results")
genes <- unique(toupper(trimws(readLines(file.path(root, "..", "巨胞饮相关基因列表.txt"), warn = FALSE))))
genes <- genes[genes != ""]

run_one <- function(case_label, comparison, keep_groups = NULL) {
  expr <- fread(file.path(sens, "GSE63514_symbol_expr.csv"), data.table = FALSE)
  rownames(expr) <- expr[[1]]; expr <- expr[, -1, drop = FALSE]
  meta <- fread(file.path(sens, "GSE63514_metadata.csv"), data.table = FALSE)
  idx_case <- meta$GSM[meta$group == "CSCC"]
  if (!is.null(keep_groups)) idx_case <- idx_case[idx_case %in% keep_groups]
  idx_ctrl <- meta$GSM[meta$group == "Normal"]
  idx <- c(idx_case, idx_ctrl)
  mat <- as.matrix(expr[, idx, drop = FALSE]); storage.mode(mat) <- "numeric"
  grp <- factor(c(rep("CSCC", length(idx_case)), rep("Normal", length(idx_ctrl))), levels = c("Normal", "CSCC"))
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(mat, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt); tt$comparison <- comparison; tt$gse <- "GSE63514"
  tt$n_case <- length(idx_case); tt$n_ctrl <- length(idx_ctrl)
  tt <- tt[tt$gene %in% genes, ]
  tt$SE <- tt$logFC / tt$t
  tt$FDR_110 <- p.adjust(tt$P.Value, method = "BH")
  tt$dataset <- "GSE63514"
  tt
}
res_all <- run_one("all", "GSE63514_CSCC")
print(res_all[res_all$gene == "ITGB1", c("gene","logFC","SE","t","P.Value","adj.P.Val","FDR_110","n_case","n_ctrl")])
fwrite(res_all, file.path(sens, "GSE63514_CSCC_limma_110MP.csv"))

meta <- fread(file.path(sens, "GSE63514_metadata.csv"))
laser_gsm <- meta$GSM[meta$group == "CSCC" & grepl("laser", meta$dissection, ignore.case = TRUE)]
res_laser <- run_one("laser", "GSE63514_CSCC_laser_only", laser_gsm)
print(res_laser[res_laser$gene == "ITGB1", c("gene","logFC","SE","t","P.Value","adj.P.Val","FDR_110","n_case","n_ctrl")])
fwrite(res_laser, file.path(sens, "GSE63514_CSCC_laser_only_limma_110MP.csv"))

# Combine with existing CSCC cohorts (same fixed-effect inverse-variance approach)
all_old <- fread(file.path(resdir, "GEO_bulk_limma_110MP_all.csv"))
cscc_old <- all_old[comparison %in% c("GSE39001_CSCC","GSE9750_CSCC","GSE7803_CSCC","GSE6473_CSCC")]
cscc_new <- rbindlist(list(cscc_old, res_all), fill = TRUE)
meta_one <- function(d) {
  d <- d[is.finite(logFC) & is.finite(SE) & SE > 0, ]
  if (nrow(d) == 0) return(NULL)
  if (nrow(d) == 1) return(data.frame(gene=d$gene[1], k=1, meta_logFC=d$logFC[1], meta_SE=d$SE[1], meta_P=d$P.Value[1], I2=NA_real_, direction_consistent=NA, datasets=d$dataset[1]))
  m <- rma(yi=logFC, sei=SE, data=d, method="FE")
  data.frame(gene=d$gene[1], k=nrow(d), meta_logFC=as.numeric(m$beta), meta_SE=m$se, meta_P=m$pval, I2=m$I2,
             direction_consistent=length(unique(sign(d$logFC)))==1, datasets=paste(d$dataset, collapse=";"))
}
meta_new <- rbindlist(lapply(split(cscc_new, cscc_new$gene), meta_one))
meta_new$FDR_meta <- p.adjust(meta_new$meta_P, method="BH")
meta_new <- meta_new[order(meta_new$meta_P), ]
fwrite(meta_new, file.path(sens, "GEO_CSCC_meta_with_GSE63514_110MP.csv"))
print(meta_new[gene == "ITGB1"])
cat("\nTop 20 CSCC meta with GSE63514:\n")
print(head(meta_new[, .(gene,k,meta_logFC,meta_SE,meta_P,FDR_meta,I2,direction_consistent,datasets)], 20))