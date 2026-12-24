# -*- coding: utf-8 -*-
suppressPackageStartupMessages({library(data.table); library(metafor)})
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮"
sens <- file.path(root, "sensitivity_bulk")
resdir <- file.path(root, "results")
all_old <- fread(file.path(resdir, "GEO_bulk_limma_110MP_all.csv"))
cscc_old <- all_old[comparison %in% c("GSE39001_CSCC","GSE9750_CSCC","GSE7803_CSCC","GSE6473_CSCC")]
run_meta <- function(newfile, outfile) {
  newres <- fread(file.path(sens, newfile))
  d0 <- rbindlist(list(cscc_old, newres), fill = TRUE)
  meta_one <- function(d) {
    d <- d[is.finite(logFC) & is.finite(SE) & SE > 0, ]
    if (nrow(d) == 0) return(NULL)
    if (nrow(d) == 1) return(data.frame(gene=d$gene[1], k=1, meta_logFC=d$logFC[1], meta_SE=d$SE[1], meta_P=d$P.Value[1], I2=NA_real_, direction_consistent=NA, datasets=d$dataset[1]))
    m <- rma(yi=logFC, sei=SE, data=d, method="FE")
    data.frame(gene=d$gene[1], k=nrow(d), meta_logFC=as.numeric(m$beta), meta_SE=m$se, meta_P=m$pval, I2=m$I2,
               direction_consistent=length(unique(sign(d$logFC)))==1, datasets=paste(d$dataset, collapse=";"))
  }
  out <- rbindlist(lapply(split(d0, d0$gene), meta_one))
  out$FDR_meta <- p.adjust(out$meta_P, method="BH")
  out <- out[order(out$meta_P), ]
  fwrite(out, file.path(sens, outfile))
  print(out[gene %in% c("ITGB1","ACTR3","SLC38A7","ITGB3","PIK3CA"), .(gene,k,meta_logFC,meta_SE,meta_P,FDR_meta,I2,direction_consistent,datasets)])
}
cat("=== laser-only 20 vs 24 ===\n")
run_meta("GSE63514_CSCC_laser_only_limma_110MP.csv", "GEO_CSCC_meta_with_GSE63514_laser_only_110MP.csv")