# 02c_prepare_sens3000.R
# Build 3000-HVG sensitivity matrices from frozen 5000-HVG inputs (same QC cells, same targets/110 MP genes).
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
in_dir <- file.path(up, "02_virtual_perturbation", "inputs")
res_dir <- file.path(up, "02_virtual_perturbation", "results")
mp <- unique(toupper(trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE)))); mp <- mp[mp != ""]
targets <- c("ITGB1", "ARPC1B", "ACTR2")
for (ds in c("SCC", "ADC")) {
  mat <- readRDS(file.path(in_dir, paste0(ds, "_counts_selected.rds")))
  hvg <- fread(file.path(in_dir, paste0(ds, "_hvg5000.txt")), data.table = FALSE)[[1]]
  sel <- unique(c(head(hvg, 3000), mp, targets))
  sel <- intersect(sel, rownames(mat))
  m2 <- mat[sel, , drop = FALSE]
  saveRDS(m2, file.path(in_dir, paste0(ds, "_counts_selected_sens3000.rds")))
  fwrite(data.frame(gene = sel), file.path(in_dir, paste0(ds, "_selected_genes_sens3000.txt")))
  cat(ds, "sens3000 matrix:", paste(dim(m2), collapse=" x "), "\n")
  rm(mat, m2); gc()
}