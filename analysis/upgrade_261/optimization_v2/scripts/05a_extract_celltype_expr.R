# Extract full-transcriptome mean expression and detection fraction by cell type in Treat samples
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
out_dir <- file.path(root, "多组学整合_巨胞饮", "upgrade_261", "optimization_v2", "05_nichenet", "inputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (ds in c("SCC", "ADC")) {
  cn <- ifelse(ds == "SCC", "鳞癌单细胞", "腺癌单细胞")
  f <- file.path(root, cn, "Seurat.Rdata")
  cat("\nLoading", f, "\n")
  e <- new.env(); nm <- load(f, envir = e); obj <- e[[nm[1]]]
  meta <- obj@meta.data
  ct <- setNames(as.character(meta$cellType), rownames(meta))
  mal_label <- setdiff(grep("mal", unique(ct), value = TRUE, ignore.case = TRUE), "Normal epi")[1]
  cat("malignant label:", mal_label, "; cellType values:", paste(unique(ct), collapse = " | "), "\n")
  ct[ct %in% c(mal_label, "Normal epi")] <- "epithelial"
  keep_types <- c("macrophages", "epithelial", "fibroblasts", "endothelial cells", "SMC")
  keep_types <- keep_types[keep_types %in% unique(ct)]
  sel <- rownames(meta)[meta$Type == "Treat" & ct %in% keep_types]
  cat(ds, "Treat cells selected:", length(sel), "\n")
  print(table(ct[sel]))
  dat <- GetAssayData(obj, assay = "RNA", layer = "data")
  A <- dat[, sel, drop = FALSE]
  fac <- factor(ct[sel], levels = keep_types)
  X <- sparse.model.matrix(~ 0 + fac)
  colnames(X) <- keep_types
  n <- colSums(X)
  S <- as.matrix(A %*% X)
  P <- as.matrix((A > 0) %*% X)
  mean_expr <- sweep(S, 2, n, "/")
  pct_expr <- sweep(P, 2, n, "/")
  rownames(mean_expr) <- rownames(dat); rownames(pct_expr) <- rownames(dat)
  saveRDS(list(mean_expr = mean_expr, pct_expr = pct_expr, n_cells = n, genes = rownames(dat)),
          file.path(out_dir, paste0(ds, "_Treat_celltype_expr.rds")))
  cat(ds, "saved:", dim(mean_expr), "\n")
  rm(obj, e, dat, A, X, S, P, mean_expr, pct_expr); gc()
}