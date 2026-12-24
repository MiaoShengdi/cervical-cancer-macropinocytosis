# Inspect the independent CSCC Stereo-seq processed object from Science Data Bank 10.57760/sciencedb.11624
suppressPackageStartupMessages(library(Seurat))
infile <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation/data/independent_spatial/scidb11624/spatial.rds"
obj <- readRDS(infile)
cat("CLASS:", paste(class(obj), collapse=","), "\n")
if (inherits(obj, "Seurat")) {
  cat("DIM:", paste(dim(obj), collapse=" x "), "\n")
  cat("ASSAYS:", paste(names(obj@assays), collapse=","), "\n")
  cat("REDUCTIONS:", paste(names(obj@reductions), collapse=","), "\n")
  cat("META COLS:", paste(colnames(obj@meta.data), collapse=","), "\n")
  print(head(obj@meta.data, 3))
  cat("CANDIDATES:", paste(intersect(c("ITGB1","ARPC1B","ACTR2","CD68","C1QA","COL1A1","DCN","EPCAM","KRT5","ACTA2"), rownames(obj)), collapse=","), "\n")
  cat("IMAGES:", paste(names(obj@images), collapse=","), "\n")
  for (im in names(obj@images)) {
    cat("IMAGE", im, "coords cols:", paste(colnames(obj@images[[im]]@coordinates), collapse=","), " dim:", paste(dim(obj@images[[im]]@coordinates), collapse="x"), "\n")
  }
} else if (is.data.frame(obj)) {
  cat("DIM:", paste(dim(obj), collapse=" x "), "\n")
  cat("COLS:", paste(colnames(obj), collapse=","), "\n")
  print(head(obj[, 1:min(8, ncol(obj))], 3))
} else {
  cat("NAMES:", paste(names(obj), collapse=","), "\n")
  str(obj, max.level=2)
}
cat("SESSION:\n"); print(sessionInfo())