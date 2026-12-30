# Extract all-gene malignant/normal summary statistics from the independent Stereo-seq section.
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
base <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261"
rds <- file.path(base, "optimization_v8_public_validation/data/independent_spatial/scidb11624/spatial.rds")
outdir <- file.path(base, "08_manuscript/v41_high_density/source_tables")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(rds)
counts <- LayerData(x, assay = "RNA", layer = "counts")
lib <- x@meta.data$nCount_RNA
spot <- as.character(x@meta.data$SpotType)
cat("spots:", length(spot), "malignant:", sum(spot == "Malignant", na.rm = TRUE), "normal:", sum(spot == "Normal", na.rm = TRUE), "\n")
stopifnot(ncol(counts) == length(spot))
norm <- counts %*% Diagonal(x = 10000 / as.numeric(lib))
norm@x <- log1p(norm@x)
mal <- which(spot == "Malignant")
nor <- which(spot == "Normal")
res <- data.frame(
  gene = rownames(counts),
  mean_all = Matrix::rowMeans(norm),
  detection_all = Matrix::rowMeans(counts > 0),
  mean_malignant = Matrix::rowMeans(norm[, mal, drop = FALSE]),
  mean_normal = Matrix::rowMeans(norm[, nor, drop = FALSE]),
  detection_malignant = Matrix::rowMeans(counts[, mal, drop = FALSE] > 0),
  detection_normal = Matrix::rowMeans(counts[, nor, drop = FALSE] > 0),
  stringsAsFactors = FALSE
)
res$diff_malignant_minus_normal <- res$mean_malignant - res$mean_normal
norm2 <- norm
norm2@x <- norm2@x^2
res$sd_all <- sqrt(pmax(Matrix::rowMeans(norm2) - res$mean_all^2, 0))
res$standardized_diff <- res$diff_malignant_minus_normal / pmax(res$sd_all, 1e-12)
write.csv(res, file.path(outdir, "v41_ind_all_gene_malignant_normal_summary.csv"), row.names = FALSE)
cat("wrote", nrow(res), "genes\n")