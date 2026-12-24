# Export author-derived tumor-state / CAF neighbourhood annotations for the independent section.
suppressPackageStartupMessages(library(Seurat))
V8 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation"
obj <- readRDS(file.path(V8, "data/independent_spatial/scidb11624/spatial.rds"))
md <- obj@meta.data
keep <- c("SpotType2", "Malignant_type", "CAF_MMP11", "CAF_MMP11_scaled", "CAF_MMP11_neighborhood",
          "Community_Fibroblast", "Community_Macro", "Community_CD4.T", "Community_CD8.T",
          "Community_DC", "Community_B", "Community_Endothelial", "Community_Squamous",
          "Community_Mast", "Community_Myocyte", "Community_Neutrophil", "Community_NK",
          "Community_Glandular")
df <- data.frame(spot_id=rownames(md), md[, intersect(keep, colnames(md))], check.names=FALSE)
out <- file.path(V8, "results/spatial_independent_validation/ind_author_ecosystem_annotations.csv")
write.csv(df, out, row.names=FALSE)
cat("wrote", out, "rows", nrow(df), "\n")
cat("SpotType2 counts:\n"); print(table(df$SpotType2, useNA="ifany"))
cat("CAF_MMP11_neighborhood non-NA by SpotType2:\n")
print(table(!is.na(df$CAF_MMP11_neighborhood), df$SpotType2))