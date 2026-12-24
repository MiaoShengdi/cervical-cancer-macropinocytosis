# 00_audit.R
# Audit input data and write manifest without modifying raw files.
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up_root <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
log_dir <- file.path(up_root, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

sink(file.path(log_dir, "00_audit.log"), split = TRUE)
cat("=== Audit started:", as.character(Sys.time()), "===\n")

# 1. Macrophage objects
for (ds in c("SCC", "ADC")) {
  f <- file.path(root, "scRNA_巨噬细胞巨胞饮", "results", paste0("macrophages_", ds, ".rds"))
  cat("\n--- Macrophage", ds, "---\n")
  cat("file exists:", file.exists(f), " size MB:", round(file.info(f)$size / 1024^2, 2), "\n")
  o <- readRDS(f)
  md <- o@meta.data
  cat("dim:", nrow(o), "genes x", ncol(o), "cells\n")
  cat("Type table:\n"); print(table(md[["Type"]], useNA = "ifany"))
  cat("orig.ident x Type:\n"); print(table(md[["orig.ident"]], md[["Type"]]))
  cat("cellType table:\n"); print(table(md[["cellType"]], useNA = "ifany"))
  cat("layers:", paste(Layers(o[["RNA"]]), collapse = ","), "\n")
  cat("reductions:", paste(Reductions(o), collapse = ","), "\n")
  target <- c("ITGB1", "ARPC1B", "ACTR2", "ARPC2", "ARPC3", "ARPC4", "ARPC5", "ACTR3", "WASF2", "NCKAP1", "CYFIP1", "RAC1", "CDC42")
  cat("target/complex genes present:", paste(intersect(target, rownames(o)), collapse = ","), "\n")
  rm(o); gc()
}

# 2. Full scRNA objects: metadata only (load, summarize, remove)
for (ds in c("SCC", "ADC")) {
  f <- file.path(root, paste0(ifelse(ds == "SCC", "鳞癌单细胞", "腺癌单细胞"), "Seurat.Rdata"))
  cat("\n--- Full scRNA", ds, "---\n")
  cat("file exists:", file.exists(f), " size MB:", round(file.info(f)$size / 1024^2, 2), "\n")
  if (file.exists(f)) {
    e <- new.env()
    loaded <- load(f, envir = e)
    cat("loaded objects:", paste(loaded, collapse = ","), "\n")
    if ("pbmc" %in% loaded) {
      o <- e$pbmc
      md <- o@meta.data
      cat("dim:", nrow(o), "genes x", ncol(o), "cells\n")
      cat("metadata cols:", paste(colnames(md), collapse = ","), "\n")
      for (col in c("Type", "cellType", "orig.ident", "Sample")) {
        if (col %in% colnames(md)) {
          cat("table", col, ":\n"); print(table(md[[col]], useNA = "ifany"))
        }
      }
      if (all(c("cellType", "Type") %in% colnames(md))) {
        cat("cellType x Type:\n"); print(table(md[["cellType"]], md[["Type"]]))
      }
      cat("layers:", paste(Layers(o[["RNA"]]), collapse = ","), "\n")
      rm(o)
    }
    rm(list = loaded, envir = e); rm(e); gc()
  }
}

# 3. Bulk processed matrices
cat("\n--- Bulk processed matrices ---\n")
proc_dir <- file.path(root, "多组学整合_巨胞饮", "data", "processed")
for (f in list.files(proc_dir, pattern = "_symbol_expr\\.csv$", full.names = TRUE)) {
  dt <- fread(f, nrows = 5)
  cat(basename(f), " first cols:", paste(head(colnames(dt), 8), collapse = ","), "\n")
}

# 4. TCGA files
cat("\n--- TCGA files ---\n")
for (f in c("E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证/data/CESC_HiSeqV2.gz",
            "E:/hsil/论文决定后续分析数据/6.预后分析/data/TCGA_CESC_prognosis_analysis.csv")) {
  cat(f, "exists:", file.exists(f), "size MB:", round(file.info(f)$size / 1024^2, 2), "\n")
}

# 5. 110 MP gene list
mp <- trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE))
mp <- unique(toupper(mp[mp != ""]))
cat("\n110 MP genes:", length(mp), "\n")

# 6. Write manifest
manifest <- data.frame(
  item = c("macrophage_SCC", "macrophage_ADC", "full_scRNA_SCC", "full_scRNA_ADC",
           "TCGA_expr", "TCGA_clinical", "MP_gene_list"),
  path = c(
    file.path(root, "scRNA_巨噬细胞巨胞饮", "results", "macrophages_SCC.rds"),
    file.path(root, "scRNA_巨噬细胞巨胞饮", "results", "macrophages_ADC.rds"),
    file.path(root, "鳞癌单细胞", "Seurat.Rdata"),
    file.path(root, "腺癌单细胞", "Seurat.Rdata"),
    "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证/data/CESC_HiSeqV2.gz",
    "E:/hsil/论文决定后续分析数据/6.预后分析/data/TCGA_CESC_prognosis_analysis.csv",
    file.path(root, "巨胞饮相关基因列表.txt")
  ),
  exists = TRUE,
  stringsAsFactors = FALSE
)
manifest$exists <- file.exists(manifest$path)
manifest$size_MB <- round(file.info(manifest$path)$size / 1024^2, 2)
fwrite(manifest, file.path(up_root, "analysis_manifest.csv"))
cat("\nManifest written.\n")
cat("=== Audit done:", as.character(Sys.time()), "===\n")
sink()