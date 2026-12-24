# 03b_cellchat.R
# CellChat on full single-cell object: tumor/stroma -> macrophage communication.
# Usage: Rscript 03b_cellchat.R <SCC|ADC>
suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 03b_cellchat.R <SCC|ADC>")
ds <- args[1]
root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
up <- file.path(root, "多组学整合_巨胞饮", "upgrade_261")
out_dir <- file.path(up, "03_upstream_regulation", "cellchat"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(up, "logs", paste0("03b_cellchat_", ds, ".log"))
sink(log_file, split = TRUE)
cat("=== CellChat", ds, "start", as.character(Sys.time()), "===\n")
set.seed(2026)

cn <- ifelse(ds == "SCC", "鳞癌", "腺癌")
f <- file.path(root, paste0(cn, "单细胞"), "Seurat.Rdata")
e <- new.env(); nm <- load(f, envir = e); obj <- e[[nm[1]]]
cat("Loaded full object:", dim(obj), "\n")

# harmonize epithelial label; keep TME populations
meta <- obj@meta.data
mal_label <- grep("mal$", unique(meta$cellType), value = TRUE)[1]
cat("malignant label:", mal_label, "\n")
# use exact levels present
ct <- setNames(as.character(meta$cellType), rownames(meta))
cat("cellType levels:", paste(unique(ct), collapse = " | "), "\n")
ct[ct %in% c(mal_label, "Normal epi")] <- "epithelial"
keep_types <- c("macrophages", "epithelial", "fibroblasts", "endothelial cells", "SMC")
keep_types <- keep_types[keep_types %in% unique(ct)]
cat("keep types:", paste(keep_types, collapse = ", "), "\n")

for (grp in c("Treat", "Control")) {
  rds_file <- file.path(out_dir, paste0("cellchat_", ds, "_", grp, ".rds"))
  if (file.exists(rds_file)) {
    cat("\n--- Reusing existing", rds_file, "---\n")
    cellchat <- readRDS(rds_file)
  } else {
  cells_grp <- colnames(obj)[meta$Type == grp]
  ct_g <- ct[cells_grp]
  set.seed(2026)
  sel <- unlist(lapply(keep_types, function(tp) {
    ids <- cells_grp[ct_g == tp]
    if (length(ids) > 700 && tp != "macrophages") ids <- sample(ids, 700)
    ids
  }))
  cat("\n---", grp, "cells:", length(sel), "---\n")
  print(table(ct[sel]))
  sub <- subset(obj, cells = sel)
  sub$celltype_cf <- factor(ct[colnames(sub)], levels = keep_types)
  # ensure data layer exists
  if (!"data" %in% Layers(sub[["RNA"]])) {
    sub <- NormalizeData(sub, verbose = FALSE)
  }
  mat <- GetAssayData(sub, assay = "RNA", layer = "data")
  meta_sub <- sub@meta.data
  cellchat <- createCellChat(object = mat, meta = meta_sub, group.by = "celltype_cf", datatype = "RNA")
  cellchat@DB <- CellChatDB.human
  cellchat <- subsetData(cellchat, features = NULL)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- computeCommunProb(cellchat, type = "triMean", population.size = FALSE, nboot = 100)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  saveRDS(cellchat, file.path(out_dir, paste0("cellchat_", ds, "_", grp, ".rds")))
  rm(sub); gc()
  }
  # extract all significant LR probabilities
  prob <- cellchat@net$prob
  pval <- cellchat@net$pval
  if (is.null(prob)) {
    cat("No net prob for", grp, "\n"); next
  }
  arr <- as.data.frame.table(prob, responseName = "prob", stringsAsFactors = FALSE)
  names(arr) <- c("source", "target", "interaction_name", "prob")
  pv <- as.data.frame.table(pval, responseName = "pval", stringsAsFactors = FALSE)
  names(pv) <- c("source", "target", "interaction_name", "pval")
  lr <- as.data.table(cellchat@LR$LRsig)
  arr <- merge(arr, pv, by = c("source", "target", "interaction_name"), all.x = TRUE)
  arr <- merge(arr, lr[, .(interaction_name, pathway_name, ligand, receptor, annotation)], by = "interaction_name", all.x = TRUE)
  arr <- arr[arr$source != arr$target & !is.na(arr$prob) & arr$prob > 0, ]
  fwrite(arr, file.path(out_dir, paste0("cellchat_", ds, "_", grp, "_all_LR.csv")))
  # target macrophage and focus on integrin/ECM-related pathways/genes
  mac <- arr[arr$target == "macrophages", ]
  fwrite(mac, file.path(out_dir, paste0("cellchat_", ds, "_", grp, "_to_macrophage_LR.csv")))
  cat("saved LR rows:", nrow(arr), "; to macrophage:", nrow(mac), "\n")
  if (nrow(mac) > 0) {
    mac <- mac[order(-mac$prob), ]
    cat("Top to macrophage:\n")
    print(head(mac[, c("source", "interaction_name", "pathway_name", "ligand", "receptor", "prob", "pval")], 15))
  }
  rm(cellchat); gc()
}
cat("=== Done", as.character(Sys.time()), "===\n")
sink()