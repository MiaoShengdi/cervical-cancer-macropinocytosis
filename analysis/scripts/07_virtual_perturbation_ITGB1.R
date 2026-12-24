# 07_virtual_perturbation_ITGB1.R
# In-silico KO / OE of ITGB1 in tumor macrophages using modified scTenifoldKnk (1.0.3 + overexpr patch)
# WT network built once per dataset; KO = zero out target outdegree; OE = 2x target outdegree weights
# (edge-level overexpression simulation; same logic as prior project's expfold=2, ifko="over")

args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_file))
project_dir <- dirname(script_dir)
lib_dir <- file.path(project_dir, "Rlib")
.libPaths(c(lib_dir, .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(scTenifoldNet)
  library(scTenifoldKnk)
  library(Matrix)
})
cat("scTenifoldKnk from:", find.package("scTenifoldKnk"), "\n")
cat("args:", paste(names(formals(scTenifoldKnk)), collapse = ", "), "\n")

out_dir <- file.path(project_dir, "results", "virtual_perturbation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- list(
  CSCC = list(
    rds = "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results/macrophages_SCC.rds",
    label = "CSCC"
  ),
  ADC = list(
    rds = "E:/宫颈癌巨胞饮(Macropinocytosis)探究/scRNA_巨噬细胞巨胞饮/results/macrophages_ADC.rds",
    label = "ADC"
  )
)

target_gene <- "ITGB1"
set.seed(123)

for (ds in names(datasets)) {
  info <- datasets[[ds]]
  cat("\n==============================\n")
  cat("Dataset:", ds, "\n")
  cat("Reading:", info$rds, "\n")
  obj <- readRDS(info$rds)
  obj <- subset(obj, subset = Type == "Treat")
  cat("Tumor macrophage cells:", ncol(obj), "\n")
  stopifnot(target_gene %in% rownames(obj))

  hvgs <- VariableFeatures(obj)
  if (length(hvgs) == 0) {
    obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 1500, verbose = FALSE)
    hvgs <- VariableFeatures(obj)
  }
  genes <- unique(c(target_gene, head(hvgs, 1500)))
  cat("Network genes:", length(genes), "\n")

  counts <- GetAssayData(obj, layer = "counts")
  data <- as.data.frame(as.matrix(counts[genes, , drop = FALSE]))
  rm(obj, counts); invisible(gc())

  t0 <- Sys.time()
  cat("Building WT networks (nNet=10, nCells=500, nComp=3)...\n")
  set.seed(123)
  WT_list <- makeNetworks(
    X = data, q = 0.9, nNet = 10, nCells = 500,
    scaleScores = TRUE, symmetric = FALSE, nComp = 3, nCores = 1
  )
  cat("makeNetworks done:", round(difftime(Sys.time(), t0, units = "mins"), 2), "min\n")

  WT <- tensorDecomposition(
    xList = WT_list, K = 3, maxError = 1e-5,
    maxIter = 1000, nDecimal = 3
  )$X
  WT <- scTenifoldKnk:::strictDirection(WT, lambda = 0)
  WT <- as.matrix(WT)
  diag(WT) <- 0
  WT <- t(WT)
  cat("WT network ready; dim:", dim(WT), "; nnz:", sum(WT != 0), "\n")
  rm(WT_list); invisible(gc())

  run_pert <- function(mode) {
    set.seed(123)
    pert <- WT
    if (mode == "KO") {
      pert[target_gene, ] <- 0
    } else if (mode == "OE") {
      pert[target_gene, ] <- pert[target_gene, ] * 2
    }
    cat("Running manifold alignment for", mode, "...\n")
    MA <- manifoldAlignment(WT, pert, d = 2, nCores = 1)
    DR <- scTenifoldKnk:::dRegulation(MA, target_gene)
    DR$gene <- as.character(DR$gene)
    DR <- DR[DR$gene != target_gene, ]
    DR$significant <- DR$p.adj < 0.05
    DR
  }

  dr_ko <- run_pert("KO")
  dr_oe <- run_pert("OE")

  write.csv(dr_ko, file.path(out_dir, paste0("ITGB1_", ds, "_KO_diffRegulation.csv")), row.names = FALSE)
  write.csv(dr_oe, file.path(out_dir, paste0("ITGB1_", ds, "_OE_diffRegulation.csv")), row.names = FALSE)
  write.table(dr_ko[dr_ko$p.adj < 0.05, ], file.path(out_dir, paste0("ITGB1_", ds, "_KO_sigDiff.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(dr_oe[dr_oe$p.adj < 0.05, ], file.path(out_dir, paste0("ITGB1_", ds, "_OE_sigDiff.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  cat(ds, "KO sig genes (p.adj<0.05):", sum(dr_ko$p.adj < 0.05), "\n")
  cat(ds, "OE sig genes (p.adj<0.05):", sum(dr_oe$p.adj < 0.05), "\n")
  cat("Elapsed total:", round(difftime(Sys.time(), t0, units = "mins"), 2), "min\n")
  writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0("sessionInfo_", ds, ".txt")))
  rm(data, WT, dr_ko, dr_oe); invisible(gc())
}

cat("\nALL DONE\n")