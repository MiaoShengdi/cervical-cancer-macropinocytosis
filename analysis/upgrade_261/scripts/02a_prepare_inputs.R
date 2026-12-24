# 02a_prepare_inputs.R
# Freeze one QC'd count matrix and one 5000-HVG + forced-panel gene set per subtype.
# This guarantees KO and OE (and multiple candidate genes) reuse exactly the same WT inputs.
suppressPackageStartupMessages({
  library(Seurat)
  library(scTenifoldNet)
  library(msigdbr)
  library(Matrix)
  library(data.table)
})

root <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究"
proj <- file.path(root, "多组学整合_巨胞饮")
up <- file.path(proj, "upgrade_261")
in_dir <- file.path(up, "02_virtual_perturbation", "inputs"); dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
res_dir <- file.path(up, "02_virtual_perturbation", "results"); dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
log_dir <- file.path(up, "logs")
sink(file.path(log_dir, "02a_prepare_inputs.log"), split = TRUE)
cat("=== Prepare virtual perturbation inputs:", as.character(Sys.time()), "===\n")

mp_genes <- unique(toupper(trimws(readLines(file.path(root, "巨胞饮相关基因列表.txt"), warn = FALSE))))
mp_genes <- mp_genes[mp_genes != ""]
targets <- c("ITGB1", "ARPC1B", "ACTR2")

select_sets <- list(
  H = c("HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_COMPLEMENT",
        "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_HYPOXIA",
        "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_INFLAMMATORY_RESPONSE",
        "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
        "HALLMARK_MTORC1_SIGNALING", "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
        "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
        "HALLMARK_APOPTOSIS", "HALLMARK_GLYCOLYSIS"),
  R = c("REACTOME_INTEGRIN_SIGNALING", "REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS",
        "REACTOME_RHO_GTPASE_CYCLE", "REACTOME_RHO_GTPASE_EFFECTORS",
        "REACTOME_RHO_GTPASES_ACTIVATE_WASPS_AND_WAVES", "REACTOME_RHO_GTPASES_ACTIVATE_PAKS",
        "REACTOME_RHO_GTPASES_ACTIVATE_FORMINS",
        "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
        "REACTOME_ANTIGEN_PRESENTATION_FOLDING_ASSEMBLY_AND_PEPTIDE_LOADING_OF_CLASS_I_MHC",
        "REACTOME_CROSS_PRESENTATION_OF_PARTICULATE_EXOGENOUS_ANTIGENS_PHAGOSOMES",
        "REACTOME_INTERFERON_SIGNALING", "REACTOME_INTERFERON_GAMMA_SIGNALING",
        "REACTOME_LYSOSOME_VESICLE_BIOGENESIS"),
  K = c("KEGG_FOCAL_ADHESION", "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON", "KEGG_LYSOSOME",
        "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION", "KEGG_FC_GAMMA_R_MEDIATED_PHAGOCYTOSIS",
        "KEGG_ENDOCYTOSIS", "KEGG_CHEMOKINE_SIGNALING_PATHWAY", "KEGG_JAK_STAT_SIGNALING_PATHWAY",
        "KEGG_MTOR_SIGNALING_PATHWAY", "KEGG_NOD_LIKE_RECEPTOR_SIGNALING_PATHWAY",
        "KEGG_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY")
)

cat("Fetching MSigDB sets...\n")
msig_h <- msigdbr(species = "Homo sapiens", collection = "H")
msig_r <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
msig_k <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
get_genes <- function(df, sets) {
  nm <- as.character(df[["gs_name"]]); gs <- as.character(df[["gene_symbol"]])
  unique(gs[nm %in% sets])
}
panel <- unique(c(get_genes(msig_h, select_sets$H),
                  get_genes(msig_r, select_sets$R),
                  get_genes(msig_k, select_sets$K)))
panel <- toupper(panel)
cat("Pathway panel union genes:", length(panel), "\n")
fwrite(data.frame(gene = sort(panel)), file.path(res_dir, "pathway_panel_union_genes.txt"))

prepare_one <- function(subtype, rds_file) {
  cat("\n=== Subtype:", subtype, "===\n")
  obj <- readRDS(rds_file)
  cat("Loaded object:", nrow(obj), "genes x", ncol(obj), "cells; Type table:\n")
  print(table(obj$Type))
  obj <- subset(obj, subset = Type == "Treat")
  cat("Treat cells:", ncol(obj), "\n")
  counts_full <- GetAssayData(obj, assay = "RNA", layer = "counts")
  counts_full <- as(counts_full, "dgCMatrix")

  cat("Running scQC on full Treat count matrix (minLibSize=500, maxMTratio=0.1, minPCT=0)...\n")
  counts_qc <- scTenifoldNet::scQC(counts_full, minLibSize = 500, removeOutlierCells = TRUE,
                                   minPCT = 0, maxMTratio = 0.1)
  qc_cells <- colnames(counts_qc)
  cat("QC retained:", nrow(counts_qc), "genes x", length(qc_cells), "cells\n")

  # HVG on QC'd cells using the original Seurat object (normalized data layer present)
  obj_qc <- subset(obj, cells = qc_cells)
  obj_qc <- FindVariableFeatures(obj_qc, selection.method = "vst", nfeatures = 5000, verbose = FALSE)
  hvgs <- VariableFeatures(obj_qc)
  cat("HVG:", length(hvgs), "\n")

  dat <- GetAssayData(obj_qc, assay = "RNA", layer = "data")
  dat <- dat[, qc_cells, drop = FALSE]
  # variance ranking of pathway panel genes among QC'd cells
  avail_panel <- intersect(panel, rownames(dat))
  x <- as.matrix(dat[avail_panel, , drop = FALSE])
  v <- apply(x, 1, var)
  v <- sort(v, decreasing = TRUE)
  extra_panel <- names(v)
  extra_panel <- head(setdiff(extra_panel, union(hvgs, c(mp_genes, targets))), 250)

  selected <- unique(c(hvgs, mp_genes, targets, extra_panel))
  selected <- selected[selected %in% rownames(counts_qc)]
  # drop genes all-zero in the frozen QC matrix (except report)
  nz <- rowSums(counts_qc[selected, qc_cells, drop = FALSE] != 0) > 0
  dropped_zero <- selected[!nz]
  selected <- selected[nz]
  cat("Selected genes:", length(selected), "; dropped all-zero:", length(dropped_zero), "\n")
  if (any(c("ITGB1", "ARPC1B", "ACTR2") %in% selected)) {
    cat("Targets present:", paste(intersect(c("ITGB1", "ARPC1B", "ACTR2"), selected), collapse = ", "), "\n")
  } else cat("WARNING: no target present\n")
  cat("110 MP genes in selected:", sum(selected %in% mp_genes), "/", length(mp_genes), "\n")
  cat("Pathway panel genes in selected:", sum(selected %in% panel), "/", length(panel), "\n")

  mat <- counts_qc[selected, qc_cells, drop = FALSE]
  mat <- as(mat, "dgCMatrix")
  # freeze matrix and metadata
  out_rds <- file.path(in_dir, paste0(subtype, "_counts_selected.rds"))
  saveRDS(mat, out_rds, compress = FALSE)
  fwrite(data.frame(gene = selected), file.path(in_dir, paste0(subtype, "_selected_genes.txt")))
  fwrite(data.frame(gene = hvgs), file.path(in_dir, paste0(subtype, "_hvg5000.txt")))
  fwrite(data.frame(gene = extra_panel), file.path(in_dir, paste0(subtype, "_extra_pathway_panel_top250.txt")))
  meta <- as.data.frame(obj_qc[[]])
  meta$cell <- rownames(meta)
  fwrite(meta, file.path(in_dir, paste0(subtype, "_cell_metadata.csv")), row.names = FALSE)

  summ <- data.frame(subtype = subtype,
                     cells_before_qc = ncol(counts_full), cells_after_qc = ncol(counts_qc),
                     genes_before_qc = nrow(counts_full), genes_after_qc = nrow(counts_qc),
                     n_hvg = length(hvgs), n_extra_panel = length(extra_panel),
                     n_selected = length(selected), n_zero_dropped = length(dropped_zero),
                     n_110MP_selected = sum(selected %in% mp_genes),
                     n_panel_selected = sum(selected %in% panel),
                     targets_present = paste(intersect(targets, selected), collapse = ";"),
                     ITGB1_mean_count = mean(mat["ITGB1", ]),
                     ARPC1B_mean_count = mean(mat["ARPC1B", ]),
                     ACTR2_mean_count = mean(mat["ACTR2", ]),
                     stringsAsFactors = FALSE)
  cat("Saved:", out_rds, " dim:", paste(dim(mat), collapse = " x "), "\n")
  rm(obj, obj_qc, counts_full, dat, mat); gc()
  summ
}

s1 <- prepare_one("SCC", file.path(root, "scRNA_巨噬细胞巨胞饮", "results", "macrophages_SCC.rds"))
s2 <- prepare_one("ADC", file.path(root, "scRNA_巨噬细胞巨胞饮", "results", "macrophages_ADC.rds"))
summ <- rbind(s1, s2)
fwrite(summ, file.path(res_dir, "virtual_input_summary.csv"))
cat("\nSummary:\n"); print(summ)
cat("\n=== Done:", as.character(Sys.time()), "===\n")
sink()