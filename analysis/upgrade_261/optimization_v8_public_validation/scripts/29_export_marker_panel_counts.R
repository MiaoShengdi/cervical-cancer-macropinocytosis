# Export marker-panel genes not already in the selected independent-section matrix.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
V8 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation"
IND <- file.path(V8, "results/spatial_independent_validation")
obj <- readRDS(file.path(V8, "data/independent_spatial/scidb11624/spatial.rds"))
counts <- as(LayerData(obj, assay="RNA", layer="counts"), "dgCMatrix")
sel_spots <- readLines(file.path(IND, "ind_selected_spots.txt"))
stopifnot(identical(colnames(counts), sel_spots))
existing <- readLines(file.path(IND, "ind_selected_genes.txt"))
panel <- c(
  "CD68","C1QA","C1QB","CD163","LYZ","CSF1R","FCGR3A","MSR1","MRC1","ITGAM","CD14","AIF1",
  "CD1C","CLEC9A","LAMP3","ITGAX","BATF3","FLT3","CD83","CCR7",
  "COL1A1","COL1A2","DCN","LUM","MMP11","POSTN","FAP","PDGFRB","ACTA2","COL3A1","CTHRC1","SFRP2",
  "EPCAM","KRT5","KRT14","KRT17","KRT19","TP63","KRT6A","KRT13","KRT4",
  "CD3D","CD3E","CD2","TRAC","CD4","CD8A",
  "PECAM1","VWF","CDH5","CLDN5","PLVAP"
)
panel <- unique(panel)
add <- setdiff(intersect(panel, rownames(counts)), existing)
absent <- setdiff(panel, rownames(counts))
cat("panel genes:", length(panel), "present:", length(intersect(panel, rownames(counts))),
    "already selected:", length(intersect(panel, existing)), "to export:", length(add), "\n")
if (length(absent)) cat("absent:", paste(absent, collapse=", "), "\n")
sub <- counts[add, , drop=FALSE]
writeMM(sub, file.path(IND, "ind_marker_panel_counts.mtx"))
writeLines(add, file.path(IND, "ind_marker_panel_genes.txt"))
writeLines(colnames(sub), file.path(IND, "ind_marker_panel_spots.txt"))
cat("saved", nrow(sub), "x", ncol(sub), "marker panel matrix\n")