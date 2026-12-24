# Export external-reference marker counts from the independent spatial object (counts layer).
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
V8 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation"
IND <- file.path(V8, "results/spatial_independent_validation")
obj <- readRDS(file.path(V8, "data/independent_spatial/scidb11624/spatial.rds"))
counts <- as(LayerData(obj, assay="RNA", layer="counts"), "dgCMatrix")
sel_spots <- readLines(file.path(IND, "ind_selected_spots.txt"))
stopifnot(identical(colnames(counts), sel_spots))
markers <- read.csv(file.path(V8, "results/spatial_external_ref_filtered/external_ref_filtered_markers.csv"),
                    stringsAsFactors=FALSE)
genes <- unique(markers$gene)
present <- intersect(genes, rownames(counts))
missing_in_obj <- setdiff(genes, rownames(counts))
existing <- readLines(file.path(IND, "ind_selected_genes.txt"))
add <- setdiff(present, existing)
cat("external markers:", length(genes), "present in object:", length(present),
    "already in selected matrix:", length(intersect(present, existing)),
    "to export:", length(add), "absent from object:", length(missing_in_obj), "\n")
if (length(missing_in_obj)) cat("absent:", paste(missing_in_obj, collapse=", "), "\n")
sub <- counts[add, , drop=FALSE]
writeMM(sub, file.path(IND, "ind_external_marker_counts.mtx"))
writeLines(add, file.path(IND, "ind_external_marker_genes.txt"))
writeLines(colnames(sub), file.path(IND, "ind_external_marker_spots.txt"))
cat("saved", nrow(sub), "x", ncol(sub), "marker count matrix\n")