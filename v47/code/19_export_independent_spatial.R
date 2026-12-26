# Export selected count matrix, spot metadata and expression-matched control genes
# from the independent CSCC Stereo-seq object (10.57760/sciencedb.11624).
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

V8 <- "E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation"
DATA <- file.path(V8, "data/independent_spatial/scidb11624")
OUT <- file.path(V8, "results/spatial_independent_validation")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

obj <- readRDS(file.path(DATA, "spatial.rds"))
counts <- LayerData(obj, assay="RNA", layer="counts")
counts <- as(counts, "dgCMatrix")
md <- obj@meta.data
stopifnot(identical(colnames(counts), rownames(md)))
cat("counts:", dim(counts), "sum:", sum(counts), "\n")

lib <- colSums(counts)
sm <- summary(counts)
cat("nonzero entries:", nrow(sm), "\n")
lval <- log1p(sm$x * 10000 / pmax(lib[sm$j], 1))
rs <- rowsum(lval, sm$i, reorder=FALSE)
mean_log <- numeric(nrow(counts))
mean_log[as.integer(rownames(rs))] <- as.numeric(rs[,1]) / ncol(counts)
detect <- tabulate(sm$i, nbins=nrow(counts)) / ncol(counts)
gene_summary <- data.frame(gene=rownames(counts), mean_log_norm=mean_log, detection=detect,
                           stringsAsFactors=FALSE)
write.csv(gene_summary, file.path(OUT, "ind_gene_summary.csv"), row.names=FALSE)

needed <- readLines(file.path(DATA, "needed_genes.txt"))
mp <- readLines(file.path(OUT, "MP_genes_present_in_reference.txt"))
candidates <- c("ITGB1", "ARPC1B", "ACTR2")
present_needed <- intersect(needed, rownames(counts))
cat("needed present in independent object:", length(present_needed), "of", length(needed), "\n")

eligible <- gene_summary[gene_summary$detection > 0.05, ]
eligible <- eligible[!grepl("^MT-|^RPL|^RPS|^MRPL|^MRPS", eligible$gene), ]
eligible <- eligible[!eligible$gene %in% union(needed, mp), ]
zm <- (eligible$mean_log_norm - mean(eligible$mean_log_norm)) / sd(eligible$mean_log_norm)
zd <- (eligible$detection - mean(eligible$detection)) / sd(eligible$detection)
ctrl_rows <- list()
for (g in candidates) {
  idx <- match(g, gene_summary$gene)
  if (is.na(idx)) next
  cm <- (gene_summary$mean_log_norm[idx] - mean(eligible$mean_log_norm)) / sd(eligible$mean_log_norm)
  cd <- (gene_summary$detection[idx] - mean(eligible$detection)) / sd(eligible$detection)
  d <- abs(zm - cm) + abs(zd - cd)
  ord <- order(d)
  pick <- eligible$gene[ord[1:50]]
  ctrl_rows[[g]] <- data.frame(candidate=g, control_gene=pick,
    candidate_mean_log=gene_summary$mean_log_norm[idx], candidate_detection=gene_summary$detection[idx],
    control_mean_log=eligible$mean_log_norm[ord[1:50]], control_detection=eligible$detection[ord[1:50]],
    distance=d[ord[1:50]], stringsAsFactors=FALSE)
  cat(g, "mean_log", round(gene_summary$mean_log_norm[idx],3), "detection", round(gene_summary$detection[idx],3),
      "control range mean_log", round(range(eligible$mean_log_norm[ord[1:50]]),3), "\n")
}
ctrls <- do.call(rbind, ctrl_rows)
write.csv(ctrls, file.path(OUT, "ind_matched_controls.csv"), row.names=FALSE)

sel_genes <- unique(c(present_needed, candidates, ctrls$control_gene))
sel_genes <- sel_genes[sel_genes %in% rownames(counts)]
cat("selected genes:", length(sel_genes), "\n")
sub <- counts[sel_genes, , drop=FALSE]
writeMM(sub, file.path(OUT, "ind_selected_counts.mtx"))
writeLines(sel_genes, file.path(OUT, "ind_selected_genes.txt"))
writeLines(colnames(sub), file.path(OUT, "ind_selected_spots.txt"))

spot <- data.frame(spot_id=rownames(md), x=md$X_center, y=md$Y_center,
                   nCount=md$nCount_RNA, nFeature=md$nFeature_RNA,
                   SpotType=md$SpotType, SpotMap=md$SpotMap, SpotType2=md$SpotType2,
                   Malignant_type=md$Malignant_type, CAF_MMP11_neighborhood=md$CAF_MMP11_neighborhood,
                   stringsAsFactors=FALSE)
write.csv(spot, file.path(OUT, "ind_spatial_spots.csv"), row.names=FALSE)

# QC: candidate and marker presence in the independent object
qc <- data.frame(gene=c(candidates, "CD68","C1QA","COL1A1","DCN","EPCAM","KRT5","MKI67"),
                 present=c(candidates, "CD68","C1QA","COL1A1","DCN","EPCAM","KRT5","MKI67") %in% rownames(counts),
                 stringsAsFactors=FALSE)
write.csv(qc, file.path(OUT, "ind_gene_presence_qc.csv"), row.names=FALSE)
cat("DONE export independent spatial\n")
print(table(md$SpotMap, useNA="ifany"))
print(table(md$SpotType, useNA="ifany"))