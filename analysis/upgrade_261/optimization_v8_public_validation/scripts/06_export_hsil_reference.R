suppressPackageStartupMessages({library(Seurat); library(Matrix)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究'
hsil_dir <- file.path(base, '宫颈高级别鳞变HSIL 单细胞分析 sceqtl')
out <- file.path(base, '多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation/results/spatial_deconv')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
load(file.path(hsil_dir, 'Seurat.Rdata'))
cat('pbmc:', ncol(pbmc), 'cells x', nrow(pbmc), 'genes\n')
meta <- pbmc@meta.data
cat('cellType:\n'); print(table(meta$cellType, meta$Sample))
x <- tryCatch(LayerData(pbmc, assay='RNA', layer='data'), error=function(e) GetAssayData(pbmc, assay='RNA', slot='data'))
cat('x class:', class(x), 'dim:', dim(x), '\n')
# broad mapping (HSIL kept separate for Treat; epithelial cells kept as Epithelial)
map_broad <- c('B or plasma cells'='B/Plasma','endothelial cells'='Endothelial','epithelial cells'='Epithelial',
               'fibroblasts'='Fibroblast','macrophages'='Macrophage','mast cells'='Mast','neutrophils'='Neutrophil',
               'SMC'='SMC','T cells'='T cell','HSIL'='HSIL')
meta$broad <- unname(map_broad[as.character(meta$cellType)])
# group mean expression by Sample x broad
grp <- interaction(meta$Sample, meta$broad, drop=TRUE)
M <- Matrix(model.matrix(~0 + grp), sparse=TRUE)
colnames(M) <- levels(grp)
sums <- x %*% M
ncell <- Matrix::colSums(M)
pb <- as.matrix(sums) %*% diag(1/as.numeric(ncell))
colnames(pb) <- colnames(M)
rownames(pb) <- rownames(x)
# save Control and Treat pseudobulks (genes x compartments)
ctrl_cols <- grep('^Control\\.', colnames(pb), value=TRUE)
treat_cols <- grep('^(Treat|HSIL)\\.', colnames(pb), value=TRUE)
ctrl <- pb[, ctrl_cols, drop=FALSE]; colnames(ctrl) <- sub('^Control\\.','',colnames(ctrl))
trt <- pb[, treat_cols, drop=FALSE]; colnames(trt) <- sub('^(Treat|HSIL)\\.','',colnames(trt))
ctrl_df <- data.frame(gene=rownames(ctrl), ctrl, check.names=FALSE)
trt_df <- data.frame(gene=rownames(trt), trt, check.names=FALSE)
write.csv(ctrl_df, gzfile(file.path(out,'pseudobulk_HSIL_Control.csv.gz')), row.names=FALSE)
write.csv(trt_df, gzfile(file.path(out,'pseudobulk_HSIL_Treat.csv.gz')), row.names=FALSE)
cat('Control columns:', colnames(ctrl), '\nTreat columns:', colnames(trt), '\n')
# cell counts
cnt <- as.data.frame(table(meta$Sample, meta$cellType))
colnames(cnt) <- c('Sample','cellType','n_cells')
write.csv(cnt, file.path(out,'ncells_HSIL.csv'), row.names=FALSE)
# candidate expression by Sample/cellType: mean, median, pct>0
cands <- c('ITGB1','ARPC1B','ACTR2')
cands <- intersect(cands, rownames(x))
rows <- list()
for (s in unique(meta$Sample)) for (ct in unique(meta$cellType)) {
  idx <- which(meta$Sample==s & meta$cellType==ct)
  if (length(idx) < 5) next
  sub <- x[cands, idx, drop=FALSE]
  for (g in cands) {
    v <- as.numeric(sub[g,])
    rows[[length(rows)+1]] <- data.frame(Sample=s, cellType=ct, gene=g, n_cells=length(idx),
      mean_expr=mean(v), median_expr=median(v), pct_expressing=mean(v>0), stringsAsFactors=FALSE)
  }
}
write.csv(do.call(rbind, rows), file.path(out,'HSIL_candidate_by_celltype.csv'), row.names=FALSE)
# marker table from existing 04.cellMarkers.txt, top 300 per cluster
mk <- read.delim(file.path(hsil_dir,'04.cellMarkers.txt'), stringsAsFactors=FALSE)
mk$broad <- unname(map_broad[as.character(mk$cluster)])
mk <- mk[!is.na(mk$broad),]
mk <- do.call(rbind, lapply(split(mk, mk$broad), function(z) head(z[order(-z$avg_log2FC),], 300)))
write.csv(mk, file.path(out,'markers_HSIL_Treat.csv'), row.names=FALSE)
cat('DONE; saved pseudobulks and markers\n')