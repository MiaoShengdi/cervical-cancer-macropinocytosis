# Export reference pseudobulk expression and marker genes for spatial deconvolution
suppressPackageStartupMessages({library(Seurat); library(data.table); library(Matrix)})
root <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究'
out <- file.path(root, '多组学整合_巨胞饮', 'upgrade_261', 'optimization_v8_public_validation', 'results', 'spatial_deconv')
dir.create(out, recursive=TRUE, showWarnings=FALSE)

map_types <- function(x) {
  x <- as.character(x)
  x[grepl('mal$', x)] <- 'Malignant'
  x[x == 'Normal epi'] <- 'Normal epithelium'
  x[x %in% c('B or Plasma cells','B or plasma cells')] <- 'B/Plasma'
  x[x == 'endothelial cells'] <- 'Endothelial'
  x[x == 'fibroblasts'] <- 'Fibroblast'
  x[x == 'macrophages'] <- 'Macrophage'
  x[x == 'mast cells'] <- 'Mast'
  x[x == 'neutrophils'] <- 'Neutrophil'
  x[x == 'T cells'] <- 'T cell'
  x[x == 'dendritic cells'] <- 'Dendritic'
  x
}
keep <- c('B/Plasma','Endothelial','Fibroblast','Macrophage','Mast','Neutrophil','SMC','T cell','Normal epithelium','Malignant','Dendritic')

proc <- function(path, label, treat_only=FALSE) {
  e <- new.env(); load(path, envir=e); obj <- e$pbmc
  if (!'RNA' %in% names(obj@assays)) stop('RNA assay missing')
  dat <- GetAssayData(obj, assay='RNA', layer='data')
  meta <- obj@meta.data
  ct <- map_types(meta$cellType)
  if (treat_only) {
    keep_cells <- rownames(meta)[grepl('^Treat', as.character(meta$orig.ident))]
    dat <- dat[, keep_cells, drop=FALSE]
    ct <- ct[match(keep_cells, rownames(meta))]
  }
  types <- intersect(keep, unique(ct))
  pb <- sapply(types, function(t) {
    idx <- which(ct == t)
    if (length(idx) == 0) return(rep(NA_real_, nrow(dat)))
    Matrix::rowMeans(dat[, idx, drop=FALSE])
  })
  pb <- as.data.frame(pb); pb$gene <- rownames(pb)
  fwrite(pb, file.path(out, paste0('pseudobulk_', label, '.csv.gz')))
  n <- data.table(cell_type=types, n_cells=as.integer(table(ct)[types]), dataset=label)
  fwrite(n, file.path(out, paste0('ncells_', label, '.csv')))
  # markers from sig.cellMarkers
  mk <- e$sig.cellMarkers
  mk$cell_type <- map_types(mk$cluster)
  mk <- as.data.table(mk)[cell_type %in% types & avg_log2FC > 0.5 & pct.1 > 0.2]
  mk <- mk[order(cell_type, -avg_log2FC)]
  top <- mk[, head(.SD, 150), by=cell_type]
  fwrite(top[, .(cell_type, gene, avg_log2FC, pct.1, pct.2, p_val_adj)],
         file.path(out, paste0('markers_', label, '.csv')))
  cat(label, 'dim', paste(dim(obj), collapse='x'), 'types', paste(types, collapse=','), '\n')
  rm(obj, dat); gc()
}
proc(file.path(root, '鳞癌单细胞', 'Seurat.Rdata'), 'CSCC', treat_only=FALSE)
proc(file.path(root, '腺癌单细胞', 'Seurat.Rdata'), 'ADC_treat', treat_only=TRUE)
cat('DONE\n')